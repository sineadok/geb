"""This pipeline will run germline variant detection on germline BAM files using
GATK's HaplotypeCaller/GenotypeGVCFs/VQSR tools."""

# Standard library imports for paths, YAML parsing, CLI flags, and timestamps
import os
import yaml
import argparse
from datetime import datetime

# Helper utilities for generating/submitting SLURM scripts, checking files, and sizing Java heap
from utilities import write_script, collect_job_stats, is_file_missing_or_empty, get_java_mem


### subroutines
def run_haplotypecaller(gatk_executable: str, reference: str, targets: str, bam: str, dbsnp: str, vcf: str, java_mem: str, tmp_dir: str) -> str:
    """Run HaplotypeCaller."""

    # Configure JVM memory, garbage-collection threads, and temporary directory
    java = f"--java-options '{java_mem} -XX:ParallelGCThreads=2 -XX:ConcGCThreads=1 -Djava.io.tmpdir={tmp_dir}'"

    tool_comment = "# run haplotypecaller"
    # Build GATK HaplotypeCaller command in GVCF mode (-ERC GVCF) for joint genotyping later
    tool_command = [
        gatk_executable, java, "HaplotypeCaller -ERC GVCF",
        "-R", reference,
        "-I", bam,
        "-O", vcf,
        "--dbsnp", dbsnp,
        "--tmp-dir", tmp_dir
    ]

    # Restrict variant calling to target intervals/panel if provided
    if targets:
        tool_command.append(f"-L {targets}")

    # Join comment and command string for inclusion in a SLURM batch script
    final_command = tool_comment + "\n" + " ".join(map(str, tool_command))
    return final_command


def run_genomicsdb_import(gatk_executable: str, reference: str, chrom: str, inputs: str, db: str, output: str, java_mem: str, tmp_dir: str) -> str:
    """Create genomicsDB and run genotyping (per chromosome)."""

    # Configure JVM options for GenomicsDBImport and GenotypeGVCFs
    java = f"--java-options '{java_mem} -XX:ParallelGCThreads=2 -XX:ConcGCThreads=1 -Djava.io.tmpdir={tmp_dir}'"

    # Set Java 21 paths and preload libz from the GATK micromamba environment
    env_setup = (
        "export JAVA_HOME=/usr/lib/jvm/java-21-openjdk\n"
        'export PATH="$JAVA_HOME/bin:$PATH"\n'
        "export LD_PRELOAD=/workspace/lab/houlahanlab/software/micromamba/envs/gatk_env/lib/libz.so.1"
    )

    tool_comment1 = "# import variants to a genomics DB"
    # Consolidate per-sample GVCFs for a single chromosome (`chrom`) into a GenomicsDB workspace
    tool_command1 = [
        gatk_executable, java, "GenomicsDBImport",
        "-R", reference,
        "-L", chrom,
        "--genomicsdb-workspace-path", db,
        inputs
    ]

    tool_comment2 = "# run genotype gvcfs"
    # Perform joint genotyping across all samples stored in the GenomicsDB workspace
    tool_command2 = [
        gatk_executable, java, "GenotypeGVCFs",
        "-R", reference,
        "--variant", f"gendb://{db}",
        "-O", output
    ]

    # Combine environment setup and both GATK commands into one shell block
    final_command = env_setup + "\n" + tool_comment1 + "\n" + " ".join(map(str, tool_command1))
    final_command += "\n" + tool_comment2 + "\n" + " ".join(map(str, tool_command2))
    return final_command


def run_vqsr(gatk_executable: str, invcf: str, outstem: str, reference: str, hapmap: str, omni: str, tg: str, dbsnp: str, java_mem: str, tmp_dir: str) -> str:
    """Create variant quality score recalibration (per chromosome)."""

    # Configure JVM options for VQSR steps
    java = f"--java-options '{java_mem} -XX:ParallelGCThreads=2 -XX:ConcGCThreads=1 -Djava.io.tmpdir={tmp_dir}'"

    # Ensure Java 21 is active in the subshell
    env_setup = (
        "export JAVA_HOME=/usr/lib/jvm/java-21-openjdk\n"
        'export PATH="$JAVA_HOME/bin:$PATH"'
    )

    # Define output filenames for recalibration model, tranches table, and filtered VCF
    recal_file = f"{outstem}.recal"
    tranches_file = f"{outstem}.tranches"
    output_vcf = f"{outstem}_recalibrated.g.vcf.gz"

    tool_comment1 = "# run variant recalibrator"
    # Train Gaussian mixture model using truth/training resources (HapMap, Omni, 1000G) and known sites (dbSNP)
    tool_command1 = [
        gatk_executable, java, "VariantRecalibrator",
        "-variant", invcf,
        "--resource:hapmap,known=false,training=true,truth=true,prior=15.0", hapmap,
        "--resource:omni,known=false,training=true,truth=true,prior=12.0", omni,
        "--resource:1000G,known=false,training=true,truth=false,prior=10.0", tg,
        "--resource:dbsnp,known=true,training=false,truth=false,prior=2.0", dbsnp,
        "-an", "DP", "-an", "QD", "-an", "FS", "-an", "ReadPosRankSum",
        "-mode", "BOTH",
        "--max-gaussians", "2",
        "-O", recal_file,
        "--tranches-file", tranches_file,
        "--tmp-dir", tmp_dir
    ]

    tool_comment2 = "# run apply quality score recalibration"
    # Apply recalibration scores at 99.0% truth sensitivity threshold
    tool_command2 = [
        gatk_executable, java, "ApplyVQSR",
        "-R", reference,
        "--variant", invcf,
        "--truth-sensitivity-filter-level", "99.0",
        "-mode", "BOTH",
        "--tranches-file", tranches_file,
        "--recal-file", recal_file,
        "-O", output_vcf,
        "--tmp-dir", tmp_dir
    ]

    final_command = env_setup + "\n" + tool_comment1 + "\n" + " ".join(map(str, tool_command1))
    final_command += "\n" + tool_comment2 + "\n" + " ".join(map(str, tool_command2))
    return final_command


def run_merge_vcfs(invcfs: str, outvcf: str) -> str:
    """Run merge VCFs."""

    tool_comment = "# run 5tools concat to merge per-chromosome vcfs"
    # Concatenate per-chromosome VCFs, keep only PASS variants, sort, and write bgzipped VCF + index (-Oz -W)
    tool_command = [
        "bcftools concat", invcfs,
        "| bcftools view -f PASS",
        "| bcftools sort",
        "-Oz -W -o", outvcf
    ]

    final_command = tool_comment + "\n" + " ".join(map(str, tool_command))
    return final_command


def haplotypecaller_pipeline(tool_config: str, out_dir: str, remove: bool = False, dry_run: bool = False, wait_for: str = None) -> str:
    # Load pipeline configuration and reference/resource paths from YAML
    with open(tool_config, 'r') as file:
        tool_data = yaml.safe_load(file)

    # Create log directory and open a timestamped (or dry-run) log file
    log_directory = os.path.join(out_dir, 'logs')
    os.makedirs(log_directory, exist_ok=True)

    current_run = datetime.now().strftime("%Y-%m-%d-%H-%M")
    if dry_run:
        log_file = f"{log_directory}/haplotypecaller_pipeline__dryrun.log"
    else:
        log_file = f"{log_directory}/haplotypecaller_pipeline__{current_run}.log"

    log = open(log_file, 'w')

    # Write run metadata and execution flags to the log
    print("---", file=log)
    print("Running the germline variant-calling pipeline.", file=log)
    print(f"  Tool config used: {tool_config}", file=log)
    print(f"  Data config used: {tool_data['project_bams']}", file=log)
    print(f"  Outputting to: {out_dir}", file=log)
    if remove:
        print("  >> clean mode selected (--remove); intermediate files will be removed upon completion", file=log)
    if dry_run:
        print("  >> trial mode selected (--dry_run); jobs will not be submitted", file=log)

    # Extract genome reference, target panel, VQSR resources, GATK binary, and memory settings
    reference = tool_data['reference']
    target_regions = tool_data['seq_panel']
    dbsnp = tool_data['dbsnp']
    hapmap = tool_data['gatk_hapmap']
    omni = tool_data['gatk_omni']
    tg = tool_data['gatk_1000g']

    gatk_executable = tool_data['gatk_path']
    java_mem = get_java_mem(tool_data['gatk']['mem'])

    # Log reference and resource file paths for reproducibility
    print(f"\nLinear reference file used is {reference}", file=log)
    print(f"Running analysis over regions provided in {target_regions}", file=log)
    print(f"dbSNP file used is {dbsnp}", file=log)
    print(f"Hapmap file used is {hapmap}", file=log)
    print(f"1000G SNP files used are {omni} and {tg}", file=log)

    # Create subdirectories for temp files, per-sample GVCFs, GenomicsDB workspaces, and VQSR outputs
    tmp_directory = os.path.join(out_dir, 'TEMP')
    os.makedirs(tmp_directory, exist_ok=True)

    raw_directory = os.path.join(out_dir, 'gvcfs')
    os.makedirs(raw_directory, exist_ok=True)

    gdb_directory = os.path.join(out_dir, 'genomicsDB')
    os.makedirs(gdb_directory, exist_ok=True)

    vqsr_directory = os.path.join(out_dir, 'processed')
    os.makedirs(vqsr_directory, exist_ok=True)

    # Load donor/sample -> normal BAM mapping from the sample YAML file
    with open(tool_data['project_bams'], 'r') as file:
        sample_data = yaml.safe_load(file)

    n_patients = len(sample_data.keys())
    print(f"\n----------\nProcessing {n_patients} patients...", file=log)

    # Parse any upstream job IDs that Step 1 jobs must wait for before starting
    prior_jobs = []
    if wait_for:
        prior_jobs = wait_for.split(",")

    # Track job IDs across stages to wire SLURM dependencies (`depends`) and collect job metrics
    all_jobs = []
    step1_jobs = []
    step2_jobs = []
    step3_jobs = []

    # Collect `-V <gvcf>` arguments for all samples to pass into GenomicsDBImport
    raw_vcfs = []

    # --- STEP 1: PER-SAMPLE HAPLOTYPECALLER ---
    for donor in sample_data.keys():
        for sample in (sample_data[donor]['normal'].keys()):
            print(f"  Processing {sample}", file=log)
            bam = sample_data[donor]['normal'][sample]

            # Skip sample if its BAM file does not exist on disk
            if not os.path.exists(bam):
                print(f"<<Error: BAM file {bam} not found. Skipping {sample}...>>", file=log)
                continue

            # Expected per-sample GVCF path
            hc_vcf = os.path.join(raw_directory, f"{sample}_haplotypecaller.vcf.gz")
            raw_vcfs.append(f"-V {hc_vcf}")

            hc_command = None

            # Build HaplotypeCaller command only if output GVCF is missing or empty (resumability)
            if is_file_missing_or_empty(hc_vcf):
                hc_command = run_haplotypecaller(
                    gatk_executable,
                    reference=reference,
                    targets=target_regions,
                    bam=bam,
                    dbsnp=dbsnp,
                    vcf=hc_vcf,
                    java_mem=java_mem,
                    tmp_dir=tmp_directory
                )

            print(f"    Submitting job for HaplotypeCaller...", file=log)

            # Submit SLURM job if GVCF isn't already present; otherwise skip submission
            if is_file_missing_or_empty(hc_vcf):
                hc_job_id, hc_script = write_script(
                    log_dir=log_directory,
                    job_name=f"run_haplotypecaller_{sample}",
                    command=[hc_command],
                    depends=prior_jobs,
                    job_parameters=tool_data['gatk'],
                    dry_run=dry_run
                )

                step1_jobs.append(hc_job_id)
                all_jobs.append(hc_job_id)

                print(f"      >> sbatch {hc_script}", file=log)
                if not dry_run:
                    print(f"      >> job id is {hc_job_id}", file=log)
            else:
                print(f"      >> HaplotypeCaller step already completed; no jobs to submit.", file=log)

    print("\nAll patients processed.\n----------", file=log)
    print("\nRunning genotyping steps...\n", file=log)

    # Read target regions file (e.g., BED/intervals) to collect chromosome names
    interval_list = []
    with open(target_regions, 'r') as f:
        for line in f:
            # Skip header and comment lines
            if line.startswith(('track', 'browser', '#')):
                continue

            fields = line.strip().split('\t')
            interval_list.append(fields[0])

    # Deduplicate chromosomes and exclude sex chromosomes (ending with X or Y)
    chr_list = list(set(interval_list))
    chr_list = [chr for chr in chr_list if not chr.endswith('X') and not chr.endswith('Y')]

    # Build list of expected per-chromosome recalibrated VCF paths for final merging
    final_files = []
    for chr in chr_list:
        final_files.append(os.path.join(vqsr_directory, f"{chr}_genotyped_recalibrated.g.vcf.gz"))

    # Bash snippet used by SLURM array jobs to map `$SLURM_ARRAY_TASK_ID` to a chromosome name ($CHR)
    bash_chr_commands = [
        "# set up environment",
        "CHROMS=(" + ' '.join(chr_list) + ")",
        'CHR="${CHROMS[$SLURM_ARRAY_TASK_ID]}"',
        "echo Running chromosome: $CHR ..."
    ]
    bash_setup_command = "\n".join(map(str, bash_chr_commands))

    # Template output paths resolved per array task via `$CHR` in bash
    genotyped_vcf = os.path.join(gdb_directory, "${CHR}_genotyped.g.vcf.gz")
    merged_vcf = os.path.join(vqsr_directory, "results_genotyped_recalibrated.g.vcf.gz")

    # --- STEP 2: GENOMICSDBIMPORT + GENOTYPEGVCFS (PER-CHROMOSOME ARRAY) ---
    db_command = run_genomicsdb_import(
        gatk_executable,
        reference=reference,
        chrom="$CHR",
        inputs=" ".join(raw_vcfs),
        db=gdb_directory + "/${CHR}.db",
        output=genotyped_vcf,
        java_mem=java_mem,
        tmp_dir=tmp_directory
    )

    step2_call_commands = list(filter(None, [bash_setup_command, db_command]))

    print(f"    Submitting job for GenotypeGVCFs...", file=log)

    # Submit array job across all chromosomes after all Step 1 HaplotypeCaller jobs finish
    genotype_job_id, genotype_script = write_script(
        log_dir=log_directory,
        job_name="run_genotype_gvcfs",
        command=step2_call_commands,
        job_parameters=tool_data['gatk'],
        depends=step1_jobs,
        array=range(len(chr_list)),
        dry_run=dry_run
    )

    step2_jobs.append(genotype_job_id)
    all_jobs.append(genotype_job_id)

    print(f"      >> sbatch {genotype_script}", file=log)
    if not dry_run:
        print(f"      >> job id is {genotype_job_id}", file=log)

    # --- STEP 3: VQSR (PER-CHROMOSOME ARRAY) ---
    vq_command = run_vqsr(
        gatk_executable,
        invcf=genotyped_vcf,
        outstem=os.path.join(vqsr_directory, "${CHR}_genotyped"),
        reference=reference,
        hapmap=hapmap,
        omni=omni,
        tg=tg,
        dbsnp=dbsnp,
        java_mem=java_mem,
        tmp_dir=tmp_directory
    )

    step3_call_commands = list(filter(None, [bash_setup_command, vq_command]))

    print(f"    Submitting job for VQSR...", file=log)

    # Submit VQSR array job dependent on Step 2 genotyping completion
    vqsr_job_id, vqsr_script = write_script(
        log_dir=log_directory,
        job_name="run_variant_recalibration",
        command=step3_call_commands,
        job_parameters=tool_data['gatk'],
        depends=step2_jobs,
        array=range(len(chr_list)),
        dry_run=dry_run
    )

    step3_jobs.append(vqsr_job_id)
    all_jobs.append(vqsr_job_id)

    print(f"      >> sbatch {vqsr_script}", file=log)
    if not dry_run:
        print(f"      >> job id is {vqsr_job_id}", file=log)

    # --- STEP 4: MERGE PER-CHROMOSOME VCFs ---
    merge_command = run_merge_vcfs(
        invcfs=" ".join(final_files),
        outvcf=merged_vcf
    )

    print(f"    Submitting job for VCF-merge...", file=log)

    # Submit lightweight merge job after all Step 3 VQSR array tasks finish
    merge_job_id, merge_script = write_script(
        log_dir=log_directory,
        job_name="run_merge_vqsr_results",
        command=[merge_command],
        job_parameters={"mem": "256M", "time": "1:0:0"},
        depends=step3_jobs,
        dry_run=dry_run
    )

    all_jobs.append(merge_job_id)

    print(f"      >> sbatch {merge_script}", file=log)
    if not dry_run:
        print(f"      >> job id is {merge_job_id}", file=log)

    # --- OPTIONAL CLEANUP STEP ---
    if remove:
        # Only delete TEMP and gvcfs if the final merged VCF index (.csi) is non-empty
        cleanup_command = "# check for final input then cleanup"
        cleanup_command += f"\nif [[ -s {merged_vcf}.csi ]]; then"
        cleanup_command += f"\n  rm -rf {tmp_directory}"
        cleanup_command += f"\n  rm -rf {raw_directory}"
        cleanup_command += "\nelse"
        cleanup_command += "\n  echo 'Final output VCF(s) is missing; not removing intermediate files!'"
        cleanup_command += "\n  exit 1"
        cleanup_command += "\nfi"

        print(f"  Removing intermediate files...", file=log)

        # Schedule cleanup after all preceding pipeline jobs complete
        clean_job_id, clean_script = write_script(
            log_dir=log_directory,
            job_name="run_cleanup",
            command=[cleanup_command],
            job_parameters={"mem": "256M", "time": "1:0:0"},
            depends=all_jobs,
            dry_run=dry_run
        )

        print(f"    >> sbatch {clean_script}", file=log)
        if not dry_run:
            print(f"    >> job id is {clean_job_id}", file=log)

        all_jobs.append(clean_job_id)

    # --- JOB METRICS COLLECTION ---
    # Submit a final job that queries SLURM accounting (`sacct`) once all pipeline jobs finish
    sacct_out = f"{out_dir}/logs/slurm_job_metrics_{current_run}.out"
    sacct_command = collect_job_stats(all_jobs, sacct_out)
    sacct_id, sacct_script = write_script(
        log_dir=log_directory,
        job_name="collect_haplotypecaller_pipeline_job_metrics",
        command=[sacct_command],
        job_parameters={"mem": "256M", "time": "1:0:0"},
        depends=all_jobs,
        dry_run=dry_run
    )

    # Log total submitted jobs and final metrics job ID
    n_jobs = len(all_jobs)
    print(f"\nTotal number of jobs to run: {n_jobs}", file=log)

    if not dry_run:
        print(f"  >> Final job id is: {sacct_id}", file=log)

    log.close()

    # Return final job ID so parent orchestrators can chain downstream steps onto it
    return (sacct_id)


### main
if __name__ == "__main__":
    # Parse command-line arguments when run directly as a standalone script
    parser = argparse.ArgumentParser(description="Run germline variant detection pipeline")
    parser.add_argument("-t", "--tool_config", help="tool config (reference files and tool versions)")
    parser.add_argument("-o", "--out_dir", help="path to output directory")
    parser.add_argument("--remove", action="store_true", help="should intermediates be removed?")
    parser.add_argument("--dry_run", action="store_true", help="is this a test?")
    parser.add_argument("--wait_for", help="prior job ids (as a comma-separated list) that this function is dependent on")
    args = parser.parse_args()

    # Execute pipeline using parsed CLI options
    haplotypecaller_pipeline(
        tool_config=args.tool_config,
        out_dir=args.out_dir,
        remove=args.remove,
        dry_run=args.dry_run,
        wait_for=args.wait_for
    )
