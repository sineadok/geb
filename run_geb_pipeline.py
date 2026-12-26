"""This pipeline will submit jobs for the GEB (germline-epitope) pipeline."""

# Standard library imports for path handling, system exits, CLI parsing, and timestamps
import os
import sys
import yaml
import argparse
from datetime import datetime

# Pipeline stage modules: each function typically submits a cluster job (e.g., SLURM) and returns a job ID
from run_haplotypecaller import haplotypecaller_pipeline
from run_plink2vcf import format_plink_pipeline
from run_hla_genotyping import hla_genotype_pipeline
from run_netMHCpan import prediction_pipeline

# Note: os.path.abspath(__file__) points to this *file*, not its parent directory;
# you likely want os.path.dirname(os.path.abspath(__file__)) if referencing a sibling 'scripts' folder.
SCRIPT_PATH = os.path.join(os.path.abspath(__file__), 'scripts')


### subroutines
def main(tool_config: str, remove: bool = False, dry_run: bool = False) -> None:
    # 1. Load YAML configuration containing project paths, reference files, and input datasets
    with open(tool_config, 'r') as file:
        tool_data = yaml.safe_load(file)

    # 2. Extract top-level project identifier and base output directory
    project_id = tool_data['project_name']  # Loaded here for config validation/availability, though not printed below
    out_dir = tool_data['project_directory']

    # 3. Create the logs directory if it doesn't already exist
    log_directory = os.path.join(out_dir, 'logs')
    os.makedirs(log_directory, exist_ok=True)

    # 4. Build a timestamped log filename (or a dedicated dry-run log filename)
    current_run = datetime.now().strftime("%Y-%m-%d-%H-%M")
    if dry_run:
        log_file = f"{log_directory}/germline-epitope-pipeline__dryrun.log"
    else:
        log_file = f"{log_directory}/germline-epitope-pipeline__{current_run}.log"

    # Open log file for writing run status messages
    log = open(log_file, 'w')

    # Write run header and active flags (--remove / --dry_run) to the log
    print("---", file=log)
    print("Running the germline-epitope-pipeline.", file=log)
    print(f"  Tool config used: {tool_config}", file=log)
    print(f"  Outputting to: {out_dir}", file=log)
    if remove:
        print("  >> clean mode selected (--remove); intermediate files will be removed upon completion", file=log)
    if dry_run:
        print("  >> trial mode selected (--dry_run); jobs will not be submitted", file=log)

    # 5. Initialize optional input variables and pull any provided paths from the YAML config
    bam_input, plink_input, vcf_input, hla_input = None, None, None, None

    if "project_bams" in tool_data:
        bam_input = tool_data['project_bams']
    if "project_plink" in tool_data:
        plink_input = tool_data['project_plink']
    if "project_vcf" in tool_data:
        vcf_input = tool_data['project_vcf']
    if "project_hlas" in tool_data:
        hla_input = tool_data['project_hlas']

    # 6. Define subdirectories for each stage of the pipeline
    vcf_directory = os.path.join(out_dir, 'VARIANTS')
    hla_directory = os.path.join(out_dir, 'HLAS')
    pred_directory = os.path.join(out_dir, 'PREDICTIONS')

    # 7. Track submitted job IDs so downstream jobs can wait on upstream dependencies
    get_variants_id, get_hlas_id, geb_id = None, None, None
    all_jobs = []

    print("\n----------\n", file=log)

    ### CHECK FOR VCF ###
    # Goal: Ensure we have a variant call file (VCF) path in `vcf_input` before epitope prediction.
    print("\nChecking for variant calls...", file=log)

    # Case A: BAM alignments are provided and no pre-computed VCF was given -> run GATK HaplotypeCaller
    if bam_input and not vcf_input:
        # Expected output VCF path produced by the haplotypecaller pipeline
        vcf_input = os.path.join(vcf_directory, 'processed', 'results_genotyped_recalibrated.g.vcf.gz')
        print(f"\n  Calling germline variants using BAMs in {bam_input}", file=log)

        # Submit variant-calling job and record its job ID
        get_variants_id = haplotypecaller_pipeline(
            tool_config=tool_config,
            out_dir=vcf_directory,
            remove=remove,
            dry_run=dry_run
        )

        all_jobs.append(get_variants_id)

    # Case B: PLINK genotype data is provided and no VCF was given -> convert/liftOver PLINK to VCF
    elif plink_input and not vcf_input:
        # Derive expected output VCF filename from the PLINK input base name
        plink_base = os.path.basename(plink_input)
        vcf_input = os.path.join(vcf_directory, f"{plink_base}_addChr_liftOver_sorted.vcf.gz")
        print(f"\n  Extracting germline variants from plink files: {plink_input}", file=log)

        # Submit PLINK-to-VCF formatting job and record its job ID
        get_variants_id = format_plink_pipeline(
            tool_config=tool_config,
            out_dir=vcf_directory,
            remove=remove,
            dry_run=dry_run
        )

        all_jobs.append(get_variants_id)

    # Case C: No VCF and neither BAM nor PLINK inputs were provided -> cannot proceed
    elif not vcf_input:
        sys.exit("Error: No genotyping data provided!")

    # Case D: A VCF path was already supplied in the config -> skip variant calling and reuse it
    else:
        print(f"\n  Using variants provided in {vcf_input}.", file=log)

    ### CHECK FOR HLAS ###
    # Goal: Ensure we have HLA genotype calls in `hla_input` before running binding prediction.
    print("\nChecking for HLA genotypes...", file=log)

    # If no pre-computed HLA calls were provided, run the HLA genotyping pipeline
    if not hla_input:
        if bam_input:
            print(f"\n  Genotyping HLAs using BAMs in {bam_input}", file=log)
        elif plink_input:
            print(f"\n  Genotyping HLAs from plink files: {plink_input}", file=log)

        # Ensure the HLA output directory exists before launching the job
        os.makedirs(hla_directory, exist_ok=True)
        hla_input = os.path.join(hla_directory, 'HLA_predictions_persample.tsv')

        # Submit HLA genotyping job and record its job ID
        get_hlas_id = hla_genotype_pipeline(
            tool_config=tool_config,
            out_dir=hla_directory,
            dry_run=dry_run
        )

        all_jobs.append(get_hlas_id)

    # Otherwise, reuse the HLA file path provided in the config
    else:
        print(f"\n  Using HLA alleles provided in {hla_input}.", file=log)

    ### RUN PREDICTION PIPELINE ###
    # Goal: Submit the final epitope/binding prediction job (e.g., netMHCpan) once variants and HLAs are ready.
    print("\nRunning variant/HLA binding predictions using", file=log)
    print(f"  VARIANTS: {vcf_input}", file=log)
    print(f"  HLAS: {hla_input}", file=log)

    # Create output directory for binding predictions
    os.makedirs(pred_directory, exist_ok=True)

    # Pass comma-separated upstream job IDs via `wait_for` so the scheduler waits for variant/HLA jobs first
    geb_id = prediction_pipeline(
        tool_config=tool_config,
        vcf=vcf_input,
        hlas=hla_input,
        out_dir=pred_directory,
        remove=remove,
        dry_run=dry_run,
        wait_for=",".join(str(j) for j in all_jobs if j is not None)
    )

    # Record final prediction job ID and log it when jobs are actually submitted
    all_jobs.append(geb_id)

    if not dry_run:
        print(f"  >> Final job id is: {geb_id}", file=log)

    # Flush and close the log file handle cleanly
    log.close()


### main
if __name__ == "__main__":
    # Parse command-line arguments when executed directly as a script
    parser = argparse.ArgumentParser(description="Run GEB pipeline")
    parser.add_argument("-t", "--tool_config", help="tool config (reference files, input files, etc.)")
    parser.add_argument("--remove", action="store_true", help="should intermediates be removed?")
    parser.add_argument("--dry_run", action="store_true", help="is this a test?")
    args = parser.parse_args()

    # Pass parsed CLI flags into main()
    main(
        tool_config=args.tool_config,
        remove=args.remove,
        dry_run=args.dry_run
    )
