#!/bin/bash
set -euo pipefail

REF="/workspace/lab/houlahanlab/resources/GRCh38_Indexes/Reference-Fasta-Files/GRCh38.d1.vd1.fa"
SAMPLE_SHEET="/workspace/lab/houlahanlab/projects/pancancer-geb-egfr/data/alignment/rna/gdc_sample_sheet.2026-07-24_female.tsv"
BAM_DIR="/workspace/lab/houlahanlab/projects/pancancer-geb-egfr/data/alignment/rna"
OUTDIR="/workspace/lab/houlahanlab/oneillks/projects/hla_pipeline/opossum_gbm"
GATK_ENV="/workspace/lab/houlahanlab/software/micromamba/envs/gatk_env"
PY2_ENV="/workspace/lab/houlahanlab/oneillks/micromamba_root/envs/py2"
OPOSSUM_DIR="$HOME/opossum"

mkdir -p "$OUTDIR/tmp" "$OUTDIR/bams"

# 1. Build TCGA-GBM BAM list straight from the GDC sample sheet
MAPPING="$OUTDIR/tcga_gbm_bams.tsv"
python3 - <<PY
import pandas as pd
df = pd.read_csv("${SAMPLE_SHEET}", sep="\t")
gbm = df[df["Project.ID"] == "TCGA-GBM"]
with open("${MAPPING}", "w") as out:
    for _, row in gbm.iterrows():
        file_id = row["File.ID"]
        bam_name = row["File.Name"]
        uuid = bam_name.split(".")[0]
        bam_path = f"${BAM_DIR}/{file_id}/{bam_name}"
        out.write(f"{uuid}\t{row['Sample.ID']}\t{bam_path}\n")
print(f"Wrote {len(gbm)} TCGA-GBM samples to ${MAPPING}")
PY

# Activate micromamba hook once
eval "$(micromamba shell hook --shell bash)"

# 2. Loop through samples: extract EGFR -> read groups -> MD tags -> Opossum
while IFS=$'\t' read -r UUID SAMPLE_ID BAM_PATH; do
    FINAL_BAM="$OUTDIR/bams/${UUID}.opossum.bam"

    # Skip if already processed
    if [[ -s "$FINAL_BAM" ]]; then
        echo "[SKIP] $UUID ($SAMPLE_ID) already exists"
        continue
    fi

    if [[ ! -f "$BAM_PATH" ]]; then
        echo "[MISS] BAM not found: $BAM_PATH"
        continue
    fi

    echo "================================="
    echo "Processing $UUID ($SAMPLE_ID)"
    echo "================================="

    EGFR_BAM="$OUTDIR/tmp/${UUID}.EGFR.bam"
    RG_BAM="$OUTDIR/tmp/${UUID}.rg.bam"
    MD_BAM="$OUTDIR/tmp/${UUID}.md.bam"

    # Extract EGFR region & index
    samtools view -b "$BAM_PATH" chr7:55019017-55211628 > "$EGFR_BAM"
    samtools index "$EGFR_BAM"

    # Add read groups
    micromamba run -p "$GATK_ENV" gatk AddOrReplaceReadGroups \
        -I "$EGFR_BAM" \
        -O "$RG_BAM" \
        -RGID 1 \
        -RGLB lib1 \
        -RGPL ILLUMINA \
        -RGPU unit1 \
        -RGSM "$UUID"

    # Add MD tags
    samtools calmd -b "$RG_BAM" "$REF" > "$MD_BAM"
    samtools index "$MD_BAM"

    # Run Opossum (in py2 env)
    micromamba activate "$PY2_ENV"
    (
        cd "$OPOSSUM_DIR"
        python Opossum.py \
            --BamFile "$MD_BAM" \
            --OutFile "$FINAL_BAM" \
            --SoftClipsExist True \
            --MapCutoff 40 \
            --MinFlankStart 3 \
            --MinFlankEnd 3 \
            --ProperlyPaired True \
            --KeepMismatches False
    )
    micromamba deactivate

    samtools index "$FINAL_BAM"

    # Clean up intermediate BAMs to save disk space
    rm -f "$EGFR_BAM" "$EGFR_BAM.bai" "$RG_BAM" "$MD_BAM" "$MD_BAM.bai"

    echo "[DONE] $FINAL_BAM"
done < "$MAPPING"

echo "All TCGA-GBM Opossum BAMs complete."
