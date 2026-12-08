#!/usr/bin/env bash
set -euo pipefail

THREADS=4
REF="ref/S288C.fa"
DB=$(snpEff databases | grep -oE 'R64-1-1\.[0-9]+' | sort -V | tail -n 1)

ALL_SAMPLES=(
  WT
  VMA4_DEL VMA4_S1
  VMA6_DEL VMA6_S3
  vma2_DEL vma2_S
  vma5_DEL vma5_S
  vma11_DEL vma11_S
  vma22_DEL vma22_S
)

mkdir -p clean_data bam vcf results

for s in "${ALL_SAMPLES[@]}"; do
  R1=$(ls raw_data/${s}_R1.fastq* | head -n 1)
  R2=$(ls raw_data/${s}_R2.fastq* | head -n 1)

  fastp -i "$R1" -I "$R2" \
    -o "clean_data/${s}_R1.clean.fastq.gz" \
    -O "clean_data/${s}_R2.clean.fastq.gz" \
    -h "clean_data/${s}_fastp.html" \
    -w "$THREADS"

  bwa mem -t "$THREADS" "$REF" \
    "clean_data/${s}_R1.clean.fastq.gz" \
    "clean_data/${s}_R2.clean.fastq.gz" \
  | samtools fixmate -m -@ "$THREADS" - - \
  | samtools sort -@ "$THREADS" - \
  | samtools markdup -@ "$THREADS" - "bam/${s}.bam"

  samtools index "bam/${s}.bam"
  samtools coverage "bam/${s}.bam" > "results/${s}_chr_cov.tsv"
done

for s in "${ALL_SAMPLES[@]}"; do
  bcftools mpileup -Ou -f "$REF" -a FORMAT/AD,FORMAT/DP "bam/${s}.bam" \
  | bcftools call -mv --ploidy 2 -Ou \
  | bcftools norm -f "$REF" -Oz -o "vcf/${s}.raw.vcf.gz"
  bcftools index -t "vcf/${s}.raw.vcf.gz"

  bcftools filter -i 'QUAL>=30 && INFO/DP>=10' -Oz -o "vcf/${s}.filt.vcf.gz" "vcf/${s}.raw.vcf.gz"
  bcftools index -t "vcf/${s}.filt.vcf.gz"
done

MUT_STRAINS=(
  VMA4_DEL VMA4_S1 VMA6_DEL VMA6_S3
  vma2_DEL vma2_S vma5_DEL vma5_S
  vma11_DEL vma11_S vma22_DEL vma22_S
)

for s in "${MUT_STRAINS[@]}"; do
  bcftools isec -C -w1 -Oz -o "results/${s}_vs_WT.vcf.gz" "vcf/${s}.filt.vcf.gz" "vcf/WT.raw.vcf.gz"
done

PAIRS=(
  "VMA4_S1:VMA4_DEL"
  "VMA6_S3:VMA6_DEL"
  "vma2_S:vma2_DEL"
  "vma5_S:vma5_DEL"
  "vma11_S:vma11_DEL"
  "vma22_S:vma22_DEL"
)

for pair in "${PAIRS[@]}"; do
  SUP="${pair%%:*}"
  DEL="${pair##*:}"
  bcftools isec -C -w1 -Oz -o "results/${SUP}_vs_${DEL}.vcf.gz" \
    "vcf/${SUP}.filt.vcf.gz" "vcf/${DEL}.raw.vcf.gz" "vcf/WT.raw.vcf.gz"
done

for vcf_file in results/*_vs_*.vcf.gz; do
  name=$(basename "$vcf_file" .vcf.gz)
  snpEff -noStats "$DB" "$vcf_file" > "results/${name}.ann.vcf"

  echo -e "Chr\tPos\tRef\tAlt\tQual\tDepth\tGenotype\tRef_Alt_Reads\tGene_Name\tGene_ID\tImpact\tEffect\tDNA_Change\tProtein_Change" > "results/${name}.tsv"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t[%GT\t%AD]\t%INFO/ANN\n' "results/${name}.ann.vcf" \
  | awk -F'\t' 'BEGIN{OFS="\t"} {split($9, a, ","); split(a[1], b, "|"); print $1,$2,$3,$4,$5,$6,$7,$8,b[4],b[5],b[3],b[2],b[10],b[11]}' \
  >> "results/${name}.tsv"
done
