#!/usr/bin/env bash
set -euo pipefail

NEW_SAMPLES=("VMA4_S2" "VMA4_S3")
THREADS=8

echo "=== [1/4] 搜尋 VMA4_S2 與 VMA4_S3 原始 FASTQ 檔案 ==="
FIRST_FILE=$(find "/mnt/c/Users/admin/OneDrive/桌面/北醫/實驗室/大四上/NGS" "/mnt/c/Users/admin/Downloads" "$HOME/yeast_ngs" -maxdepth 4 -name "VMA4_S2_R1.fastq*" 2>/dev/null | head -n 1)

if [ -z "$FIRST_FILE" ]; then
    echo "錯誤：找不到 VMA4_S2_R1.fastq*，請確認檔案位置。"
    exit 1
fi

RAW_DIR=$(dirname "$FIRST_FILE")
echo "  -> 找到原始定序資料夾：$RAW_DIR"

if command -v bwa-mem2 >/dev/null 2>&1; then
    ALIGNER="bwa-mem2"
else
    ALIGNER="bwa"
fi

SNPEFF_DB=""
SNPEFF_DATA=$(find "$CONDA_PREFIX" -type d -name "data" 2>/dev/null | head -n 1 || true)
if [ -n "$SNPEFF_DATA" ] && [ -d "$SNPEFF_DATA" ]; then
    SNPEFF_DB=$(ls "$SNPEFF_DATA" | grep -E "R64|cerevisiae|S288C" | head -n 1 || true)
fi
SNPEFF_DB="${SNPEFF_DB:-R64-1-1.115}"
echo "  -> 比對工具：$ALIGNER | snpEff 資料庫：$SNPEFF_DB"

echo ""
echo "=== [2/4] 執行 fastp 品管、全基因體比對與染色體覆蓋深度計算 ==="
for S in "${NEW_SAMPLES[@]}"; do
    R1=$(ls "$RAW_DIR/${S}_R1.fastq"* 2>/dev/null | head -n 1)
    R2=$(ls "$RAW_DIR/${S}_R2.fastq"* 2>/dev/null | head -n 1)
    if [ -z "$R1" ] || [ -z "$R2" ]; then
        echo "錯誤：找不到 ${S} 的 R1 或 R2 檔案！"
        exit 1
    fi

    echo "  -> 處理樣本：$S"
    fastp -w $THREADS \
        -i "$R1" -I "$R2" \
        -o "fastp_out/${S}_R1.clean.fq.gz" -O "fastp_out/${S}_R2.clean.fq.gz" \
        -j "fastp_out/${S}_fastp.json" -h "fastp_out/${S}_fastp.html" >/dev/null 2>&1

    $ALIGNER mem -t $THREADS -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" \
        ref/S288C.fa "fastp_out/${S}_R1.clean.fq.gz" "fastp_out/${S}_R2.clean.fq.gz" 2>/dev/null | \
        samtools sort -@ $THREADS -o "bam/${S}.bam"

    samtools index -@ $THREADS "bam/${S}.bam"
    samtools coverage "bam/${S}.bam" > "results/${S}_chr_cov.tsv"
done

echo ""
echo "=== [3/4] 執行 bcftools 變異偵測與 snpEff 功能註解 ==="
for S in "${NEW_SAMPLES[@]}"; do
    echo "  -> Calling & annotating variants: $S"
    bcftools mpileup -Ou -f ref/S288C.fa -a FORMAT/AD,FORMAT/DP "bam/${S}.bam" 2>/dev/null | \
        bcftools call --ploidy 2 -mv -Oz -o "vcf/${S}.raw.vcf.gz"
    bcftools index -f "vcf/${S}.raw.vcf.gz"

    snpEff -Xmx4g -noStats "$SNPEFF_DB" "vcf/${S}.raw.vcf.gz" 2>/dev/null | \
        bgzip -c > "vcf/${S}.ann.vcf.gz"
    bcftools index -f "vcf/${S}.ann.vcf.gz"
done
