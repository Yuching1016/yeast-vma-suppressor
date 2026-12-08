import csv, gzip, os, statistics, subprocess

samples = [
    "WT", "VMA4_DEL", "VMA4_S1", "VMA6_DEL", "VMA6_S3",
    "vma2_DEL", "vma2_S", "vma5_DEL", "vma5_S",
    "vma11_DEL", "vma11_S", "vma22_DEL", "vma22_S"
]

orf_map = {
    "YDL227C": "HO",
    "YBR127C": "VMA2",
    "YOR332W": "VMA4",
    "YKL080W": "VMA5",
    "YLR447C": "VMA6",
    "YPL234C": "VMA11",
    "YHR060W": "VMA22",
    "YOR202W": "HIS3",
    "YCL018W": "LEU2",
    "YLR303W": "MET15",
    "YEL021W": "URA3",
    "YBR115C": "LYS2",
}
knockout_loci = ["HO", "VMA2", "VMA4", "VMA5", "VMA6", "VMA11", "VMA22"]
aux_genes = ["HIS3", "LEU2", "MET15", "URA3", "LYS2"]

# 1. 透過系統 ORF 代碼從 GFF3 擷取精準座標（相容 gene 與 pseudogene 註解）
coords = {}
with gzip.open("ref/S288C.gff3.gz", "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
        gid = attrs.get("ID", "")
        if gid.startswith("gene:"):
            orf = gid.split(":", 1)[1]
            if orf in orf_map and orf_map[orf] not in coords:
                coords[orf_map[orf]] = (parts[0], int(parts[3]), int(parts[4]))

# 2. 建立 KanMX + HO 與 6 個 VMA 上下游 1kb 側翼區的迷你參考檔
with open("ref/target_windows.bed", "w") as bed, open("ref/junction_check.fa", "w") as jfa:
    with open("ref/pFA6a_kanMX4.fa") as kf:
        jfa.write(kf.read().strip() + "\n")
    for g in knockout_loci:
        chrom, s, e = coords[g]
        ws, we = max(1, s - 1000), e + 1000
        bed.write(f"{chrom}\t{ws-1}\t{we}\n")
        seq = subprocess.check_output(["samtools", "faidx", "ref/S288C.fa", f"{chrom}:{ws}-{we}"], text=True)
        lines = seq.strip().splitlines()
        jfa.write(f">{g}_locus\n" + "\n".join(lines[1:]) + "\n")

subprocess.run(["bwa", "index", "ref/junction_check.fa"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
subprocess.run(["samtools", "faidx", "ref/junction_check.fa"], check=True)

# 3. 讀取各樣本核基因體中位深度作為 1.00 基準
nuclear = ["I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI"]
medians = {}
for s in samples:
    with open(f"results/{s}_chr_cov.tsv") as f:
        d = {}
        for row in csv.DictReader(f, delimiter="\t"):
            c_col = "#rname" if "#rname" in row else "rname"
            d[row[c_col]] = float(row["meandepth"])
        medians[s] = statistics.median(d[c] for c in nuclear)

def region_mean_depth(bam_path, region):
    out = subprocess.check_output(["samtools", "depth", "-a", "-r", region, bam_path], text=True)
    vals = [int(line.split("\t")[2]) for line in out.splitlines() if line]
    return (sum(vals) / len(vals)) if vals else 0.0

# 4. 逐一驗證每個菌株
rows_out = []
header = ["Sample"] + knockout_loci + ["KanMX", "Backbone", "KanMX_Junction(Reads)"] + aux_genes
rows_out.append(header)

for s in samples:
    bam = f"bam/{s}.bam"
    med = medians[s]
    gene_ratios = {}
    for g in knockout_loci + aux_genes:
        chrom, gs, ge = coords[g]
        gene_ratios[g] = round(region_mean_depth(bam, f"{chrom}:{gs}-{ge}") / med, 2)

    subprocess.run(f"samtools view -b -L ref/target_windows.bed -U results/tmp_other.bam {bam} > results/tmp_win.bam", shell=True, check=True)
    subprocess.run("samtools view -b -f 4 results/tmp_other.bam > results/tmp_unmap.bam", shell=True, check=True)
    subprocess.run(
        "samtools cat results/tmp_win.bam results/tmp_unmap.bam | samtools sort -n -@ 4 - "
        "| samtools fastq -s /dev/null -0 /dev/null - 2>/dev/null "
        "| bwa mem -p -t 4 ref/junction_check.fa - 2>/dev/null "
        "| samtools sort -@ 4 -o results/tmp_junc.bam",
        shell=True, check=True
    )
    subprocess.run(["samtools", "index", "results/tmp_junc.bam"], check=True)

    kanmx_cov = round(region_mean_depth("results/tmp_junc.bam", "pFA6a_kanMX4:1-1470") / med, 2)
    bb_cov = round(region_mean_depth("results/tmp_junc.bam", "pFA6a_kanMX4:1600-3900") / med, 2)

    junc_counts = {g: 0 for g in knockout_loci}
    sam_out = subprocess.check_output(["samtools", "view", "-F", "260", "results/tmp_junc.bam"], text=True)
    for line in sam_out.splitlines():
        cols = line.split("\t")
        rname, rnext = cols[2], cols[6]
        if rname == "pFA6a_kanMX4" and rnext.endswith("_locus"):
            junc_counts[rnext.replace("_locus", "")] += 1
        elif rname.endswith("_locus") and rnext == "pFA6a_kanMX4":
            junc_counts[rname.replace("_locus", "")] += 1
        else:
            for tag in cols[11:]:
                if tag.startswith("SA:Z:"):
                    if (rname == "pFA6a_kanMX4" and "_locus," in tag) or (rname.endswith("_locus") and "pFA6a_kanMX4," in tag):
                        loc = rname if rname.endswith("_locus") else tag.split(":")[2].split(",")[0]
                        junc_counts[loc.replace("_locus", "")] += 1

    hits = [f"{g}({cnt})" for g, cnt in junc_counts.items() if cnt > 0]
    junc_str = ",".join(hits) if hits else "None"

    row = [s] + [gene_ratios[g] for g in knockout_loci] + [kanmx_cov, bb_cov, junc_str] + [gene_ratios[g] for g in aux_genes]
    rows_out.append(row)

for tmp in ["results/tmp_other.bam", "results/tmp_win.bam", "results/tmp_unmap.bam", "results/tmp_junc.bam", "results/tmp_junc.bam.bai"]:
    if os.path.exists(tmp):
        os.remove(tmp)

with open("results/strain_genotype_verification.tsv", "w", newline="") as f:
    csv.writer(f, delimiter="\t").writerows(rows_out)

print("\n=== 13 株菌基因型與 KanMX 替換驗證表 (含 WT hoΔ::kanMX4) ===")
for r in rows_out:
    print(f"{r[0]:<11}" + "".join(f"{str(x):>6}" for x in r[1:8]) + f"{str(r[8]):>7}{str(r[9]):>9}  {str(r[10]):<22}" + "".join(f"{str(x):>6}" for x in r[11:]))
