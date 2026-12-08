import csv, gzip, os, statistics, subprocess, time
from collections import defaultdict

t0 = time.time()
samples = [
    "WT", "VMA4_DEL", "VMA4_S1", "VMA6_DEL", "VMA6_S3",
    "vma2_DEL", "vma2_S", "vma5_DEL", "vma5_S",
    "vma11_DEL", "vma11_S", "vma22_DEL", "vma22_S"
]

pairs = [
    ("VMA4_S1", "VMA4_DEL"),
    ("VMA6_S3", "VMA6_DEL"),
    ("vma2_S", "vma2_DEL"),
    ("vma5_S", "vma5_DEL"),
    ("vma11_S", "vma11_DEL"),
    ("vma22_S", "vma22_DEL"),
]
sup_samples = [p[0] for p in pairs]

nuclear = ["I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI"]
chr_order = {c: i for i, c in enumerate(nuclear)}
exclude_orfs = {"YDL227C", "YBR127C", "YOR332W", "YKL080W", "YLR447C", "YPL234C", "YHR060W"}

chr_len = {}
with open("ref/S288C.fa.fai") as f:
    for line in f:
        p = line.strip().split("\t")
        if p[0] in nuclear:
            chr_len[p[0]] = int(p[1])

unique_genes = []
seen_orf = set()
ty_regions = defaultdict(list)

with gzip.open("ref/S288C.gff3.gz", "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[0] not in chr_len:
            continue
        chrom, ftype, s, e = p[0], p[2], int(p[3]), int(p[4])
        attrs = dict(item.split("=", 1) for item in p[8].split(";") if "=" in item)
        if ftype in ("transposable_element", "long_terminal_repeat"):
            ty_regions[chrom].append((s - 500, e + 500))
        gid = attrs.get("ID", "")
        if gid.startswith("gene:"):
            orf = gid.split(":", 1)[1]
            if orf not in seen_orf:
                seen_orf.add(orf)
                unique_genes.append((chrom, s, e, orf, attrs.get("Name", orf)))

unique_genes.sort(key=lambda x: (chr_order[x[0]], x[1], x[2]))

exclude_windows = defaultdict(list)
exclude_windows["XII"].append((450000, 495000))
for chrom, s, e, orf, gname in unique_genes:
    if orf in exclude_orfs:
        exclude_windows[chrom].append((s - 1500, e + 1500))

def is_excluded(chrom, pos):
    if chrom not in chr_len:
        return True
    for ws, we in exclude_windows[chrom]:
        if ws <= pos <= we:
            return True
    return False

def is_ty_mate(chrom, pos):
    for ts, te in ty_regions.get(chrom, []):
        if ts <= pos <= te:
            return True
    return False

medians = {}
for s in samples:
    with open(f"results/{s}_chr_cov.tsv") as f:
        d = {}
        for row in csv.DictReader(f, delimiter="\t"):
            c_col = "#rname" if "#rname" in row else "rname"
            d[row[c_col]] = float(row["meandepth"])
        medians[s] = statistics.median(d[c] for c in nuclear)

print("[1/2] 循序掃描 6 株演化株之大片段基因缺失／局部擴增...", flush=True)
with open("results/tmp_genes.bed", "w") as bed:
    for chrom, gs, ge, orf, gname in unique_genes:
        bed.write(f"{chrom}\t{gs-1}\t{ge}\t{orf}\t{gname}\n")

sup_bams = [f"bam/{s}.bam" for s in sup_samples]
bedcov_out = subprocess.check_output(["samtools", "bedcov", "results/tmp_genes.bed"] + sup_bams, text=True)

sup_cov = {s: {} for s in sup_samples}
cand_orfs = set()
for line in bedcov_out.splitlines():
    cols = line.split("\t")
    chrom, gs0, ge1, orf, gname = cols[0], int(cols[1]), int(cols[2]), cols[3], cols[4]
    if orf in exclude_orfs or (chrom == "XII" and 450000 <= gs0 <= 495000):
        continue
    length = max(1, ge1 - gs0)
    for idx, s in enumerate(sup_samples):
        val = (float(cols[5 + idx]) / length) / medians[s]
        sup_cov[s][orf] = val
        if val <= 0.40 or (val >= 2.2 and not (s == "vma5_S" and chrom == "XIII") and s != "vma22_S"):
            cand_orfs.add(orf)

cnv_hits = []
if cand_orfs:
    with open("results/tmp_cand.bed", "w") as bed:
        for chrom, gs, ge, orf, gname in unique_genes:
            if orf in cand_orfs:
                bed.write(f"{chrom}\t{gs-1}\t{ge}\t{orf}\t{gname}\n")
    ctrl_samples = ["WT"] + [p[1] for p in pairs]
    ctrl_bams = [f"bam/{s}.bam" for s in ctrl_samples]
    ctrl_out = subprocess.check_output(["samtools", "bedcov", "results/tmp_cand.bed"] + ctrl_bams, text=True)
    ctrl_cov = {s: {} for s in ctrl_samples}
    for line in ctrl_out.splitlines():
        cols = line.split("\t")
        gs0, ge1, orf = int(cols[1]), int(cols[2]), cols[3]
        length = max(1, ge1 - gs0)
        for idx, s in enumerate(ctrl_samples):
            ctrl_cov[s][orf] = (float(cols[5 + idx]) / length) / medians[s]

    for sup, dele in pairs:
        for chrom, gs, ge, orf, gname in unique_genes:
            if orf not in cand_orfs:
                continue
            c_wt = ctrl_cov["WT"][orf]
            c_del = ctrl_cov[dele][orf]
            c_sup = sup_cov[sup][orf]
            if c_wt >= 0.70 and c_del >= 0.70 and c_sup <= 0.35:
                cnv_hits.append([sup, "Large_Gene_Deletion", chrom, f"{gs}-{ge}", gname, orf,
                                 round(c_wt, 2), round(c_del, 2), round(c_sup, 2), "ORF depth dropped >50%"])
            elif c_del >= 0.60 and (c_sup / c_del) >= 2.2:
                if not (sup == "vma5_S" and chrom == "XIII") and sup != "vma22_S":
                    cnv_hits.append([sup, "Focal_Gene_Amplification", chrom, f"{gs}-{ge}", gname, orf,
                                     round(c_wt, 2), round(c_del, 2), round(c_sup, 2), f"{round(c_sup/c_del, 2)}x vs DEL"])

print(f"  -> [1/2] 基因深度掃描完成（耗時 {time.time()-t0:.1f} 秒）", flush=True)
print("[2/2] 掃描 6 株演化株的異常配對斷點（Ty 轉座子插入與結構重排）...", flush=True)

def collect_discordant(bam_path, region=None):
    cmd = ["samtools", "view", "-@", "4", "-F", "3854", "-q", "20", bam_path]
    if region:
        cmd.append(region)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    records = []
    for line in proc.stdout:
        cols = line.split("\t")
        chrom, pos = cols[2], int(cols[3])
        rnext, pnext, tlen = cols[6], int(cols[7]), abs(int(cols[8]))
        if is_excluded(chrom, pos):
            continue
        if (rnext != "=") or (tlen > 1500):
            mate_chr = chrom if rnext == "=" else rnext
            records.append((chrom, pos, is_ty_mate(mate_chr, pnext)))
    proc.wait()
    return records

def nearest_gene(chrom, pos):
    best = ("Intergenic", "-", 999999)
    for gc, gs, ge, orf, gname in unique_genes:
        if gc != chrom:
            continue
        if gs <= pos <= ge:
            return (gname, orf, 0)
        dist = min(abs(pos - gs), abs(pos - ge))
        if dist < best[2]:
            best = (gname, orf, dist)
    if best[2] <= 600:
        return (f"{best[0]}_promoter/flank({best[2]}bp)", best[1], best[2])
    return ("Intergenic(>600bp)", "-", best[2])

sv_hits = []
for i, (sup, dele) in enumerate(pairs, 1):
    print(f"  ({i}/6) 掃描 {sup} ...", flush=True)
    recs = collect_discordant(f"bam/{sup}.bam")
    bp_counts = defaultdict(int)
    ty_counts = defaultdict(int)
    for chrom, pos, is_ty in recs:
        b = (chrom, pos // 300)
        bp_counts[b] += 1
        if is_ty:
            ty_counts[b] += 1

    candidate_bins = sorted([b for b, cnt in bp_counts.items() if cnt >= 8])
    visited = set()
    for chrom, bidx in candidate_bins:
        if (chrom, bidx) in visited:
            continue
        visited.update([(chrom, bidx), (chrom, bidx + 1)])
        sup_cnt = bp_counts[(chrom, bidx)] + bp_counts[(chrom, bidx + 1)]
        ty_cnt  = ty_counts[(chrom, bidx)] + ty_counts[(chrom, bidx + 1)]
        if sup_cnt < 10:
            continue

        ws = max(1, bidx * 300 - 150)
        we = min(chr_len[chrom], (bidx + 2) * 300 + 150)
        reg = f"{chrom}:{ws}-{we}"
        del_cnt = len(collect_discordant(f"bam/{dele}.bam", reg))
        wt_cnt  = len(collect_discordant("bam/WT.bam", reg))

        if del_cnt <= 2 and wt_cnt <= 2:
            approx_pos = bidx * 300 + 150
            gname, orf, _ = nearest_gene(chrom, approx_pos)
            sv_type = "Ty_Retrotransposon_Insertion" if ty_cnt >= 3 else "SV_Breakpoint(Del/Inv/Dup)"
            sv_hits.append([
                sup, sv_type, chrom, f"~{approx_pos}", gname, orf,
                wt_cnt, del_cnt, sup_cnt, f"Ty_mates={ty_cnt}"
            ])

for tmp in ["results/tmp_genes.bed", "results/tmp_cand.bed"]:
    if os.path.exists(tmp):
        os.remove(tmp)

all_hits = cnv_hits + sv_hits
header = ["Strain", "Event_Type", "Chr", "Position", "Affected_Gene", "Gene_ID", "WT_Val", "DEL_Val", "SUP_Val", "Evidence"]

with open("results/sv_and_ty_candidates.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(header)
    w.writerows(all_hits)

print(f"\n=== 第一步完成（總耗時 {time.time()-t0:.1f} 秒）：共偵測到 {len(all_hits)} 個演化株獨有大片段變異 / Ty 插入候選 ===")
if all_hits:
    print("\t".join(header))
    for r in all_hits:
        print("\t".join(map(str, r)))
else:
    print("6 株演化株均未發現額外的大片段基因缺失、局部高倍擴增或新型 Ty 轉座子插入。")
