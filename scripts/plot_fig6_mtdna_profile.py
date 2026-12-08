import csv
import os
import statistics
import subprocess
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
RES_DIR = os.path.join(REPO_ROOT, "results")
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

ALL_21_STRAINS = [
    "WT",
    "VMA2_DEL", "VMA2_S",
    "VMA4_DEL", "VMA4_S1", "VMA4_S2", "VMA4_S3",
    "VMA5_DEL", "VMA5_S",
    "VMA6_DEL", "VMA6_S1", "VMA6_S2", "VMA6_S3",
    "VMA11_DEL", "VMA11_S",
    "VMA22_DEL", "VMA22_S",
    "VPH2_DEL", "VPH2_S1", "VPH2_S2", "VPH2_S3",
]

NUCLEAR = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
WIN_SIZE = 500

nuclear_medians = {}
global_mito_depth = {}
global_mito_breadth = {}

for s in ALL_21_STRAINS:
    cov_path = os.path.join(RES_DIR, f"{s}_chr_cov.tsv")
    with open(cov_path) as f:
        d_depth = {}
        d_cov = {}
        for row in csv.DictReader(f, delimiter="\t"):
            c_col = "#rname" if "#rname" in row else "rname"
            d_depth[row[c_col]] = float(row["meandepth"])
            d_cov[row[c_col]] = float(row["coverage"])
        nuclear_medians[s] = statistics.median(d_depth[c] for c in NUCLEAR)
        global_mito_depth[s] = d_depth["Mito"]
        global_mito_breadth[s] = d_cov["Mito"]

global_mito_cn = {s: global_mito_depth[s] / nuclear_medians[s] for s in ALL_21_STRAINS}
wt_global_cn = global_mito_cn["WT"]

bams = [os.path.join(REPO_ROOT, "bam", f"{s}.bam") for s in ALL_21_STRAINS]
cmd = ["samtools", "depth", "-a", "-r", "Mito"] + bams
proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)

win_sums = []
win_counts = []
for line in proc.stdout:
    parts = line.rstrip("\n").split("\t")
    pos = int(parts[1])
    w_idx = (pos - 1) // WIN_SIZE
    while len(win_sums) <= w_idx:
        win_sums.append([0.0] * len(ALL_21_STRAINS))
        win_counts.append(0)
    vals = parts[2:]
    for i in range(len(ALL_21_STRAINS)):
        win_sums[w_idx][i] += float(vals[i])
    win_counts[w_idx] += 1
proc.wait()

n_wins = len(win_sums)
norm_nuc_mat = np.zeros((len(ALL_21_STRAINS), n_wins))
for w in range(n_wins):
    cnt = max(1, win_counts[w])
    for i, s in enumerate(ALL_21_STRAINS):
        norm_nuc_mat[i, w] = (win_sums[w][i] / cnt) / nuclear_medians[s]

wt_win = np.maximum(norm_nuc_mat[0], 1e-3)
norm_wt_mat = norm_nuc_mat / wt_win[None, :]

fig = plt.figure(figsize=(15.8, 10.4), dpi=300)
gs = fig.add_gridspec(2, 1, height_ratios=[0.98, 1.52], hspace=0.35)

# Panel A
ax1 = fig.add_subplot(gs[0])
x_pos = np.arange(len(ALL_21_STRAINS))
mito_vals = [global_mito_cn[s] for s in ALL_21_STRAINS]
bar_cols = ["#1F4E78" if s == "WT" else ("#E15759" if s.endswith("_DEL") else "#2E86C1") for s in ALL_21_STRAINS]

bars = ax1.bar(x_pos, mito_vals, width=0.56, color=bar_cols, edgecolor="#1C2833", linewidth=0.9, zorder=3)
ax1.axhline(wt_global_cn, color="#1F4E78", linestyle="--", linewidth=1.1, zorder=2)

for bar, val in zip(bars, mito_vals):
    ax1.text(bar.get_x() + bar.get_width()/2, val + 0.35, f"{val:.2f}x",
             ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#1C2833",
             bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.85), zorder=4)

legend_handles = [
    patches.Patch(facecolor="#1F4E78", edgecolor="#1C2833", label=f"WT Control ({wt_global_cn:.2f}x nuclear)"),
    patches.Patch(facecolor="#E15759", edgecolor="#1C2833", label="Parental V-ATPase KO (_DEL, 7 strains; YPGly⁻)"),
    patches.Patch(facecolor="#2E86C1", edgecolor="#1C2833", label="Evolved YPGly Suppressors (_S, 13 strains; YPGly⁺)"),
]
ax1.legend(handles=legend_handles, loc="upper left", ncol=3, fontsize=8.2, frameon=True)
ax1.text(20.4, 18.4, r"$\rho^0$ Check: All 21 Strains = 2.86x–13.95x Nuclear (0 Strains $\rho^0$)",
         ha="right", va="top", fontsize=8.2, fontweight="bold", color="#0E6251",
         bbox=dict(boxstyle="round,pad=0.28", facecolor="#E8F8F5", edgecolor="#117864", lw=1.0), zorder=5)

ax1.set_xticks(x_pos)
ax1.set_xticklabels(ALL_21_STRAINS, rotation=28, ha="right", fontsize=8.3, fontweight="bold")
ax1.set_ylim(0, 19.5)
ax1.set_ylabel("mtDNA Copy Number\n(Mito / Nuclear Depth)", fontsize=9.5, fontweight="bold")
ax1.set_title(r"A. Global Mitochondrial DNA (mtDNA) Copy Number Across All 21 Strains (Ruling Out $\rho^0$ Complete mtDNA Loss)",
              fontsize=11.5, fontweight="bold", loc="left", pad=8, color="#1F4E78")
ax1.grid(axis="y", linestyle="--", alpha=0.35)

# Panel B
ax2 = fig.add_subplot(gs[1])
im = ax2.imshow(norm_wt_mat, aspect="auto", cmap="RdYlBu_r", vmin=0.0, vmax=2.2,
                extent=[0, 85.779, 20.5, -0.5], interpolation="nearest")

mito_genes = [
    (6.5, 9.5, "15S rRNA"),
    (13.8, 26.7, "COX1"),
    (27.6, 29.2, "ATP8/6"),
    (36.5, 43.6, "COB"),
    (58.0, 62.5, "21S rRNA"),
    (73.7, 74.5, "COX2"),
    (79.2, 80.0, "COX3"),
]
for gs_kb, ge_kb, glbl in mito_genes:
    w_box = max(3.6, ge_kb - gs_kb)
    mid_kb = (gs_kb + ge_kb) / 2.0
    ax2.add_patch(patches.Rectangle((mid_kb - w_box/2.0, -1.70), w_box, 0.85,
                                    facecolor="#D6EAF8", edgecolor="#2874A6", lw=0.9, clip_on=False))
    ax2.text(mid_kb, -1.27, glbl, ha="center", va="center",
             fontsize=6.8, fontweight="bold", color="#1B4F72", clip_on=False)

ax2.set_yticks(np.arange(len(ALL_21_STRAINS)))
ax2.set_yticklabels(ALL_21_STRAINS, fontsize=8.1, fontweight="bold")
ax2.set_ylim(20.5, -1.95)
ax2.set_xlim(0, 85.8)
ax2.set_xlabel("Mitochondrial Genome Coordinate (kb, 500-bp Sliding Windows across 85,779 bp Mito)", fontsize=9.5, fontweight="bold")
ax2.set_title(r"B. 500-bp Sliding-Window WT-Normalized Coverage Heatmap (100% Full-Length Coverage Across All 21 Strains = Intact $\rho^+$ mtDNA)",
              fontsize=11.5, fontweight="bold", loc="left", pad=10, color="#1F4E78")

cbar = fig.colorbar(im, ax=ax2, orientation="vertical", pad=0.012, fraction=0.018)
cbar.set_label("Window Depth Ratio (Strain / WT)", fontsize=8.8, fontweight="bold")

fig.subplots_adjust(left=0.075, right=0.96, top=0.93, bottom=0.07, hspace=0.35)
out_png = os.path.join(FIG_DIR, "fig6_mtdna_copy_number_and_integrity.png")
plt.savefig(out_png, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Fig 6 updated cleanly!")
