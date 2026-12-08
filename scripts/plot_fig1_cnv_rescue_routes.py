import csv
import os
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
TSV_PATH = os.path.join(REPO_ROOT, "results", "all_21strains_aneuploidy.tsv")
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
OUT_PNG = os.path.join(FIG_DIR, "fig1_cnv_and_rescue_routes.png")

with open(TSV_PATH) as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = [r for r in reader if r["Chr"] != "Mito"]

chrs = [r["Chr"] for r in rows]
wt = np.array([float(r["WT"]) for r in rows])
all_muts = [c for c in rows[0].keys() if c not in ("Chr", "WT")]

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(15.5, 9.0), dpi=300, gridspec_kw={"height_ratios": [1.3, 1.1]})
x = np.arange(len(chrs))

highlights = {
    "VMA5_S":    ("#E15759", "^", "VMA5_S (Chr XIII disomy: 1.87x WT)"),
    "VMA4_S2":   ("#9467BD", "v", "VMA4_S2 (Chr XIII disomy: 1.85x WT)"),
    "VMA4_S3":   ("#8C564B", "<", "VMA4_S3 (Chr XIII disomy: 1.86x WT)"),
    "VPH2_S3":   ("#2CA02C", "o", "VPH2_S3 (Chr V disomy: 1.66x WT)"),
    "VMA22_DEL": ("#4E79A7", "s", "VMA22_DEL (Chr III disomy: 2.05x WT)"),
    "VMA22_S":   ("#F28E2B", "D", "VMA22_S (2n polyploid + complex aneuploidy)"),
}

euploid_plotted = False
for s in all_muts:
    if s in highlights:
        continue
    lbl = "14 euploid 1n strains (VMA2/6/11, VMA4_DEL/S1, VMA5_DEL, VPH2_DEL/S1/S2)" if not euploid_plotted else None
    euploid_plotted = True
    vals = np.array([float(r[s]) for r in rows]) / wt
    ax1.plot(x, vals, color="#BDBDBD", linewidth=1.0, alpha=0.70, label=lbl)

for s, (col, mk, lbl) in highlights.items():
    vals = np.array([float(r[s]) for r in rows]) / wt
    ax1.plot(x, vals, color=col, marker=mk, linewidth=2.0, markersize=5.8, label=lbl, zorder=4)

ax1.axhline(1.0, color="#333333", linestyle="--", linewidth=1.0)
ax1.axhline(2.0, color="#D62728", linestyle=":", linewidth=1.2, label="2.0x WT (Disomy reference)")

ax1.annotate("Convergent Chr XIII Disomy (1.85–1.87x WT)\nVMA5_S, VMA4_S2, VMA4_S3 [FET4, STV1, YAP1]",
             xy=(12, 1.866), xytext=(12.35, 1.56),
             arrowprops=dict(arrowstyle="->", color="#E15759", lw=1.4), fontsize=8.3, fontweight="bold", color="#C0392B")
ax1.annotate("VPH2_S3: Chr V (1.66x WT)\n[BEM2, ICL1, ILV1]", xy=(4, 1.660), xytext=(4.6, 1.50),
             arrowprops=dict(arrowstyle="->", color="#2CA02C", lw=1.3), fontsize=8.3, fontweight="bold", color="#2CA02C")
ax1.annotate("VMA22_DEL: Chr III (2.05x WT)", xy=(2, 2.046), xytext=(2.5, 1.88),
             arrowprops=dict(arrowstyle="->", color="#4E79A7", lw=1.3), fontsize=8.3, fontweight="bold", color="#4E79A7")

ax1.set_ylabel("Copy Number Ratio (Strain / WT)", fontsize=9.5, fontweight="bold")
ax1.set_title("A. Chromosome Copy Number Profiles Across All 20 V-ATPase Mutant & YPGly-Rescuing Suppressor Strains",
              fontsize=11.5, fontweight="bold", loc="left", pad=8, color="#1F4E78")
ax1.set_xticks(x)
ax1.set_xticklabels(chrs, fontsize=9.5)
ax1.set_ylim(0.58, 2.42)
ax1.grid(axis="y", linestyle="--", alpha=0.3)
ax1.legend(ncol=3, fontsize=7.8, loc="upper right", frameon=True)

backgrounds = [
    "VMA2_S\n(V1 B)", "VMA4_S1\n(V1 E)", "VMA4_S2\n(V1 E)", "VMA4_S3\n(V1 E)",
    "VMA5_S\n(V1 C)", "VMA6_S1\n(V0 d)", "VMA6_S2\n(V0 d)", "VMA6_S3\n(V0 d)",
    "VMA11_S\n(V0 c')", "VMA22_S\n(V0 ER)",
    "VPH2_S1\n(V0 ER)", "VPH2_S2\n(V0 ER)", "VPH2_S3\n(V0 ER)"
]
categories = [
    "ROX1 LoF\n(Hypoxic/Fe)",
    "Other Driver\nPoint Mutations",
    "Chromosome\nAneuploidy",
    "Whole-Genome\nPolyploidy (2n)"
]
mat = np.array([
    [2, 2, 0, 0, 0, 2, 2, 2, 0, 0, 0, 0, 0],
    [0, 1, 0, 1, 0, 0, 0, 0, 2, 1, 2, 2, 1],
    [0, 0, 2, 2, 2, 0, 0, 0, 0, 2, 0, 0, 2],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0],
])
cmap = ListedColormap(["#F2F2F2", "#FDBE85", "#2B8CBE"])
ax2.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=2)

cell_labels = [
    ["p.Thr313fs\n(94%)", "p.His75Asn\n(100%)", "—", "—", "—", "p.Leu293fs\n(98%)", "p.Leu293fs\n(89%)", "p.Lys52*\n(100%)", "—", "—", "—", "—", "—"],
    ["—", "PKH2\np.His511Asp", "—", "XRS2\np.Met716Ile", "—", "—", "—", "—", "WHI2, APL5,\nCBP1", "BUD27\np.Thr529Ile", "BEM2\np.Tyr2048Cys", "BEM2\np.Tyr2048Cys", "ILV1, ICL1\n(on Chr V)"],
    ["—", "—", "Chr XIII\n(1.85x)", "Chr XIII\n(1.86x)", "Chr XIII\n(1.87x)", "—", "—", "—", "—", "Chr I,III,V,\nVII,VIII,IX", "—", "—", "Chr V\n(1.66x)"],
    ["—", "—", "—", "—", "—", "—", "—", "—", "—", "2n +\nAneuploid", "—", "—", "—"],
]
for i in range(len(categories)):
    for j in range(len(backgrounds)):
        txt_color = "white" if mat[i, j] == 2 else "#222222"
        weight = "bold" if mat[i, j] > 0 else "normal"
        ax2.text(j, i, cell_labels[i][j], ha="center", va="center", color=txt_color, fontsize=7.6, fontweight=weight)

ax2.set_xticks(np.arange(len(backgrounds)))
ax2.set_xticklabels(backgrounds, fontsize=8.2, fontweight="bold")
ax2.set_yticks(np.arange(len(categories)))
ax2.set_yticklabels(categories, fontsize=8.6, fontweight="bold")
ax2.set_title("B. Convergent & Divergent Evolutionary Routes Rescuing Mitochondrial Respiration (YPGly Growth) Across All 13 Suppressors",
              fontsize=11.5, fontweight="bold", loc="left", pad=8, color="#1F4E78")
ax2.set_xticks(np.arange(-0.5, len(backgrounds), 1), minor=True)
ax2.set_yticks(np.arange(-0.5, len(categories), 1), minor=True)
ax2.grid(which="minor", color="white", linestyle="-", linewidth=2)
ax2.tick_params(which="minor", bottom=False, left=False)

plt.tight_layout()
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PNG}")
