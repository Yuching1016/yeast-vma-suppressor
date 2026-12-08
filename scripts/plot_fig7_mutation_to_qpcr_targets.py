import os
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
OUT_PNG = os.path.join(FIG_DIR, "fig7_mutation_to_qpcr_targets.png")

fig = plt.figure(figsize=(17.2, 8.6), dpi=300, facecolor="white")
gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.15], wspace=0.32)

# --- Panel A: Upstream Drivers -> Priority qPCR Downstream Genes ---
ax1 = fig.add_subplot(gs[0], facecolor="white")
ax1.set_xlim(0, 100)
ax1.set_ylim(0, 100)
ax1.axis("off")
ax1.set_title("A. Upstream Drivers to Priority qPCR Downstream Genes",
              fontsize=11.5, fontweight="bold", loc="left", pad=12, color="#1F4E78")

axes_rows = [
    ("ROX1 LoF\n(5/13 strains)",         "#2E86C1", 82.0, "HEM13 (+ FET4 known)", "Heme biosynthesis & known ROX1 repression"),
    ("Chr XIII Disomy\n(3/13 strains)",     "#C0392B", 63.0, "FET4",                 "Iron uptake via Chr XIII dosage & ROX1 link"),
    ("BEM2 / Chr V\n(3/13 strains)",      "#D35400", 44.0, "RHO1",                 "Known RhoGAP-GTPase substrate / polarity axis"),
    ("WHI2 / TORC1\n(Stress pathway)",    "#7D3C98", 25.0, "ATG8",                 "Known TORC1-autophagy / stress readout"),
    ("CBP1 / VMA11_S\n(Mito rescue)",     "#16A085",  8.5, "COB",                  "Mitochondrial COB transcript stability"),
]

for up_lbl, col, yc, gene_txt, desc_txt in axes_rows:
    ax1.add_patch(patches.FancyBboxPatch((2.0, yc - 5.2), 27.0, 10.4, boxstyle="round,pad=0.2",
                                         facecolor=col, edgecolor="#1C2833", lw=1.1, alpha=0.92, zorder=3))
    ax1.text(15.5, yc, up_lbl, ha="center", va="center", color="white", fontsize=8.0, fontweight="bold", zorder=4)

    ax1.annotate("", xy=(38.5, yc), xytext=(29.5, yc),
                 arrowprops=dict(arrowstyle="-|>", color=col, lw=1.8), zorder=3)
    ax1.text(34.0, yc + 2.0, "Target", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=col)

    ax1.add_patch(patches.FancyBboxPatch((39.0, yc - 5.5), 58.5, 11.0, boxstyle="round,pad=0.2",
                                         facecolor="#F8FAFC", edgecolor=col, lw=1.3, zorder=2))
    ax1.text(41.2, yc + 1.5, gene_txt, ha="left", va="center", color="#1C2833", fontsize=8.8, fontweight="bold", zorder=4)
    ax1.text(41.2, yc - 2.5, desc_txt, ha="left", va="center", color="#475569", fontsize=7.5, zorder=4)

# --- Panel B: qPCR Target & Reference Matrix ---
ax2 = fig.add_subplot(gs[1], facecolor="white")
ax2.set_title("B. Priority qPCR Panel & Known / Expected Links (_S vs. _DEL)",
              fontsize=11.5, fontweight="bold", loc="left", pad=12, color="#1F4E78")

genes_y = [
    "HEM13 (ROX1 / heme)",
    "FET4 (Chr XIII & ROX1)",
    "RHO1 (BEM2 / RhoGAP)",
    "ATG8 (TORC1 stress)",
    "COB (CBP1 / mtDNA)",
    "ACT1 (Housekeeping Ref)",
]
strains_x = ["ROX1_S", "ChrXIII_S", "BEM2 / ChrV_S", "VMA11_S"]

# 1 = Expected UP (↑), 2 = Known regulatory/pathway link, 0 = Baseline / Ref
mat = np.array([
    [1, 0, 0, 0],  # HEM13
    [2, 1, 0, 0],  # FET4 (Known ROX1 repression + Chr XIII dosage UP)
    [0, 0, 2, 0],  # RHO1 (Known BEM2 RhoGAP substrate)
    [0, 0, 0, 2],  # ATG8 (Known TORC1-autophagy link)
    [0, 0, 0, 1],  # COB
    [0, 0, 0, 0],  # ACT1
])

nrows, ncols = mat.shape
for r in range(nrows):
    for c in range(ncols):
        val = mat[r, c]
        if r == nrows - 1:
            fc, txt, tc = "#E2E8F0", "ACT1 Ref", "#334155"
        elif val == 1:
            fc, txt, tc = "#16A085", "UP (↑)", "white"
        elif val == 2:
            fc, txt, tc = "#2E86C1", "Known", "white"
        else:
            fc, txt, tc = "#F8FAFC", "—", "#64748B"
        rect = patches.Rectangle((c, nrows - 1 - r), 1, 1, facecolor=fc, edgecolor="#1C2833", lw=1.0)
        ax2.add_patch(rect)
        ax2.text(c + 0.5, nrows - 1 - r + 0.5, txt, ha="center", va="center",
                 fontsize=8.2, fontweight="bold", color=tc)

ax2.set_xlim(0, ncols)
ax2.set_ylim(0, nrows)
ax2.set_xticks(np.arange(ncols) + 0.5)
ax2.set_xticklabels(strains_x, fontsize=8.4, fontweight="bold", color="#1C2833")
ax2.set_yticks(np.arange(nrows) + 0.5)
ax2.set_yticklabels(genes_y[::-1], fontsize=8.4, fontweight="bold", color="#1C2833")
ax2.tick_params(length=0)

fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved Fig 7 with 'Known' labels: {OUT_PNG}")
