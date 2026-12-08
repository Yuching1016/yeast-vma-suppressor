import os
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import ListedColormap

OUT_DIR = "/mnt/c/Users/admin/OneDrive/桌面/北醫/實驗室/大四上/NGS/github_upload/figures"
os.makedirs(OUT_DIR, exist_ok=True)

# ==========================================================
# 圖 1：all_vma_suppressors_summary.png（染色體拷貝數＋逃逸路線熱圖）
# ==========================================================
chrs = ["I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI"]
aneu_data = {
    "WT":        [1.18, 0.97, 1.08, 0.80, 1.06, 1.17, 0.95, 1.09, 1.12, 0.99, 1.01, 1.53, 0.97, 0.99, 0.93, 0.92],
    "VMA4_DEL":  [1.15, 0.97, 1.07, 0.85, 1.04, 1.14, 0.95, 1.09, 1.08, 0.99, 1.01, 1.58, 0.96, 0.99, 0.94, 0.93],
    "VMA4_S1":   [1.14, 0.97, 1.08, 0.83, 1.04, 1.14, 0.93, 1.10, 1.07, 0.99, 1.01, 1.48, 0.96, 0.98, 0.93, 0.93],
    "VMA6_DEL":  [1.18, 0.97, 1.10, 0.83, 1.04, 1.16, 0.93, 1.09, 1.10, 0.98, 1.02, 1.44, 0.95, 0.98, 0.92, 0.91],
    "VMA6_S3":   [1.19, 0.97, 1.10, 0.85, 1.04, 1.18, 0.93, 1.09, 1.10, 0.98, 1.01, 1.57, 0.95, 0.99, 0.93, 0.92],
    "vma2_DEL":  [1.26, 0.97, 1.10, 0.85, 1.05, 1.16, 0.94, 1.09, 1.09, 0.99, 1.01, 1.62, 0.97, 0.99, 0.95, 0.94],
    "vma2_S":    [1.27, 0.96, 1.11, 0.82, 1.05, 1.22, 0.92, 1.08, 1.10, 0.99, 1.01, 1.56, 0.98, 0.98, 0.92, 0.92],
    "vma5_DEL":  [1.25, 0.97, 1.07, 0.90, 1.04, 1.16, 0.96, 1.05, 1.06, 1.00, 1.00, 1.66, 0.99, 0.98, 0.96, 0.96],
    "vma5_S":    [1.24, 0.93, 1.10, 0.78, 1.02, 1.22, 0.89, 1.04, 1.08, 0.97, 0.98, 1.46, 1.81, 0.94, 0.88, 0.88],
    "vma11_DEL": [1.16, 0.97, 1.10, 0.87, 1.04, 1.12, 0.94, 1.08, 1.08, 1.00, 1.00, 2.02, 0.97, 0.99, 0.95, 0.95],
    "vma11_S":   [1.22, 0.97, 1.05, 0.91, 1.03, 1.15, 0.95, 1.05, 1.06, 1.00, 1.00, 1.76, 0.98, 0.98, 0.96, 0.94],
    "vma22_DEL": [1.21, 0.96, 2.21, 0.84, 1.05, 1.18, 0.92, 1.09, 1.11, 0.99, 1.01, 1.75, 0.99, 0.99, 0.92, 0.92],
    "vma22_S":   [1.44, 0.81, 1.70, 0.76, 1.27, 0.92, 1.17, 1.31, 1.30, 0.84, 0.83, 1.45, 0.96, 0.81, 0.79, 1.04],
}
wt = np.array(aneu_data["WT"])

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7.6), dpi=300, gridspec_kw={"height_ratios": [1.35, 1]})
x = np.arange(len(chrs))
normal_strains = ["VMA4_DEL", "VMA4_S1", "VMA6_DEL", "VMA6_S3", "vma2_DEL", "vma2_S", "vma5_DEL", "vma11_DEL", "vma11_S"]
for idx, s in enumerate(normal_strains):
    lbl = "9 euploid 1n strains (VMA2/4/6/11 & vma5_DEL)" if idx == 0 else None
    ax1.plot(x, np.array(aneu_data[s]) / wt, color="#BDBDBD", linewidth=1.1, alpha=0.75, label=lbl)

highlight = [
    ("vma5_S", "#E15759", "^", "vma5_S (Chr XIII disomy: 1.87x)"),
    ("vma22_DEL", "#4E79A7", "s", "vma22_DEL (Chr III disomy: 2.05x)"),
    ("vma22_S", "#F28E2B", "D", "vma22_S (Complex polyploid/aneuploid)"),
]
for s, col, mk, lbl in highlight:
    ax1.plot(x, np.array(aneu_data[s]) / wt, color=col, marker=mk, linewidth=2.0, markersize=6, label=lbl)

ax1.axhline(1.0, color="#333333", linestyle="--", linewidth=1)
ax1.axhline(2.0, color="#D62728", linestyle=":", linewidth=1.2, label="2.0x WT (Disomy)")
ax1.annotate("vma5_S: Chr XIII\n(1.87x WT)", xy=(12, 1.87), xytext=(12.7, 1.55),
             arrowprops=dict(arrowstyle="->", color="#E15759", lw=1.3), fontsize=9, fontweight="bold", color="#E15759")
ax1.annotate("vma22_DEL: Chr III\n(2.05x WT)", xy=(2, 2.05), xytext=(2.8, 1.82),
             arrowprops=dict(arrowstyle="->", color="#4E79A7", lw=1.3), fontsize=9, fontweight="bold", color="#4E79A7")

ax1.set_ylabel("Copy Number Ratio (Strain / WT)", fontsize=10, fontweight="bold")
ax1.set_title("Chromosome Copy Number Profiles Across All 12 V-ATPase Mutant & Suppressor Strains", fontsize=12, fontweight="bold", pad=10)
ax1.set_xticks(x)
ax1.set_xticklabels(chrs, fontsize=9.5)
ax1.set_ylim(0.6, 2.38)
ax1.grid(axis="y", linestyle="--", alpha=0.3)
ax1.legend(ncol=3, fontsize=8.3, loc="upper right", frameon=True)

backgrounds = ["vma2_S\n(V1 B)", "VMA4_S1\n(V1 E)", "vma5_S\n(V1 C)", "VMA6_S3\n(V0 d)", "vma11_S\n(V0 c')", "vma22_S\n(V0 ER asm)"]
categories = ["ROX1 LoF\nMutation", "Other Point\nMutations", "Chromosome\nAneuploidy", "Whole-Genome\nPolyploidization"]
mat = np.array([
    [2, 2, 0, 2, 0, 0],
    [0, 1, 0, 0, 2, 1],
    [0, 0, 2, 0, 0, 2],
    [0, 0, 0, 0, 0, 2],
])
cmap = ListedColormap(["#F2F2F2", "#FDBE85", "#2B8CBE"])
ax2.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=2)

cell_labels = [
    ["p.Thr313fs\n(94% VAF)", "p.His75Asn\n(100% VAF)", "—", "p.Lys52*\n(100% VAF)", "—", "—"],
    ["—", "PKH2\np.His511Asp", "—", "—", "WHI2, APL5,\nCBP1", "BUD27\np.Thr529Ile"],
    ["—", "—", "Chr XIII\nDisomy (1.87x)", "—", "—", "Chr I, III, V,\nVII, VIII, IX"],
    ["—", "—", "—", "—", "—", "2n + Complex\nAneuploidy"],
]
for i in range(len(categories)):
    for j in range(len(backgrounds)):
        txt_color = "white" if mat[i, j] == 2 else "#222222"
        weight = "bold" if mat[i, j] > 0 else "normal"
        ax2.text(j, i, cell_labels[i][j], ha="center", va="center", color=txt_color, fontsize=8.5, fontweight=weight)

ax2.set_xticks(np.arange(len(backgrounds)))
ax2.set_xticklabels(backgrounds, fontsize=9.5, fontweight="bold")
ax2.set_yticks(np.arange(len(categories)))
ax2.set_yticklabels(categories, fontsize=9, fontweight="bold")
ax2.set_title("Convergent & Divergent Evolutionary Escape Routes Across 6 V-ATPase Subunit Deletions", fontsize=11, fontweight="bold", pad=8)
ax2.set_xticks(np.arange(-0.5, len(backgrounds), 1), minor=True)
ax2.set_yticks(np.arange(-0.5, len(categories), 1), minor=True)
ax2.grid(which="minor", color="white", linestyle="-", linewidth=2)
ax2.tick_params(which="minor", bottom=False, left=False)

plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "all_vma_suppressors_summary.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ==========================================================
# 圖 2：suppressor_protein_domains.png（ROX1 與其他關鍵突變結構域圖）
# ==========================================================
fig2 = plt.figure(figsize=(12, 8.2), dpi=300)
gs = fig2.add_gridspec(2, 1, height_ratios=[1.15, 1.35], hspace=0.42)

ax1 = fig2.add_subplot(gs[0])
ax1.set_xlim(-15, 395)
ax1.set_ylim(-1.1, 2.35)
ax1.axis("off")
ax1.set_title("A. Convergent Loss-of-Function Mutations in ROX1 (YPR065W, 368 aa) Across 3/6 VMA Suppressors",
              fontsize=12, fontweight="bold", loc="left", pad=6, color="#1F4E78")

bar_y, bar_h = 0.25, 0.42
ax1.add_patch(patches.Rectangle((0, bar_y), 368, bar_h, facecolor="#E5E8E8", edgecolor="#566573", linewidth=1.3))
ax1.add_patch(patches.Rectangle((9, bar_y), 76, bar_h, facecolor="#2E86C1", edgecolor="#1B4F72", linewidth=1.2))
ax1.text(47, bar_y + bar_h/2, "HMG-Box\n(aa 9–85)", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
ax1.add_patch(patches.Rectangle((120, bar_y), 140, bar_h, facecolor="#AEB6BF", edgecolor="#566573", linewidth=1.0, alpha=0.65))
ax1.text(190, bar_y + bar_h/2, "Q/P-Rich Linker Region", ha="center", va="center", color="#2C3E50", fontsize=8.5, fontweight="bold")
ax1.add_patch(patches.Rectangle((300, bar_y), 68, bar_h, facecolor="#16A085", edgecolor="#0E6251", linewidth=1.2))
ax1.text(334, bar_y + bar_h/2, "Repression\n(300–368)", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")

for pos in [1, 50, 100, 150, 200, 250, 300, 368]:
    ax1.plot([pos, pos], [bar_y - 0.08, bar_y], color="#566573", lw=1)
    ax1.text(pos, bar_y - 0.14, f"{pos}", ha="center", va="top", fontsize=8, color="#566573")
ax1.text(184, -0.35, "Amino Acid Position (N-terminus → C-terminus)", ha="center", va="top", fontsize=8.5, color="#566573")

ax1.text(0, -0.82,
         "• HMG-Box (aa 9–85): Binds & bends YYYATTGTT hypoxic operator DNA   |   "
         "• C-terminal Domain (aa 300–368): Recruits Tup1–Ssn6 co-repressor complex",
         fontsize=8.5, color="#2C3E50", bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9F9", edgecolor="#D5D8DC"))

ax1.annotate("VMA6_S3: p.Lys52* (100% VAF)\nPremature stop in HMG-box\n(Truncates >85% of protein)",
             xy=(52, bar_y + bar_h), xytext=(12, 1.48),
             ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#C0392B",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#FDEDEC", edgecolor="#C0392B", lw=1.2),
             arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.5))

ax1.annotate("VMA4_S1: p.His75Asn (100% VAF)\nMissense in HMG-box DNA-binding helix\n(Disrupts DNA affinity)",
             xy=(75, bar_y + bar_h), xytext=(175, 1.48),
             ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#D35400",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF5E7", edgecolor="#D35400", lw=1.2),
             arrowprops=dict(arrowstyle="->", color="#D35400", lw=1.5))

ax1.annotate("vma2_S: p.Thr313fs (94.2% VAF)\nFrameshift in C-terminal domain\n(Abolishes Tup1–Ssn6 recruitment)",
             xy=(313, bar_y + bar_h), xytext=(328, 1.48),
             ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#8E44AD",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#F5EEF8", edgecolor="#8E44AD", lw=1.2),
             arrowprops=dict(arrowstyle="->", color="#8E44AD", lw=1.5))

ax2 = fig2.add_subplot(gs[1])
ax2.set_xlim(-0.22, 1.38)
ax2.set_ylim(-0.6, 4.7)
ax2.axis("off")
ax2.set_title("B. Key Coding Variants in Co-Occurring & Alternative Suppressor Lines (Normalized Protein Length)",
              fontsize=12, fontweight="bold", loc="left", pad=6, color="#1F4E78")

proteins = [
    {"y": 3.7, "strain": "VMA4_S1", "gene": "PKH2 (1,081 aa)", "desc": "Sphingolipid-regulated kinase",
     "domains": [(0.165, 0.427, "#5D6D7E", "Kinase Domain (178–461)")],
     "mut_x": 511/1081, "mut_lbl": "p.His511Asp (100% VAF) — Regulatory linker", "col": "#D35400"},
    {"y": 2.7, "strain": "vma11_S", "gene": "WHI2 (486 aa)", "desc": "General stress / TORC1 inhibitor",
     "domains": [(0.05, 0.55, "#2E86C1", "Psr1/Psr2-Binding & Stress Domain")],
     "mut_x": 76/486, "mut_lbl": "p.Leu76fs (77.1% VAF) — Early truncation (84% lost)", "col": "#C0392B"},
    {"y": 1.7, "strain": "vma11_S", "gene": "APL5 (932 aa)", "desc": "AP-3 complex δ subunit (Golgi→Vacuole)",
     "domains": [(0.02, 0.64, "#16A085", "Adaptin Trunk (1–600)"), (0.76, 0.98, "#48C9B0", "Ear Domain")],
     "mut_x": 229/932, "mut_lbl": "p.Asn229fs (56.1% VAF) — Truncates trunk & ear", "col": "#C0392B"},
    {"y": 0.7, "strain": "vma11_S", "gene": "CBP1 (654 aa)", "desc": "Mitochondrial COB mRNA stability",
     "domains": [(0.22, 0.85, "#8E44AD", "PPR RNA-Binding Repeats")],
     "mut_x": 199/654, "mut_lbl": "p.Asp199Tyr (78.7% VAF) — N-terminal PPR boundary", "col": "#2980B9"},
    {"y": -0.3, "strain": "vma22_S", "gene": "BUD27 (796 aa)", "desc": "Prefoldin-like Pol I/II/III chaperone",
     "domains": [(0.55, 0.85, "#D4AC0D", "RPB5-Interacting Region")],
     "mut_x": 529/796, "mut_lbl": "p.Thr529Ile (54.4% VAF, 1/2 copies in 2n)", "col": "#2980B9"}
]

bh = 0.34
for p in proteins:
    y = p["y"]
    ax2.text(-0.02, y + bh/2, f"[{p['strain']}] {p['gene']}\n{p['desc']}",
             ha="right", va="center", fontsize=8.5, fontweight="bold", color="#1C2833")
    ax2.add_patch(patches.Rectangle((0, y), 1.0, bh, facecolor="#EAEDED", edgecolor="#7F8C8D", lw=1.1))
    for ds, de, dcol, dname in p["domains"]:
        ax2.add_patch(patches.Rectangle((ds, y), de - ds, bh, facecolor=dcol, edgecolor="none", alpha=0.88))
        ax2.text((ds + de)/2, y + bh/2, dname, ha="center", va="center", color="white", fontsize=7.8, fontweight="bold")
    mx = p["mut_x"]
    ax2.plot([mx, mx], [y, y + bh + 0.16], color=p["col"], lw=1.8)
    ax2.scatter([mx], [y + bh + 0.16], color=p["col"], s=36, zorder=5)
    ax2.text(mx + 0.015, y + bh + 0.15, p["mut_lbl"], ha="left", va="center", fontsize=8.2, fontweight="bold", color=p["col"])

fig2.savefig(os.path.join(OUT_DIR, "suppressor_protein_domains.png"), dpi=300, bbox_inches="tight")
plt.close(fig2)
print("成功產出兩張 300 DPI 圖檔至 Windows github_upload/figures 資料夾！")
