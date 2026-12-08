import math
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
OUT_PNG = os.path.join(FIG_DIR, "fig3_mito_rescue_network_enrichment.png")

fig = plt.figure(figsize=(18.2, 9.5), dpi=300, facecolor="white")
gs = fig.add_gridspec(1, 2, width_ratios=[1.48, 1.0], wspace=0.38)

# =========================================================================
# PANEL A: Interaction Network + Tiered Validation Strategy
# =========================================================================
ax1 = fig.add_subplot(gs[0], facecolor="white")
ax1.set_xlim(0, 100)
ax1.set_ylim(0, 102)
ax1.axis("off")
ax1.set_title(
    "A. V-ATPase Suppressor Network & Tiered Validation Strategy (BioGRID / STRING Topology)",
    fontsize=11.3, fontweight="bold", loc="left", pad=12, color="#1F4E78"
)

# Top Outcome Banner
ax1.add_patch(patches.FancyBboxPatch(
    (16.0, 93.4), 68.0, 5.6, boxstyle="round,pad=0.22",
    facecolor="#EBF5FB", edgecolor="#1F4E78", lw=1.5, zorder=1
))
ax1.text(
    50.0, 96.2,
    "Restored Iron/Heme Homeostasis & OXPHOS  →  YPGly+ Growth (13/13 Suppressors)",
    ha="center", va="center", fontsize=8.4, fontweight="bold", color="#1F4E78", zorder=2
)

# Validation modality palette
QPCR_BG, QPCR_EC, QPCR_TX = "#E8F6F3", "#117A65", "#0E6251"   # Teal: RT-qPCR
PROT_BG, PROT_EC, PROT_TX = "#FEF5E7", "#BA4A00", "#873600"   # Amber: WB / Proteomics

# Zone 1 & Zone 2 (validation strip at top to avoid diagonal edge crossing)
top_zones = [
    (1.2, 51.5, 38.6, 37.5, "#F7FBFD", "#2E86C1", "-",
     "1. Hypoxic & Iron Module",
     "RT-qPCR (vma2/4/5/6): FET4, HEM13",
     QPCR_BG, QPCR_EC, QPCR_TX),

    (60.2, 51.5, 38.6, 37.5, "#FFFBF5", "#D35400", "--",
     "2. Rho1 Polarity & Paralog Module",
     "WB / Proteomics: Kinase (BEM2) & RAVE (RAV1)",
     PROT_BG, PROT_EC, PROT_TX),
]

for zx, zy, zw, zh, zbg, zec, zls, zlbl, btxt, bbg, bec, btx in top_zones:
    ax1.add_patch(patches.FancyBboxPatch(
        (zx, zy), zw, zh, boxstyle="round,pad=0.25",
        facecolor=zbg, edgecolor=zec, lw=1.35, linestyle=zls, zorder=0
    ))
    ax1.text(
        zx + 1.4, zy + zh - 1.1, zlbl,
        ha="left", va="top", fontsize=7.9, fontweight="bold", color="#1F4E78", zorder=1
    )
    bh = 3.5
    by = zy + zh - 7.3
    ax1.add_patch(patches.FancyBboxPatch(
        (zx + 1.1, by), zw - 2.2, bh, boxstyle="round,pad=0.12,rounding_size=0.55",
        facecolor=bbg, edgecolor=bec, lw=1.1, zorder=1
    ))
    ax1.text(
        zx + zw / 2.0, by + bh / 2.0, btxt,
        ha="center", va="center", fontsize=7.0, fontweight="bold", color=btx, zorder=2
    )

# Zone 3 (Bottom module hosting WHI2, TORC1, ATG8, APL5, CBP1, COB)
z3x, z3y, z3w, z3h = 5.5, 8.8, 89.0, 31.2
ax1.add_patch(patches.FancyBboxPatch(
    (z3x, z3y), z3w, z3h, boxstyle="round,pad=0.25",
    facecolor="#FAF7FC", edgecolor="#7D3C98", lw=1.35, linestyle="-", zorder=0
))
ax1.text(
    z3x + 1.5, z3y + z3h - 1.0,
    "3. TORC1 Stress, AP-3 Trafficking\n    & mtDNA COB Module",
    ha="left", va="top", fontsize=7.7, fontweight="bold", color="#1F4E78",
    linespacing=1.22, zorder=1
)
bh3 = 3.5
ax1.add_patch(patches.FancyBboxPatch(
    (z3x + 1.2, z3y + 0.9), z3w - 2.4, bh3, boxstyle="round,pad=0.12,rounding_size=0.55",
    facecolor=QPCR_BG, edgecolor=QPCR_EC, lw=1.1, zorder=1
))
ax1.text(
    z3x + z3w / 2.0, z3y + 0.9 + bh3 / 2.0,
    "RT-qPCR (vma11): ATG8 (TORC1 / Autophagy) & COB (mtDNA; +DNase / -RT)",
    ha="center", va="center", fontsize=7.1, fontweight="bold", color=QPCR_TX, zorder=2
)

# Nodes (including HEM13 and ATG8 mRNA readout nodes)
nodes = {
    "VMA_KO": (50.0, 56.5, 4.9, "VMA/VPH2\nKO (_DEL)", "#C0392B", "#78281F", "white"),
    # Zone 1
    "ROX1":   (9.2,  75.2, 3.8, "ROX1\n(5/13 LoF)", "#2E86C1", "#1B4F72", "white"),
    "TUP1":   (9.2,  57.5, 3.4, "TUP1-\nSSN6", "#D6EAF8", "#2E86C1", "#1B4F72"),
    "HEM13":  (20.4, 62.6, 3.4, "HEM13\nmRNA", "#E8F8F5", "#16A085", "#0E6251"),
    "FET4":   (31.4, 75.5, 3.8, "FET4\n(Chr XIII)", "#C0392B", "#78281F", "white"),
    "YAP1":   (31.4, 57.5, 3.6, "YAP1\n(Chr XIII)", "#C0392B", "#78281F", "white"),
    # Zone 2
    "BEM2":   (70.2, 75.0, 3.8, "BEM2\n(Y2048C)", "#D35400", "#873600", "white"),
    "RHO1":   (90.2, 75.0, 3.6, "RHO1\n(CWI)", "#FEF5E7", "#D35400", "#873600"),
    "STV1":   (70.2, 57.5, 3.8, "STV1\n(Chr XIII)", "#C0392B", "#78281F", "white"),
    "RAV1":   (90.2, 57.5, 3.6, "RAV1\n(RAVE)", "#16A085", "#0E6251", "white"),
    # Zone 3
    "WHI2":   (15.0, 29.8, 3.7, "WHI2\n(LoF)", "#7D3C98", "#4A235A", "white"),
    "ATG8":   (15.0, 18.4, 3.4, "ATG8\nmRNA", "#E8F8F5", "#16A085", "#0E6251"),
    "TORC1":  (37.2, 22.8, 3.5, "TORC1\n(Hub)", "#F5EEF8", "#7D3C98", "#4A235A"),
    "APL5":   (56.8, 30.8, 3.7, "APL5\n(AP-3)", "#7D3C98", "#4A235A", "white"),
    "CBP1":   (75.5, 30.8, 3.7, "CBP1\n(D199Y)", "#7D3C98", "#4A235A", "white"),
    "COB":    (86.2, 19.2, 3.4, "COB\nmRNA", "#E8F8F5", "#16A085", "#0E6251"),
}

qpcr_targets = {"FET4", "HEM13", "ATG8", "COB"}

edges = [
    ("VMA_KO", "FET4",   "genetic",    "Dosage"),
    ("VMA_KO", "YAP1",   "genetic",    "Dosage"),
    ("VMA_KO", "BEM2",   "genetic",    "Rescue"),
    ("VMA_KO", "STV1",   "genetic",    "Paralog"),
    ("VMA_KO", "WHI2",   "genetic",    "Rescue"),
    ("VMA_KO", "APL5",   "genetic",    "AP-3"),
    ("ROX1",   "TUP1",   "physical",   "Complex"),
    ("ROX1",   "FET4",   "regulatory", "Repress"),
    ("ROX1",   "HEM13",  "regulatory", "Repress"),
    ("YAP1",   "FET4",   "regulatory", "Activate"),
    ("BEM2",   "RHO1",   "physical",   "GAP"),
    ("STV1",   "RAV1",   "physical",   "RAVE"),
    ("WHI2",   "TORC1",  "physical",   "Inhibit"),
    ("TORC1",  "ATG8",   "regulatory", "Repress"),
    ("TORC1",  "COB",    "regulatory", "Biogenesis"),
    ("CBP1",   "COB",    "physical",   "5'-UTR"),
    ("APL5",   "STV1",   "regulatory", "Sorting"),
]

edge_styles = {
    "genetic":    ("#1F4E78", "-",  1.5),
    "physical":   ("#D35400", "-",  1.6),
    "regulatory": ("#16A085", "--", 1.4),
}

for u, v, etype, elbl in edges:
    x1, y1, r1 = nodes[u][:3]
    x2, y2, r2 = nodes[v][:3]
    dx, dy = x2 - x1, y2 - y1
    dist = math.hypot(dx, dy)
    ux, uy = dx / dist, dy / dist
    pad1 = 0.75 if u in qpcr_targets else 0.35
    pad2 = 0.75 if v in qpcr_targets else 0.35
    sx, sy = x1 + ux * (r1 + pad1), y1 + uy * (r1 + pad1)
    ex, ey = x2 - ux * (r2 + pad2), y2 - uy * (r2 + pad2)
    ecol, els, elw = edge_styles[etype]
    ax1.annotate(
        "", xy=(ex, ey), xytext=(sx, sy),
        arrowprops=dict(
            arrowstyle="-|>" if etype == "regulatory" else "-",
            color=ecol, ls=els, lw=elw, shrinkA=0, shrinkB=0
        ),
        zorder=2
    )
    if elbl:
        t = 0.50
        if (u, v) == ("VMA_KO", "WHI2"):
            t = 0.36
        elif (u, v) == ("VMA_KO", "APL5"):
            t = 0.44
        elif (u, v) == ("APL5", "STV1"):
            t = 0.45
        elif (u, v) in (("ROX1", "HEM13"), ("TORC1", "ATG8")):
            t = 0.52
        elif (u, v) == ("TORC1", "COB"):
            t = 0.55
        mx = sx + (ex - sx) * t
        my = sy + (ey - sy) * t
        ax1.text(
            mx, my, elbl, ha="center", va="center", fontsize=6.3, fontweight="bold", color=ecol,
            bbox=dict(boxstyle="round,pad=0.09", facecolor="white", edgecolor="none", alpha=0.92),
            zorder=3
        )

for mx_up in [20.5, 50.0, 79.5]:
    ax1.annotate(
        "", xy=(mx_up, 93.0), xytext=(mx_up, 89.4),
        arrowprops=dict(arrowstyle="-|>", color="#1F4E78", lw=1.5), zorder=3
    )

for key, (nx, ny, nr, lbl, bg, ec, tc) in nodes.items():
    if key in qpcr_targets:
        halo = patches.Circle(
            (nx, ny), radius=nr + 0.62, facecolor="none",
            edgecolor=QPCR_EC, lw=1.5, linestyle="--", zorder=3.5
        )
        ax1.add_patch(halo)
    circ = patches.Circle((nx, ny), radius=nr, facecolor=bg, edgecolor=ec, lw=1.65, zorder=4)
    ax1.add_patch(circ)
    ax1.text(
        nx, ny, lbl, ha="center", va="center",
        fontsize=6.75 if nr < 4.5 else 7.3, fontweight="bold", color=tc, zorder=5
    )

# Two-Row Legend at Bottom of Panel A
leg1_y = 5.1
ax1.plot([3, 8],   [leg1_y, leg1_y], color="#1F4E78", ls="-",  lw=1.8)
ax1.text(9, leg1_y, "Genetic / Dosage", va="center", fontsize=7.4, fontweight="bold", color="#1F4E78")
ax1.plot([29, 34], [leg1_y, leg1_y], color="#D35400", ls="-",  lw=1.8)
ax1.text(35, leg1_y, "Physical Complex", va="center", fontsize=7.4, fontweight="bold", color="#D35400")
ax1.plot([56, 61], [leg1_y, leg1_y], color="#16A085", ls="--", lw=1.6)
ax1.text(62, leg1_y, "Regulatory Action", va="center", fontsize=7.4, fontweight="bold", color="#16A085")
ax1.add_patch(patches.Circle((83.2, leg1_y), radius=1.25, facecolor="#E8F8F5", edgecolor="#16A085", lw=1.2))
ax1.add_patch(patches.Circle((83.2, leg1_y), radius=1.70, facecolor="none", edgecolor=QPCR_EC, lw=1.2, ls="--"))
ax1.text(85.8, leg1_y, "RT-qPCR Target", va="center", fontsize=7.4, fontweight="bold", color=QPCR_TX)

leg2_y = 1.6
ax1.add_patch(patches.FancyBboxPatch(
    (3.0, leg2_y - 1.05), 4.8, 2.1, boxstyle="round,pad=0.05,rounding_size=0.4",
    facecolor=QPCR_BG, edgecolor=QPCR_EC, lw=1.1
))
ax1.text(
    9.0, leg2_y,
    "Transcriptional Assay: RT-qPCR (YPD vs. YPGly 6 h; WT hoΔ & ACT1 norm.)",
    va="center", fontsize=7.25, fontweight="bold", color=QPCR_TX
)
ax1.add_patch(patches.FancyBboxPatch(
    (61.5, leg2_y - 1.05), 4.8, 2.1, boxstyle="round,pad=0.05,rounding_size=0.4",
    facecolor=PROT_BG, edgecolor=PROT_EC, lw=1.1, linestyle="--"
))
ax1.text(
    67.5, leg2_y,
    "Protein / Complex Assay: WB / Proteomics",
    va="center", fontsize=7.25, fontweight="bold", color=PROT_TX
)

# =========================================================================
# PANEL B: Functional Module Enrichment + Validation Modality
# =========================================================================
ax2 = fig.add_subplot(gs[1], facecolor="white")
N, n = 6604, 8
enrich_items = [
    ("Hypoxic & Iron Homeostasis\n(ROX1, FET4, YAP1)", 3, 48, "#2E86C1",
     "RT-qPCR: FET4, HEM13", QPCR_BG, QPCR_EC, QPCR_TX),
    ("Vacuolar Acidification & Polarity\n(STV1, APL5, BEM2)", 3, 62, "#D35400",
     "WB / Proteomics: BEM2, RAV1", PROT_BG, PROT_EC, PROT_TX),
    ("Mitochondrial mRNA & Respiration\n(CBP1, ROX1, WHI2)", 3, 85, "#7D3C98",
     "RT-qPCR: COB, HEM13", QPCR_BG, QPCR_EC, QPCR_TX),
    ("TORC1 / Rho1 Stress Signaling\n(WHI2, BEM2, YAP1)", 3, 96, "#16A085",
     "RT-qPCR: ATG8  |  WB: BEM2", "#F4F6F7", "#5D6D7E", "#2C3E50"),
]

items_rev = enrich_items[::-1]
labels_b = [x[0] for x in items_rev]
cols_b = [x[3] for x in items_rev]
scores_b, pvals_b = [], []
for _, k, K, _, _, _, _, _ in items_rev:
    p = sum((math.comb(K, i) * math.comb(N - K, n - i)) / math.comb(N, n) for i in range(k, min(K, n) + 1))
    scores_b.append(-math.log10(p))
    pvals_b.append(p)

y_pos = np.arange(len(labels_b))
bars = ax2.barh(y_pos, scores_b, height=0.46, color=cols_b, edgecolor="#1C2833", linewidth=1.0, alpha=0.92)
ax2.axvline(-math.log10(0.05), color="#C0392B", linestyle="--", linewidth=1.3, label="Nominal p = 0.05 threshold")

for bar, sc, pv, item in zip(bars, scores_b, pvals_b, items_rev):
    _, _, _, _, tag_txt, tag_bg, tag_ec, tag_tx = item
    cy = bar.get_y() + bar.get_height() / 2.0
    ax2.text(
        sc + 0.14, cy + 0.12,
        f"p = {pv:.2e}  (-log10 p = {sc:.2f})",
        va="center", ha="left", fontsize=7.9, fontweight="bold", color="#1C2833"
    )
    ax2.text(
        sc + 0.16, cy - 0.14,
        tag_txt,
        va="center", ha="left", fontsize=7.2, fontweight="bold", color=tag_tx,
        bbox=dict(boxstyle="round,pad=0.22", facecolor=tag_bg, edgecolor=tag_ec, lw=0.9)
    )

ax2.set_yticks(y_pos)
ax2.set_yticklabels(labels_b, fontsize=8.4, fontweight="bold", color="#1C2833")
ax2.set_xlim(0, 7.6)
ax2.set_ylim(-0.55, 3.55)
ax2.set_xlabel("-log10(Hypergeometric P-value)  [N = 6,604 Yeast ORFs]", fontsize=9.1, fontweight="bold", color="#1F4E78")
ax2.set_title(
    "B. Functional Module Enrichment\n(Hypergeometric Test & Validation Modality)",
    fontsize=11.3, fontweight="bold", loc="left", pad=12, color="#1F4E78"
)
ax2.grid(axis="x", linestyle="--", alpha=0.35)
ax2.legend(loc="lower right", fontsize=8.1, frameon=True)

fig.subplots_adjust(left=0.015, right=0.985, top=0.90, bottom=0.07, wspace=0.38)
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved updated Fig 3:", OUT_PNG)
