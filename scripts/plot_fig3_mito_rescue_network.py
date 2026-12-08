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

fig = plt.figure(figsize=(17.6, 9.0), dpi=300, facecolor="white")
gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.40)

ax1 = fig.add_subplot(gs[0], facecolor="white")
ax1.set_xlim(0, 100)
ax1.set_ylim(0, 100)
ax1.axis("off")
ax1.set_title("A. V-ATPase Suppressor Gene–Gene Interaction Network (BioGRID / STRING Topology)",
              fontsize=11.5, fontweight="bold", loc="left", pad=12, color="#1F4E78")

ax1.add_patch(patches.FancyBboxPatch((18.0, 90.8), 64.0, 6.0, boxstyle="round,pad=0.22",
                                     facecolor="#EBF5FB", edgecolor="#1F4E78", lw=1.5, zorder=1))
ax1.text(50.0, 93.8, "Restored Iron/Heme Homeostasis & OXPHOS  ->  YPGly+ Growth (13/13 Suppressors)",
         ha="center", va="center", fontsize=8.3, fontweight="bold", color="#1F4E78", zorder=2)

zones = [
    (1.5,  50.5, 38.0, 36.2, "#F8FAFC", "#CBD5E1", "1. Hypoxic & Iron Module"),
    (60.5, 50.5, 38.0, 36.2, "#F8FAFC", "#CBD5E1", "2. Rho1 Polarity & Paralog Module"),
    (10.0, 8.8,  80.0, 27.0, "#F8FAFC", "#CBD5E1", "3. TORC1 Stress, AP-3 Trafficking & mtDNA COB Module"),
]
for zx, zy, zw, zh, zbg, zec, zlbl in zones:
    ax1.add_patch(patches.FancyBboxPatch((zx, zy), zw, zh, boxstyle="round,pad=0.25",
                                         facecolor=zbg, edgecolor=zec, lw=1.1, zorder=0))
    ax1.text(zx + 1.5, zy + zh - 1.2, zlbl, ha="left", va="top", fontsize=7.6, fontweight="bold", color="#1F4E78", zorder=1)

nodes = {
    "VMA_KO": (49.8, 56.2, 5.1, "VMA/VPH2\nKO (_DEL)", "#C0392B", "#78281F", "white"),
    "ROX1":   (11.5, 74.8, 4.1, "ROX1\n(5/13 LoF)", "#2E86C1", "#1B4F72", "white"),
    "TUP1":   (11.5, 56.8, 3.6, "TUP1-\nSSN6", "#D6EAF8", "#2E86C1", "#1B4F72"),
    "FET4":   (30.2, 78.0, 4.0, "FET4\n(Chr XIII)", "#C0392B", "#78281F", "white"),
    "YAP1":   (30.2, 57.8, 3.8, "YAP1\n(Chr XIII)", "#C0392B", "#78281F", "white"),
    "BEM2":   (70.5, 77.5, 4.1, "BEM2\n(Y2048C)", "#D35400", "#873600", "white"),
    "RHO1":   (90.5, 77.5, 3.7, "RHO1\n(CWI)", "#FEF5E7", "#D35400", "#873600"),
    "STV1":   (70.5, 57.8, 4.0, "STV1\n(Chr XIII)", "#C0392B", "#78281F", "white"),
    "RAV1":   (90.5, 57.8, 3.7, "RAV1\n(RAVE)", "#16A085", "#0E6251", "white"),
    "WHI2":   (18.5, 22.5, 3.9, "WHI2\n(LoF)", "#7D3C98", "#4A235A", "white"),
    "TORC1":  (38.0, 15.2, 3.6, "TORC1\n(Hub)", "#F5EEF8", "#7D3C98", "#4A235A"),
    "APL5":   (56.5, 24.2, 3.9, "APL5\n(AP-3)", "#7D3C98", "#4A235A", "white"),
    "CBP1":   (74.5, 24.8, 3.9, "CBP1\n(D199Y)", "#7D3C98", "#4A235A", "white"),
    "COB":    (84.5, 14.0, 3.5, "COB\nmRNA", "#E8F8F5", "#16A085", "#0E6251"),
}

edges = [
    ("VMA_KO", "FET4",   "genetic",    "Dosage"),
    ("VMA_KO", "YAP1",   "genetic",    "Dosage"),
    ("VMA_KO", "BEM2",   "genetic",    "Rescue"),
    ("VMA_KO", "STV1",   "genetic",    "Paralog"),
    ("VMA_KO", "WHI2",   "genetic",    "Rescue"),
    ("VMA_KO", "APL5",   "genetic",    "AP-3"),
    ("ROX1",   "TUP1",   "physical",   "Complex"),
    ("ROX1",   "FET4",   "regulatory", "Repress"),
    ("YAP1",   "FET4",   "regulatory", "Activate"),
    ("BEM2",   "RHO1",   "physical",   "GAP"),
    ("STV1",   "RAV1",   "physical",   "RAVE"),
    ("WHI2",   "TORC1",  "physical",   "Inhibit"),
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
    sx, sy = x1 + ux * (r1 + 0.3), y1 + uy * (r1 + 0.3)
    ex, ey = x2 - ux * (r2 + 0.3), y2 - uy * (r2 + 0.3)
    ecol, els, elw = edge_styles[etype]
    ax1.annotate("", xy=(ex, ey), xytext=(sx, sy),
                 arrowprops=dict(arrowstyle="-|>" if etype == "regulatory" else "-",
                                 color=ecol, ls=els, lw=elw, shrinkA=0, shrinkB=0), zorder=2)
    if elbl:
        mx, my = (sx + ex) / 2.0, (sy + ey) / 2.0
        ax1.text(mx, my, elbl, ha="center", va="center", fontsize=6.4, fontweight="bold", color=ecol,
                 bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.92), zorder=3)

for mx_up in [20.0, 50.0, 80.0]:
    ax1.annotate("", xy=(mx_up, 90.5), xytext=(mx_up, 87.0),
                 arrowprops=dict(arrowstyle="-|>", color="#1F4E78", lw=1.5), zorder=3)

for key, (nx, ny, nr, lbl, bg, ec, tc) in nodes.items():
    circ = patches.Circle((nx, ny), radius=nr, facecolor=bg, edgecolor=ec, lw=1.7, zorder=4)
    ax1.add_patch(circ)
    ax1.text(nx, ny, lbl, ha="center", va="center",
             fontsize=6.9 if nr < 4.5 else 7.6, fontweight="bold", color=tc, zorder=5)

leg_y = 3.2
ax1.plot([4, 9],   [leg_y, leg_y], color="#1F4E78", ls="-",  lw=1.8)
ax1.text(10, leg_y, "Genetic / Dosage", va="center", fontsize=7.6, fontweight="bold", color="#1F4E78")
ax1.plot([34, 39], [leg_y, leg_y], color="#D35400", ls="-",  lw=1.8)
ax1.text(40, leg_y, "Physical Complex", va="center", fontsize=7.6, fontweight="bold", color="#D35400")
ax1.plot([66, 71], [leg_y, leg_y], color="#16A085", ls="--", lw=1.6)
ax1.text(72, leg_y, "Regulatory Action", va="center", fontsize=7.6, fontweight="bold", color="#16A085")

ax2 = fig.add_subplot(gs[1], facecolor="white")
N, n = 6604, 8
enrich_items = [
    ("Hypoxic & Iron Homeostasis\n(ROX1, FET4, YAP1)", 3, 48, "#2E86C1"),
    ("Vacuolar Acidification & Polarity\n(STV1, APL5, BEM2)", 3, 62, "#D35400"),
    ("Mitochondrial mRNA & Respiration\n(CBP1, ROX1, WHI2)", 3, 85, "#7D3C98"),
    ("TORC1 / Rho1 Stress Signaling\n(WHI2, BEM2, YAP1)", 3, 96, "#16A085"),
]
labels_b = [x[0] for x in enrich_items][::-1]
cols_b = [x[3] for x in enrich_items][::-1]
scores_b, pvals_b = [], []
for _, k, K, _ in enrich_items[::-1]:
    p = sum((math.comb(K, i) * math.comb(N - K, n - i)) / math.comb(N, n) for i in range(k, min(K, n) + 1))
    scores_b.append(-math.log10(p))
    pvals_b.append(p)

y_pos = np.arange(len(labels_b))
bars = ax2.barh(y_pos, scores_b, height=0.48, color=cols_b, edgecolor="#1C2833", linewidth=1.0, alpha=0.92)
ax2.axvline(-math.log10(0.05), color="#C0392B", linestyle="--", linewidth=1.3, label="Nominal p = 0.05 threshold")

for bar, sc, pv in zip(bars, scores_b, pvals_b):
    ax2.text(sc + 0.14, bar.get_y() + bar.get_height()/2,
             f"p = {pv:.2e}\n(-log10 p = {sc:.2f})",
             va="center", ha="left", fontsize=8.1, fontweight="bold", color="#1C2833")

ax2.set_yticks(y_pos)
ax2.set_yticklabels(labels_b, fontsize=8.5, fontweight="bold", color="#1C2833")
ax2.set_xlim(0, 6.7)
ax2.set_xlabel("-log10(Hypergeometric P-value)  [N = 6,604 Yeast ORFs]", fontsize=9.2, fontweight="bold", color="#1F4E78")
ax2.set_title("B. Functional Module Enrichment\n(Hypergeometric Over-Representation Test)",
              fontsize=11.5, fontweight="bold", loc="left", pad=12, color="#1F4E78")
ax2.grid(axis="x", linestyle="--", alpha=0.35)
ax2.legend(loc="lower right", fontsize=8.2, frameon=True)

fig.subplots_adjust(left=0.015, right=0.985, top=0.90, bottom=0.08, wspace=0.40)
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Fig 3 updated with consistent cool-blue/teal/crimson/purple palette!")
