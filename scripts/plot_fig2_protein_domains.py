import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
OUT_PNG = os.path.join(FIG_DIR, "fig2_suppressor_protein_domains.png")

fig = plt.figure(figsize=(13.5, 9.2), dpi=300)
gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.55], hspace=0.38)

ax1 = fig.add_subplot(gs[0])
ax1.set_xlim(-15, 405)
ax1.set_ylim(-1.05, 2.55)
ax1.axis("off")
ax1.set_title("A. Convergent Loss-of-Function Mutations in ROX1 (YPR065W, 368 aa) Across 5/13 YPGly-Rescuing Suppressors",
              fontsize=11.5, fontweight="bold", loc="left", pad=6, color="#1F4E78")

bar_y, bar_h = 0.20, 0.42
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
         "• HMG-Box (aa 9–85): Binds hypoxic operator DNA   |   "
         "• C-terminal Domain (aa 300–368): Recruits Tup1–Ssn6 co-repressor (derepresses Fe/respiratory genes)",
         fontsize=8.3, color="#2C3E50", bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8F9F9", edgecolor="#D5D8DC"))

ax1.annotate("VMA6_S3: p.Lys52* (100%)\nPremature stop in HMG-box\n(Truncates >85% of protein)",
             xy=(52, bar_y + bar_h), xytext=(15, 1.55),
             ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#C0392B",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDEDEC", edgecolor="#C0392B", lw=1.1),
             arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.4))

ax1.annotate("VMA4_S1: p.His75Asn (100%)\nHMG-box DNA-binding core\n(pLDDT = 98.3; disrupts DNA affinity)",
             xy=(75, bar_y + bar_h), xytext=(132, 1.55),
             ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#D35400",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF5E7", edgecolor="#D35400", lw=1.1),
             arrowprops=dict(arrowstyle="->", color="#D35400", lw=1.4))

ax1.annotate("VMA6_S1 (98%) & S2 (89%)\np.Leu293fs (c.876_877delAT)\nDeletes entire C-terminal domain",
             xy=(293, bar_y + bar_h), xytext=(248, 1.55),
             ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#117864",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#E8F8F5", edgecolor="#117864", lw=1.1),
             arrowprops=dict(arrowstyle="->", color="#117864", lw=1.4))

ax1.annotate("VMA2_S: p.Thr313fs (94%)\nFrameshift in C-terminal domain\n(Abolishes Tup1–Ssn6 binding)",
             xy=(313, bar_y + bar_h), xytext=(358, 1.55),
             ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#8E44AD",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#F5EEF8", edgecolor="#8E44AD", lw=1.1),
             arrowprops=dict(arrowstyle="->", color="#8E44AD", lw=1.4))

ax2 = fig.add_subplot(gs[1])
ax2.set_xlim(-0.30, 1.48)
ax2.set_ylim(-0.5, 5.7)
ax2.axis("off")
ax2.set_title("B. Key Coding Variants in Non-ROX1 & Co-Occurring YPGly-Rescuing Suppressors (Normalized Protein Length)",
              fontsize=11.5, fontweight="bold", loc="left", pad=6, color="#1F4E78")

proteins = [
    {"y": 4.7, "strain": "VPH2_S1 & S2", "gene": "BEM2 (2,167 aa)", "desc": "Rho1 GTPase-activating protein",
     "domains": [(0.89, 0.99, "#C0392B", "Rho-GAP (1950–2150)")],
     "mut_x": 2048/2167, "mut_lbl": "p.Tyr2048Cys (100% VAF in S1 & S2) — Rho-GAP active core", "col": "#C0392B"},
    {"y": 3.7, "strain": "VMA11_S", "gene": "CBP1 (654 aa)", "desc": "Mitochondrial COB mRNA stability",
     "domains": [(0.22, 0.85, "#8E44AD", "PPR RNA-Binding Repeats")],
     "mut_x": 199/654, "mut_lbl": "p.Asp199Tyr (78.7% VAF) — Structured PPR core (pLDDT = 89.9)", "col": "#8E44AD"},
    {"y": 2.7, "strain": "VMA11_S", "gene": "WHI2 (486 aa)", "desc": "General stress / TORC1 inhibitor",
     "domains": [(0.05, 0.55, "#2E86C1", "Psr1/Psr2-Binding & Stress Domain")],
     "mut_x": 76/486, "mut_lbl": "p.Leu76fs (77.1% VAF) — Early truncation (relieves mito repression)", "col": "#2E86C1"},
    {"y": 1.7, "strain": "VMA11_S", "gene": "APL5 (932 aa)", "desc": "AP-3 complex δ subunit (Golgi→Vacuole)",
     "domains": [(0.02, 0.64, "#16A085", "Adaptin Trunk (1–600)"), (0.76, 0.98, "#48C9B0", "Ear")],
     "mut_x": 229/932, "mut_lbl": "p.Asn229fs (56.1% VAF) — Truncates adaptin trunk & ear", "col": "#16A085"},
    {"y": 0.7, "strain": "VMA4_S1", "gene": "PKH2 (1,081 aa)", "desc": "Sphingolipid-regulated kinase",
     "domains": [(0.165, 0.427, "#5D6D7E", "Kinase Domain (178–461)")],
     "mut_x": 511/1081, "mut_lbl": "p.His511Asp (100% VAF) — Disordered linker hitchhiker (pLDDT = 39.0)", "col": "#7F8C8D"},
    {"y": -0.3, "strain": "VMA22_S", "gene": "BUD27 (796 aa)", "desc": "Prefoldin-like Pol I/II/III chaperone",
     "domains": [(0.55, 0.85, "#D4AC0D", "RPB5-Interacting Region")],
     "mut_x": 529/796, "mut_lbl": "p.Thr529Ile (54.4% VAF, 1/2 copies in 2n) — IDR passenger (pLDDT = 34.9)", "col": "#7F8C8D"}
]

bh = 0.34
for p in proteins:
    y = p["y"]
    ax2.text(-0.02, y + bh/2, f"[{p['strain']}] {p['gene']}\n{p['desc']}",
             ha="right", va="center", fontsize=8.3, fontweight="bold", color="#1C2833")
    ax2.add_patch(patches.Rectangle((0, y), 1.0, bh, facecolor="#EAEDED", edgecolor="#7F8C8D", lw=1.1))
    for ds, de, dcol, dname in p["domains"]:
        ax2.add_patch(patches.Rectangle((ds, y), de - ds, bh, facecolor=dcol, edgecolor="none", alpha=0.88))
        ax2.text((ds + de)/2, y + bh/2, dname, ha="center", va="center", color="white", fontsize=7.5, fontweight="bold")
    mx = p["mut_x"]
    ax2.plot([mx, mx], [y, y + bh + 0.16], color=p["col"], lw=1.8)
    ax2.scatter([mx], [y + bh + 0.16], color=p["col"], s=36, zorder=5)
    if mx > 0.80:
        ax2.text(mx - 0.015, y + bh + 0.16, p["mut_lbl"], ha="right", va="center", fontsize=8.0, fontweight="bold", color=p["col"])
    else:
        ax2.text(mx + 0.015, y + bh + 0.16, p["mut_lbl"], ha="left", va="center", fontsize=8.0, fontweight="bold", color=p["col"])

fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PNG}")
