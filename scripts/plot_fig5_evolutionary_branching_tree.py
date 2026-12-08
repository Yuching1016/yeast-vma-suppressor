import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
OUT_PNG = os.path.join(FIG_DIR, "fig5_evolutionary_branching_tree.png")

fig, ax = plt.subplots(figsize=(15.5, 8.6), dpi=300, facecolor="white")
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")
ax.set_title("Experimental Evolution Lineage Tree: 7 V-ATPase Knockouts (_DEL, YPGly-) to 13 Suppressors (_S, YPGly+)",
             fontsize=12.0, fontweight="bold", loc="left", pad=10, color="#1F4E78")

cols_hdr = [
    (6.5,  "Ancestor\n(YPGly+)"),
    (24.5, "KO Mother (_DEL)\n[Mito Defect, YPGly-]"),
    (47.0, "Suppressor (_S)\n[Rescued, YPGly+]"),
    (76.7, "Primary Escape Driver & Rescue Route"),
]
for hx, htxt in cols_hdr:
    ax.text(hx, 96.5, htxt, ha="center", va="top", fontsize=8.8, fontweight="bold", color="#1F4E78",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#EBF5FB", edgecolor="#AED6F1", lw=1.0))

ax.add_patch(patches.FancyBboxPatch((2.0, 44.5), 9.0, 7.5, boxstyle="round,pad=0.2",
                                    facecolor="#1F4E78", edgecolor="#154360", lw=1.4, zorder=4))
ax.text(6.5, 48.25, "WT\n(BY4741)", ha="center", va="center", color="white", fontsize=8.3, fontweight="bold", zorder=5)

del_groups = [
    ("VMA2_DEL",  "V1-B",   "#2E86C1", [
        ("VMA2_S",  "ROX1 p.Thr313fs (94%) — C-term repression domain LoF", "#2E86C1", "#EBF5FB"),
    ]),
    ("VMA4_DEL",  "V1-E",   "#2E86C1", [
        ("VMA4_S1", "ROX1 p.His75Asn (100%) — HMG-box core (pLDDT=98.3)", "#2E86C1", "#EBF5FB"),
        ("VMA4_S2", "Chr XIII disomy (1.85x WT) — FET4, STV1, YAP1", "#C0392B", "#FDEDEC"),
        ("VMA4_S3", "Chr XIII disomy (1.86x WT) + XRS2 p.Met716Ile (86%)", "#C0392B", "#FDEDEC"),
    ]),
    ("VMA5_DEL",  "V1-C",   "#2E86C1", [
        ("VMA5_S",  "Chr XIII disomy (1.87x WT) — FET4, STV1, YAP1", "#C0392B", "#FDEDEC"),
    ]),
    ("VMA6_DEL",  "V0-d",   "#16A085", [
        ("VMA6_S1", "ROX1 p.Leu293fs (98%) — Parallel C-term LoF", "#2E86C1", "#EBF5FB"),
        ("VMA6_S2", "ROX1 p.Leu293fs (89%) — Parallel C-term LoF", "#2E86C1", "#EBF5FB"),
        ("VMA6_S3", "ROX1 p.Lys52* (100%) + RAV1 p.Thr322Asn (100%)", "#2E86C1", "#EBF5FB"),
    ]),
    ("VMA11_DEL", "V0-c'",  "#16A085", [
        ("VMA11_S", "WHI2 p.Leu76fs (77%) + APL5 p.Asn229fs (56%) + CBP1 p.Asp199Tyr (79%)", "#7D3C98", "#F5EEF8"),
    ]),
    ("VMA22_DEL", "V0-ER",  "#D35400", [
        ("VMA22_S", "2n polyploidy + aneuploidy (Chr I, III, V, VII, VIII, IX)", "#566573", "#F2F4F4"),
    ]),
    ("VPH2_DEL",  "V0-ER",  "#D35400", [
        ("VPH2_S1", "BEM2 p.Tyr2048Cys (100%) — Rho1-GAP core (pLDDT=88.8)", "#D35400", "#FEF5E7"),
        ("VPH2_S2", "BEM2 p.Tyr2048Cys (100%) — Parallel Rho1-GAP SNV", "#D35400", "#FEF5E7"),
        ("VPH2_S3", "Chr V disomy (1.66x WT, spans BEM2) + ILV1 & ICL1", "#C0392B", "#FDEDEC"),
    ]),
]

y_positions = [86.5 - idx * 6.3 for idx in range(13)]
cur_row = 0
for del_name, mod_lbl, mod_col, s_list in del_groups:
    n_s = len(s_list)
    ys = y_positions[cur_row : cur_row + n_s]
    y_mid = sum(ys) / len(ys)

    ax.plot([11.0, 14.2, 14.2, 18.0], [48.25, 48.25, y_mid, y_mid], color="#7F8C8D", lw=1.2, zorder=2)

    box_h = max(3.9, n_s * 3.1)
    ax.add_patch(patches.FancyBboxPatch((18.0, y_mid - box_h/2), 13.0, box_h, boxstyle="round,pad=0.15",
                                        facecolor="white", edgecolor=mod_col, lw=1.4, zorder=3))
    ax.text(24.5, y_mid, f"{del_name}\n({mod_lbl})", ha="center", va="center", fontsize=7.8, fontweight="bold", color=mod_col, zorder=4)

    for (s_name, mech_txt, m_ec, m_bg), sy in zip(s_list, ys):
        ax.plot([31.0, 36.5, 36.5, 41.5], [y_mid, y_mid, sy, sy], color=m_ec, lw=1.3, zorder=2)
        ax.add_patch(patches.FancyBboxPatch((41.5, sy - 2.0), 11.0, 4.0, boxstyle="round,pad=0.12",
                                            facecolor=m_ec, edgecolor=m_ec, lw=1.1, zorder=3))
        ax.text(47.0, sy, s_name, ha="center", va="center", color="white", fontsize=8.0, fontweight="bold", zorder=4)
        ax.plot([52.5, 55.5], [sy, sy], color=m_ec, lw=1.2, zorder=2)
        ax.add_patch(patches.FancyBboxPatch((55.5, sy - 2.0), 42.5, 4.0, boxstyle="round,pad=0.12",
                                            facecolor=m_bg, edgecolor=m_ec, lw=1.0, zorder=3))
        ax.text(56.4, sy, mech_txt, ha="left", va="center", color="#1C2833", fontsize=7.5, fontweight="bold", zorder=4)

    cur_row += n_s

legend_items = [
    ("#2E86C1", "1. ROX1 LoF (5/13)"),
    ("#C0392B", "2. Chr XIII/V Disomy (4/13)"),
    ("#D35400", "3. BEM2 SNV (2/13)"),
    ("#7D3C98", "4. WHI2/APL5/CBP1 (1/13)"),
    ("#566573", "5. 2n + Aneuploidy (1/13)"),
]
leg_xs = [2.0, 21.5, 45.5, 63.5, 82.0]
for lx, (lc, ltxt) in zip(leg_xs, legend_items):
    ax.add_patch(patches.Rectangle((lx, 1.5), 1.8, 2.0, facecolor=lc, edgecolor="none"))
    ax.text(lx + 2.3, 2.5, ltxt, ha="left", va="center", fontsize=7.6, fontweight="bold", color="#1C2833")

fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Compact Fig 5 saved!")
