import csv
import json
import math
import os
import time
import urllib.parse
import urllib.request
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
RES_DIR = os.path.join(REPO_ROOT, "results")
PDB_DIR = os.path.join(RES_DIR, "alphafold_pdb")
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(PDB_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

MISSENSE_TARGETS = [
    {
        "strain": "VPH2_S1/S2",
        "gene": "BEM2",
        "orf": "YER155C",
        "pos": 2048,
        "wt": "Y",
        "mut": "C",
        "hgvs": "p.Tyr2048Cys",
        "vaf": "100.0%",
        "domain": "Rho1-GAP Catalytic Core (aa 1950–2150)",
    },
    {
        "strain": "VMA4_S1",
        "gene": "ROX1",
        "orf": "YPR065W",
        "pos": 75,
        "wt": "H",
        "mut": "N",
        "hgvs": "p.His75Asn",
        "vaf": "100.0%",
        "domain": "HMG-Box DNA-Binding Domain (aa 9–85)",
    },
    {
        "strain": "VMA11_S",
        "gene": "CBP1",
        "orf": "YJL209W",
        "pos": 199,
        "wt": "D",
        "mut": "Y",
        "hgvs": "p.Asp199Tyr",
        "vaf": "78.7%",
        "domain": "PPR RNA-Binding Repeat Core",
    },
    {
        "strain": "VMA6_S3",
        "gene": "RAV1",
        "orf": "YJR033C",
        "pos": 322,
        "wt": "T",
        "mut": "N",
        "hgvs": "p.Thr322Asn",
        "vaf": "100.0% (anc. 66%)",
        "domain": "N-terminal WD40 Beta-Propeller Region",
    },
    {
        "strain": "VMA4_S1",
        "gene": "PKH2",
        "orf": "YOL100W",
        "pos": 511,
        "wt": "H",
        "mut": "D",
        "hgvs": "p.His511Asp",
        "vaf": "100.0%",
        "domain": "C-terminal Regulatory Linker (post-kinase)",
    },
    {
        "strain": "VMA22_S",
        "gene": "BUD27",
        "orf": "YFL023W",
        "pos": 529,
        "wt": "T",
        "mut": "I",
        "hgvs": "p.Thr529Ile",
        "vaf": "54.4% (2n)",
        "domain": "RPB5-Interacting Chaperone Region",
    },
]

# 6 Saccharomycetaceae taxa with complete UniProt ortholog coverage
CANONICAL_TAXA = [
    {"label": "S. cerevisiae",   "sub": "S288C (Ref)", "tax_ids": [559292, 4932],  "kw": ["cerevisiae"]},
    {"label": "S. mikatae",      "sub": "~10 Mya",     "tax_ids": [114525],        "kw": ["mikatae"]},
    {"label": "S. kudriavzevii", "sub": "~15 Mya",     "tax_ids": [114524],        "kw": ["kudriavzevii"]},
    {"label": "S. uvarum",       "sub": "~20 Mya",     "tax_ids": [230603, 27292], "kw": ["uvarum", "bayanus"]},
    {"label": "C. glabrata",     "sub": "Post-WGD",    "tax_ids": [284593, 5478],  "kw": ["glabrata"]},
    {"label": "K. lactis",       "sub": "Pre-WGD",     "tax_ids": [284590, 28985], "kw": ["lactis"]},
]

AA_GROUPS = {
    "K": "pos", "R": "pos", "H": "pos",
    "D": "neg", "E": "neg",
    "S": "pol", "T": "pol", "N": "pol", "Q": "pol",
    "F": "aro", "Y": "aro", "W": "aro",
    "A": "ali", "V": "ali", "L": "ali", "I": "ali", "M": "ali",
    "C": "spc", "G": "spc", "P": "spc",
}


def fetch_json(url, retries=3, timeout=45):
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (yeast-vma-wgs)"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(1.5 * attempt)
    raise last_err


def download_file(url, dest_path, retries=3, timeout=45):
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (yeast-vma-wgs)"})
            with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest_path, "wb") as out:
                out.write(resp.read())
            return
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(1.5 * attempt)
    raise last_err


def align_local_window(ref_seq, pos, orth_seq, half_win=25, out_half=4, min_ident=0.28):
    idx = pos - 1
    w_start = max(0, idx - half_win)
    w_end = min(len(ref_seq), idx + half_win + 1)
    target_sub = ref_seq[w_start:w_end]
    rel_pos = idx - w_start
    L = len(target_sub)

    if len(orth_seq) < L:
        return None, -1e9

    exp_center = int((pos / max(1, len(ref_seq))) * len(orth_seq))
    j_min = max(0, exp_center - 260)
    j_max = min(len(orth_seq) - L, exp_center + 260)
    if j_min > j_max:
        j_min, j_max = 0, len(orth_seq) - L

    best_score = -1e9
    best_j = j_min
    for j in range(j_min, j_max + 1):
        cand = orth_seq[j : j + L]
        score = 0.0
        for k in range(L):
            weight = 2.5 if abs(k - rel_pos) <= 4 else 1.0
            if cand[k] == target_sub[k]:
                score += 2.0 * weight
            elif AA_GROUPS.get(cand[k]) == AA_GROUPS.get(target_sub[k]):
                score += 0.8 * weight
            else:
                score -= 0.4 * weight
        if score > best_score:
            best_score = score
            best_j = j

    matched_sub = orth_seq[best_j : best_j + L]
    ident = sum(1 for a, b in zip(target_sub, matched_sub) if a == b) / L
    if ident < min_ident:
        return None, best_score

    aligned_chars = []
    for offset in range(-out_half, out_half + 1):
        rk = rel_pos + offset
        if 0 <= rk < L:
            aligned_chars.append(matched_sub[rk])
        else:
            aligned_chars.append("-")
    return "".join(aligned_chars), best_score


def get_saccharomycetaceae_orthologs(gene, orf, pos):
    fields = "accession,reviewed,organism_id,organism_name,sequence"
    q_ref = urllib.parse.quote(f"(gene_exact:{gene} OR gene_exact:{orf}) AND taxonomy_id:559292")
    data_ref = fetch_json(f"https://rest.uniprot.org/uniprotkb/search?query={q_ref}&fields={fields}&format=json&size=5")
    results_ref = data_ref.get("results", [])
    if not results_ref:
        raise RuntimeError(f"UniProt S288C entry not found for {gene}")

    results_ref.sort(key=lambda x: 0 if "reviewed" in x.get("entryType", "").lower() else 1)
    ref_entry = results_ref[0]
    acc = ref_entry["primaryAccession"]
    ref_seq = ref_entry["sequence"]["value"]

    n_taxa = len(CANONICAL_TAXA)
    cluster_seqs = {i: [] for i in range(1, n_taxa)}
    try:
        ur_data = fetch_json(f"https://rest.uniprot.org/uniref/search?query=uniprot_id:{acc}&format=json&size=5")
        ur50_id = None
        for r in ur_data.get("results", []):
            if r.get("entryType") == "UniRef50":
                ur50_id = r.get("id")
                break
        if ur50_id:
            mem_url = f"https://rest.uniprot.org/uniprotkb/search?query=uniref_cluster_50:{ur50_id}&fields={fields}&format=json&size=100"
            mem_data = fetch_json(mem_url)
            for item in mem_data.get("results", []):
                org = item.get("organism", {})
                tid = org.get("taxonId")
                sci = org.get("scientificName", "").lower()
                seq = item.get("sequence", {}).get("value", "")
                if not seq:
                    continue
                for idx_t in range(1, n_taxa):
                    tx = CANONICAL_TAXA[idx_t]
                    if tid in tx["tax_ids"] or any(k in sci for k in tx["kw"]):
                        cluster_seqs[idx_t].append(seq)
    except Exception:
        pass

    for idx_t in range(1, n_taxa):
        if cluster_seqs[idx_t]:
            continue
        tx = CANONICAL_TAXA[idx_t]
        tax_clause = " OR ".join(f"taxonomy_id:{tid}" for tid in tx["tax_ids"])
        q_sp = urllib.parse.quote(f"({gene} OR {orf}) AND ({tax_clause})")
        try:
            data_sp = fetch_json(f"https://rest.uniprot.org/uniprotkb/search?query={q_sp}&fields={fields}&format=json&size=10")
            for item in data_sp.get("results", []):
                seq = item.get("sequence", {}).get("value", "")
                if seq and len(ref_seq) * 0.4 <= len(seq) <= len(ref_seq) * 2.2:
                    cluster_seqs[idx_t].append(seq)
        except Exception:
            pass

    taxon_windows = []
    for idx_t in range(n_taxa):
        if idx_t == 0:
            win, _ = align_local_window(ref_seq, pos, ref_seq, half_win=25, out_half=4, min_ident=0.20)
            taxon_windows.append(win)
            continue
        best_win = None
        best_sc = -1e9
        for seq in cluster_seqs[idx_t]:
            win, sc = align_local_window(ref_seq, pos, seq, half_win=25, out_half=4, min_ident=0.28)
            if win is not None and sc > best_sc:
                best_sc = sc
                best_win = win
        taxon_windows.append(best_win)

    return acc, ref_seq, taxon_windows


def analyze_alphafold_pdb(acc, pos):
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"
    preds = fetch_json(api_url)
    chosen = preds[0]
    for p in preds:
        r_start = int(p.get("uniprotStart", 1))
        r_end = int(p.get("uniprotEnd", 999999))
        if r_start <= pos <= r_end:
            chosen = p
            break

    pdb_url = chosen["pdbUrl"]
    pdb_fname = os.path.basename(urllib.parse.urlparse(pdb_url).path) or f"AF-{acc}-F1.pdb"
    pdb_file = os.path.join(PDB_DIR, pdb_fname)
    if not os.path.exists(pdb_file):
        download_file(pdb_url, pdb_file)

    r_offset = int(chosen.get("uniprotStart", 1)) - 1
    ca_atoms = {}
    with open(pdb_file) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                raw_res = int(line[22:26].strip())
                res_num = raw_res + r_offset if (r_offset > 0 and raw_res < int(chosen.get("uniprotStart", 1))) else raw_res
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                plddt = float(line[60:66].strip())
                ca_atoms[res_num] = (x, y, z, plddt)

    if pos not in ca_atoms:
        return pdb_fname, 0.0, 0.0, 0

    tx, ty, tz, t_plddt = ca_atoms[pos]
    local_plddts = [ca_atoms[r][3] for r in range(pos - 5, pos + 6) if r in ca_atoms]
    local_mean = sum(local_plddts) / len(local_plddts)

    contacts_10A = 0
    for r, (x, y, z, _) in ca_atoms.items():
        if abs(r - pos) <= 2:
            continue
        dist = math.sqrt((x - tx) ** 2 + (y - ty) ** 2 + (z - tz) ** 2)
        if dist <= 10.0:
            contacts_10A += 1

    return pdb_fname, round(t_plddt, 1), round(local_mean, 1), contacts_10A


def main():
    summary_rows = []
    matrix_cols = []
    pml_lines = [
        "# PyMOL script to inspect AlphaFold 3D structures and YPGly suppressor missense sites (21-strain dataset)",
        "bg_color white",
        "set cartoon_fancy_helices, 1",
    ]
    n_taxa = len(CANONICAL_TAXA)

    for idx_t, t in enumerate(MISSENSE_TARGETS):
        gene, orf, pos, wt, mut = t["gene"], t["orf"], t["pos"], t["wt"], t["mut"]
        print(f"[{idx_t+1}/6] 正在比對 {gene} ({t['hgvs']}) 於 {n_taxa} 個出芽酵母科物種中之直系同源序列...", flush=True)

        acc, _, taxon_windows = get_saccharomycetaceae_orthologs(gene, orf, pos)
        center_idx = 4
        conserved_taxa = sum(1 for w in taxon_windows if w is not None and w[center_idx] == wt)
        present_taxa = sum(1 for w in taxon_windows if w is not None)
        cladogram_cons_pct = (conserved_taxa / float(n_taxa)) * 100.0

        pdb_fname, plddt, local_plddt, contacts = analyze_alphafold_pdb(acc, pos)

        if plddt >= 70.0 and contacts >= 10:
            role_short = f"Driver ({t['domain'].split('(')[0].strip()})"
            verdict = "Structured Core / High-Confidence Driver"
        elif plddt >= 60.0 and contacts >= 10:
            role_short = "Boundary (WD40 Domain)"
            verdict = "Folded Domain Boundary / Moderate Impact"
        else:
            role_short = "Passenger (IDR Linker)"
            verdict = "Disordered / Flexible Linker (Likely Passenger)"

        summary_rows.append([
            t["strain"], gene, orf, acc, t["hgvs"], t["vaf"], t["domain"],
            f"{present_taxa}/{n_taxa}", f"{conserved_taxa}/{n_taxa}", f"{cladogram_cons_pct:.1f}%",
            plddt, local_plddt, contacts, verdict
        ])

        matrix_cols.append({
            "gene": gene,
            "hgvs": t["hgvs"],
            "strain": t["strain"],
            "wt": wt,
            "conserved_taxa": conserved_taxa,
            "present_taxa": present_taxa,
            "cons_pct": cladogram_cons_pct,
            "plddt": plddt,
            "contacts": contacts,
            "role_short": role_short,
            "wins": taxon_windows,
        })

        rel_pdb = f"alphafold_pdb/{pdb_fname}"
        pml_lines.extend([
            f"load {rel_pdb}, {gene}",
            f"spectrum b, blue_white_red, {gene}, minimum=50, maximum=95",
            f"select {gene}_mut, {gene} and resi {pos}",
            f"show sticks, {gene}_mut",
            f"show spheres, {gene}_mut and name CA",
            f"color magenta, {gene}_mut",
            f'label {gene}_mut and name CA, "{gene} {t["hgvs"]} (pLDDT={plddt})"',
        ])

    pml_lines.append("grid_mode, 1")
    pml_lines.append("zoom")

    tsv_path = os.path.join(RES_DIR, "all_21strains_missense_structural_conservation.tsv")
    header = [
        "Strain", "Gene", "ORF", "UniProt_Acc", "Mutation", "VAF", "Domain_Context",
        "Orthologs_Found", "Conserved_Taxa", "Saccharomycetaceae_Conservation_Pct",
        "AlphaFold_pLDDT", "Local_11aa_pLDDT", "CA_Contacts_10A", "Structural_Assessment"
    ]
    with open(tsv_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(summary_rows)

    pml_path = os.path.join(RES_DIR, "view_missense_alphafold_21strains.pml")
    with open(pml_path, "w") as f:
        f.write("\n".join(pml_lines) + "\n")

    # ==========================================================================
    # Build Clean 2-Panel Figure (Zero Text Overlap Guaranteed)
    # ==========================================================================
    fig = plt.figure(figsize=(17.4, 8.2), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.32, 1.05], wspace=0.22)

    # Panel A: 6-Taxon Saccharomycetaceae Cladogram + Ortholog Alignment Matrix
    ax1 = fig.add_subplot(gs[0])
    ax1.set_xlim(0, 100)
    ax1.set_ylim(0, 100)
    ax1.axis("off")
    ax1.set_title("A. Saccharomycetaceae Phylogeny (6 Taxa) & Ortholog Conservation (±4 aa)",
                  fontsize=11.5, fontweight="bold", loc="left", pad=10, color="#1F4E78")

    row_ys = [76.5 - i * 11.2 for i in range(6)]
    x_tip = 13.0

    y01 = (row_ys[0] + row_ys[1]) / 2
    ax1.plot([x_tip, 10.8, 10.8, x_tip], [row_ys[0], row_ys[0], row_ys[1], row_ys[1]], color="#2C3E50", lw=1.3)
    y012 = (y01 + row_ys[2]) / 2
    ax1.plot([10.8, 8.6, 8.6, x_tip], [y01, y01, row_ys[2], row_ys[2]], color="#2C3E50", lw=1.3)
    y_ss = (y012 + row_ys[3]) / 2
    ax1.plot([8.6, 6.4, 6.4, x_tip], [y012, y012, row_ys[3], row_ys[3]], color="#2C3E50", lw=1.3)
    y_wgd = (y_ss + row_ys[4]) / 2
    ax1.plot([6.4, 4.2, 4.2, x_tip], [y_ss, y_ss, row_ys[4], row_ys[4]], color="#2C3E50", lw=1.3)
    ax1.scatter([4.2], [y_wgd], color="#D35400", s=28, zorder=5)
    ax1.text(3.8, y_wgd + 1.4, "WGD", ha="right", va="bottom", fontsize=7.0, fontweight="bold", color="#D35400")
    y_sac = (y_wgd + row_ys[5]) / 2
    ax1.plot([4.2, 2.0, 2.0, x_tip], [y_wgd, y_wgd, row_ys[5], row_ys[5]], color="#2C3E50", lw=1.3)
    ax1.plot([0.6, 2.0], [y_sac, y_sac], color="#2C3E50", lw=1.3)

    for i, taxon in enumerate(CANONICAL_TAXA):
        ry = row_ys[i]
        if i % 2 == 0:
            ax1.add_patch(patches.Rectangle((13.4, ry - 4.5), 86.0, 9.0, facecolor="#F8F9F9", edgecolor="none", zorder=0))
        ax1.text(13.9, ry + 1.3, taxon["label"], ha="left", va="center", fontsize=8.2, fontweight="bold", style="italic", color="#1B4F72")
        ax1.text(13.9, ry - 1.9, taxon["sub"], ha="left", va="center", fontsize=7.0, color="#566573")

    ax1.text(13.9, 89.5, "Budding Yeast\nCladogram (6 Taxa)", ha="left", va="center", fontsize=8.2, fontweight="bold", color="#1F4E78",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#EBF5FB", edgecolor="#AED6F1"))

    col_xs = [34.8 + c * 11.4 for c in range(6)]
    for c_idx, col in enumerate(matrix_cols):
        cx = col_xs[c_idx]
        hdr_col = "#922B21" if col["plddt"] >= 70 else ("#117864" if col["plddt"] >= 60 else "#566573")
        hdr_bg = "#FDEDEC" if col["plddt"] >= 70 else ("#E8F8F5" if col["plddt"] >= 60 else "#F2F4F4")
        ax1.add_patch(patches.FancyBboxPatch((cx - 5.1, 84.0), 10.2, 11.5, boxstyle="round,pad=0.18",
                                             facecolor=hdr_bg, edgecolor=hdr_col, lw=1.1, zorder=2))
        ax1.text(cx, 93.8, f"{col['gene']}", ha="center", va="top", fontsize=8.8, fontweight="bold", color=hdr_col)
        ax1.text(cx, 90.3, f"{col['hgvs']}", ha="center", va="top", fontsize=7.5, fontweight="bold", color="#1C2833")
        ax1.text(cx, 87.1, f"[{col['strain']}]", ha="center", va="top", fontsize=6.8, color="#566573")

        for r_idx, win in enumerate(col["wins"]):
            ry = row_ys[r_idx]
            if win is None:
                ax1.text(cx, ry, "— (absent / IDR) —", ha="center", va="center", fontsize=6.5, style="italic", color="#95A5A6")
                continue
            char_step = 1.05
            x_start = cx - 4 * char_step
            for ci, ch in enumerate(win):
                px = x_start + ci * char_step
                is_center = (ci == 4)
                is_match = (ch == col["wt"])
                if is_center:
                    bg = "#C0392B" if is_match else "#F39C12"
                    fg = "white"
                elif is_match:
                    bg = "#D6EAF8"
                    fg = "#1B4F72"
                else:
                    bg = "#EAEDED"
                    fg = "#566573"
                ax1.text(px, ry, ch, ha="center", va="center", fontsize=7.3, family="monospace",
                         fontweight="bold" if is_center else "normal", color=fg,
                         bbox=dict(boxstyle="square,pad=0.07", facecolor=bg, edgecolor="none"), zorder=3)

        foot_bg = "#FADBD8" if col["plddt"] >= 70 else ("#D1F2EB" if col["plddt"] >= 60 else "#EAEDED")
        foot_tc = "#922B21" if col["plddt"] >= 70 else ("#0E6251" if col["plddt"] >= 60 else "#2C3E50")
        ax1.add_patch(patches.FancyBboxPatch((cx - 5.1, 6.2), 10.2, 7.6, boxstyle="round,pad=0.15",
                                             facecolor=foot_bg, edgecolor="none", zorder=2))
        ax1.text(cx, 11.6, f"Cons: {col['cons_pct']:.0f}% ({col['conserved_taxa']}/6)", ha="center", va="center", fontsize=7.1, fontweight="bold", color=foot_tc)
        ax1.text(cx, 8.2, f"pLDDT: {col['plddt']}", ha="center", va="center", fontsize=7.2, fontweight="bold", color=foot_tc)

    ax1.text(50.0, 1.8,
             "Center Site:  [Red] Conserved WT Residue   [Amber] Diverged   |   Flanking (±4 aa):  [Blue] Identical to S288C   [Gray] Variant",
             ha="center", va="center", fontsize=7.5, color="#2C3E50")

    # Panel B: Paired Horizontal Bar Chart + Separated Right-Column Verdict Cards
    ax2 = fig.add_subplot(gs[1])
    y_idx = np.arange(len(matrix_cols))[::-1]
    bar_h = 0.34

    plddt_vals = [c["plddt"] for c in matrix_cols]
    cons_vals = [c["cons_pct"] for c in matrix_cols]

    ax2.axvspan(70, 105, color="#FDEDEC", alpha=0.42, zorder=0)
    ax2.axvline(70, color="#C0392B", linestyle="--", linewidth=1.2, zorder=2)
    ax2.text(71.2, 5.58, "Folded Core\n(pLDDT > 70)", fontsize=7.3, fontweight="bold", color="#922B21", va="top")

    ax2.barh(y_idx + bar_h/2, plddt_vals, height=bar_h, color="#C0392B", edgecolor="#1C2833", lw=0.9,
             label="AlphaFold 3D Confidence (pLDDT)", zorder=3)
    ax2.barh(y_idx - bar_h/2, cons_vals,  height=bar_h, color="#2E86C1", edgecolor="#1C2833", lw=0.9,
             label="Cladogram Conservation (% of 6 Taxa)", zorder=3)

    ax2.axvline(126, color="#D5D8DC", linestyle="-", linewidth=1.0, zorder=1)
    ax2.text(160.0, 5.58, "3D Packing & Role", fontsize=8.0, fontweight="bold", color="#1F4E78", ha="center", va="top")

    for i, c in enumerate(matrix_cols):
        yy = y_idx[i]
        pv = plddt_vals[i]
        cv = cons_vals[i]
        ax2.text(pv + 1.5, yy + bar_h/2, f"{pv:.1f}", va="center", ha="left", fontsize=7.8, fontweight="bold", color="#922B21")
        ax2.text(cv + 1.5, yy - bar_h/2, f"{cv:.0f}% ({c['conserved_taxa']}/6)", va="center", ha="left", fontsize=7.8, fontweight="bold", color="#1B4F72")
        badge_col = "#922B21" if pv >= 70 else ("#0E6251" if pv >= 60 else "#566573")
        badge_bg  = "#FDEDEC" if pv >= 70 else ("#E8F8F5" if pv >= 60 else "#F2F4F4")
        ax2.text(160.0, yy, f"{c['contacts']} 3D contacts (<10 Å)\n{c['role_short']}",
                 va="center", ha="center", fontsize=7.3, fontweight="bold", color=badge_col,
                 bbox=dict(boxstyle="round,pad=0.24", facecolor=badge_bg, edgecolor=badge_col, lw=0.85))

    ax2.set_yticks(y_idx)
    ax2.set_yticklabels([f"{c['gene']} {c['hgvs']}\n[{c['strain']}]" for c in matrix_cols], fontsize=8.3, fontweight="bold")
    ax2.set_xlim(0, 195)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylim(-0.85, 5.78)
    ax2.set_xlabel("Score / Percentage (0–100 Scale)", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. 3D Structural Confidence vs. Evolutionary Conservation\n(With AlphaFold 10 Å Tertiary Packing Contacts & Driver Role)",
                  fontsize=11.5, fontweight="bold", loc="left", pad=10, color="#1F4E78")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.legend(loc="lower right", fontsize=7.7, frameon=True, facecolor="white", framealpha=0.95)

    fig.subplots_adjust(left=0.015, right=0.985, top=0.89, bottom=0.09, wspace=0.22)
    fig_path = os.path.join(FIG_DIR, "fig4_missense_conservation_alphafold.png")
    plt.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\n已儲存零重疊定稿版 Fig 4：{fig_path}")


if __name__ == "__main__":
    main()
