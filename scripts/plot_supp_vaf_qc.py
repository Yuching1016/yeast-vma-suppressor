import os
import re
import xml.etree.ElementTree as ET
import zipfile
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
XLSX_PATH = os.path.join(REPO_ROOT, "results", "yeast_mutations_all_21strains.xlsx")
OUT_PNG = os.path.join(REPO_ROOT, "figures", "figS1_vaf_and_qc_summary.png")

SHEETS_13 = [
    "vma2_S_vs_vma2_DEL", "VMA4_S1_vs_VMA4_DEL", "VMA4_S2_vs_VMA4_DEL",
    "VMA4_S3_vs_VMA4_DEL", "vma5_S_vs_vma5_DEL", "VMA6_S1_vs_VMA6_DEL",
    "VMA6_S2_vs_VMA6_DEL", "VMA6_S3_vs_VMA6_DEL", "vma11_S_vs_vma11_DEL",
    "vma22_S_vs_vma22_DEL", "VPH2_S1_vs_VPH2_DEL", "VPH2_S2_vs_VPH2_DEL",
    "VPH2_S3_vs_VPH2_DEL",
]

MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS = {"main": MAIN_NS, "r": REL_NS}


def col_to_idx(cell_ref):
    col = "".join(ch for ch in cell_ref if ch.isalpha())
    idx = 0
    for ch in col:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def extract_cell_value(c_el, shared_strings):
    t = c_el.attrib.get("t", "")
    if t == "inlineStr":
        return "".join(el.text or "" for el in c_el.iter(f"{{{MAIN_NS}}}t"))
    v_el = c_el.find("main:v", NS)
    if v_el is None or v_el.text is None:
        return ""
    if t == "s":
        s_idx = int(v_el.text)
        return shared_strings[s_idx] if 0 <= s_idx < len(shared_strings) else ""
    return v_el.text


def load_sheet_table(zf, sheet_path, shared_strings):
    root = ET.fromstring(zf.read(sheet_path))
    raw_rows = []
    for row_el in root.findall(".//main:sheetData/main:row", NS):
        vals = {}
        for c_el in row_el.findall("main:c", NS):
            ref = c_el.attrib.get("r", "")
            c_idx = col_to_idx(ref) if ref else len(vals)
            vals[c_idx] = extract_cell_value(c_el, shared_strings)
        if vals:
            max_i = max(vals.keys())
            raw_rows.append([str(vals.get(i, "")).strip() for i in range(max_i + 1)])
    if not raw_rows:
        return [], []
    hdr_idx = 0
    for idx, r in enumerate(raw_rows[:6]):
        joined = " ".join(x.lower() for x in r)
        if "vaf" in joined or "impact" in joined:
            hdr_idx = idx
            break
    header = [h if h else f"col_{i}" for i, h in enumerate(raw_rows[hdr_idx])]
    records = []
    for r in raw_rows[hdr_idx + 1:]:
        if any(r):
            records.append({header[i]: (r[i] if i < len(r) else "") for i in range(len(header))})
    return header, records


def parse_float(raw):
    s = str(raw).strip()
    if not s or s.upper() in {"NA", "NAN", "NONE", "."}:
        return None
    m = re.search(r"[-+]?\d*\.?\d+", s)
    return float(m.group(0)) if m else None


def parse_vaf(raw):
    s = str(raw).strip()
    is_pct = s.endswith("%")
    val = parse_float(s)
    if val is None:
        return None
    if is_pct or val > 1.0:
        val = val / 100.0
    return val


def pick_col(headers, candidates, fallback_substrings):
    h_map = {h.lower(): h for h in headers}
    for c in candidates:
        if c.lower() in h_map:
            return h_map[c.lower()]
    for h in headers:
        hl = h.lower()
        if any(sub in hl for sub in fallback_substrings):
            return h
    return None


strains, high_cnt, mod_cnt, other_cnt, med_vaf, med_dp = [], [], [], [], [], []

with zipfile.ZipFile(XLSX_PATH, "r") as zf:
    shared_strings = []
    if "xl/sharedStrings.xml" in zf.namelist():
        ss_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        for si in ss_root.findall("main:si", NS):
            shared_strings.append("".join(el.text or "" for el in si.iter(f"{{{MAIN_NS}}}t")))

    wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
    rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
    rid_to_target = {}
    for rel in rels_root:
        tgt = rel.attrib["Target"].lstrip("/")
        if not tgt.startswith("xl/"):
            tgt = "xl/" + tgt
        rid_to_target[rel.attrib["Id"]] = tgt

    sheet_to_path, lower_lookup = {}, {}
    for sh_el in wb_root.findall(".//main:sheets/main:sheet", NS):
        name = sh_el.attrib["name"]
        rid = sh_el.attrib[f"{{{REL_NS}}}id"]
        sheet_to_path[name] = rid_to_target[rid]
        lower_lookup[name.lower()] = name

    for sh in SHEETS_13:
        actual = sh if sh in sheet_to_path else lower_lookup.get(sh.lower())
        if not actual:
            continue
        hdr, rows = load_sheet_table(zf, sheet_to_path[actual], shared_strings)
        vaf_col = pick_col(hdr, ["VAF", "VAF_S", "S_VAF", "AF"], ["vaf"])
        imp_col = pick_col(hdr, ["Impact", "Annotation_Impact"], ["impact"])
        dp_col = pick_col(hdr, ["Depth", "DP", "Total_Depth", "Read_Depth"], ["depth", "dp"])

        vafs = np.array([v for r in rows if (v := parse_vaf(r.get(vaf_col, "") if vaf_col else "")) is not None], dtype=float)
        dps = np.array([d for r in rows if (d := parse_float(r.get(dp_col, "") if dp_col else "")) is not None], dtype=float)
        impacts = [str(r.get(imp_col, "") if imp_col else "").strip().upper() for r in rows]

        nh = sum(1 for x in impacts if x == "HIGH")
        nm = sum(1 for x in impacts if x == "MODERATE")
        no = len(rows) - nh - nm

        strains.append(actual.split("_vs_")[0])
        high_cnt.append(nh)
        mod_cnt.append(nm)
        other_cnt.append(no)
        med_vaf.append(float(np.median(vafs)) if len(vafs) else 0.0)
        med_dp.append(float(np.median(dps)) if len(dps) else 0.0)

x = np.arange(len(strains))
h_arr = np.array(high_cnt)
m_arr = np.array(mod_cnt)
o_arr = np.array(other_cnt)
dp_arr = np.array(med_dp)
vaf_arr = np.array(med_vaf)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14.2, 8.2), dpi=300, facecolor="white",
                               gridspec_kw={"height_ratios": [1.22, 1.0]})

# Panel A: Variant impact composition (HIGH / MODERATE / OTHER)
ax1.bar(x, h_arr, width=0.56, color="#C0392B", edgecolor="#1C2833", lw=0.9, label="HIGH Impact (Frameshift / Stop / Splice)")
ax1.bar(x, m_arr, width=0.56, bottom=h_arr, color="#D35400", edgecolor="#1C2833", lw=0.9, label="MODERATE Impact (Missense / Inframe)")
ax1.bar(x, o_arr, width=0.56, bottom=h_arr + m_arr, color="#2E86C1", edgecolor="#1C2833", lw=0.9,
        alpha=0.85, label="LOW / MODIFIER Variants")

for i in range(len(strains)):
    tot = h_arr[i] + m_arr[i] + o_arr[i]
    ax1.text(x[i], tot + 3.0, f"{tot}\n(H:{h_arr[i]}/M:{m_arr[i]})", ha="center", va="bottom",
             fontsize=7.2, fontweight="bold", color="#1C2833")

ax1.set_xticks(x)
ax1.set_xticklabels(strains, rotation=22, ha="right", fontsize=8.4, fontweight="bold")
ax1.set_ylim(0, 195)
ax1.set_ylabel("Filtered Variant Count", fontsize=9.2, fontweight="bold", color="#1F4E78")
ax1.set_title("A. Variant Functional Impact Breakdown Across 13 Suppressors [Total (HIGH / MODERATE)]",
              fontsize=11.2, fontweight="bold", loc="left", pad=8, color="#1F4E78")
ax1.grid(axis="y", linestyle="--", alpha=0.35)
ax1.legend(loc="upper left", ncol=3, fontsize=8.0, frameon=True)

# Panel B: QC metric (Median Variant Read Depth if available, otherwise Median VAF)
if np.any(dp_arr > 0):
    bars2 = ax2.bar(x, dp_arr, width=0.54, color="#16A085", edgecolor="#1C2833", lw=0.9, alpha=0.9)
    ax2.axhline(np.median(dp_arr), color="#1F4E78", linestyle="--", lw=1.2,
                label=f"Median across 13 strains = {np.median(dp_arr):.1f}x")
    for bar, dv in zip(bars2, dp_arr):
        ax2.text(bar.get_x() + bar.get_width() / 2, dv + 2.5, f"{dv:.0f}x",
                 ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1C2833")
    ax2.set_ylim(0, max(dp_arr) * 1.25)
    ax2.set_ylabel("Median Variant Depth (x)", fontsize=9.2, fontweight="bold", color="#1F4E78")
    ax2.set_title("B. Sequencing QC: Median Read Depth Across Filtered Variants",
                  fontsize=11.2, fontweight="bold", loc="left", pad=8, color="#1F4E78")
else:
    bars2 = ax2.bar(x, vaf_arr, width=0.54, color="#16A085", edgecolor="#1C2833", lw=0.9, alpha=0.9)
    ax2.axhline(np.median(vaf_arr), color="#1F4E78", linestyle="--", lw=1.2,
                label=f"Median across 13 strains = {np.median(vaf_arr):.3f}")
    for bar, mv in zip(bars2, vaf_arr):
        ax2.text(bar.get_x() + bar.get_width() / 2, mv + 0.02, f"{mv:.2f}",
                 ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1C2833")
    ax2.set_ylim(0, 0.85)
    ax2.set_ylabel("Median VAF", fontsize=9.2, fontweight="bold", color="#1F4E78")
    ax2.set_title("B. Clonal Fixation QC: Per-Strain Median VAF",
                  fontsize=11.2, fontweight="bold", loc="left", pad=8, color="#1F4E78")

ax2.set_xticks(x)
ax2.set_xticklabels(strains, rotation=22, ha="right", fontsize=8.4, fontweight="bold")
ax2.grid(axis="y", linestyle="--", alpha=0.35)
ax2.legend(loc="upper left", fontsize=8.2, frameon=True)

plt.tight_layout()
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved supplementary QC figure: {OUT_PNG}")
