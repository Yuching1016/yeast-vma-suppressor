import csv
import os
import re
import xml.etree.ElementTree as ET
import zipfile
import numpy as np

XLSX_PATH = "results/yeast_mutations_all_21strains.xlsx"
OUT_TSV = "results/supp_13strains_vaf_summary.tsv"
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
        parts = [el.text or "" for el in c_el.iter(f"{{{MAIN_NS}}}t")]
        return "".join(parts)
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

    # Locate the header row (prefer row containing 'vaf' or 'impact')
    hdr_idx = 0
    for idx, r in enumerate(raw_rows[:6]):
        joined = " ".join(x.lower() for x in r)
        if "vaf" in joined or "impact" in joined:
            hdr_idx = idx
            break

    header = [h if h else f"col_{i}" for i, h in enumerate(raw_rows[hdr_idx])]
    records = []
    for r in raw_rows[hdr_idx + 1:]:
        if not any(r):
            continue
        records.append({header[i]: (r[i] if i < len(r) else "") for i in range(len(header))})
    return header, records


def parse_vaf(raw):
    s = str(raw).strip()
    if not s or s.upper() in {"NA", "NAN", "NONE", "."}:
        return None
    is_pct = s.endswith("%")
    m = re.search(r"[-+]?\d*\.?\d+", s)
    if not m:
        return None
    val = float(m.group(0))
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


with zipfile.ZipFile(XLSX_PATH, "r") as zf:
    shared_strings = []
    if "xl/sharedStrings.xml" in zf.namelist():
        ss_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        for si in ss_root.findall("main:si", NS):
            parts = [t.text or "" for t in si.iter(f"{{{MAIN_NS}}}t")]
            shared_strings.append("".join(parts))

    wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
    rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
    rid_to_target = {}
    for rel in rels_root:
        tgt = rel.attrib["Target"].lstrip("/")
        if not tgt.startswith("xl/"):
            tgt = "xl/" + tgt
        rid_to_target[rel.attrib["Id"]] = tgt

    sheet_to_path = {}
    lower_lookup = {}
    for sh_el in wb_root.findall(".//main:sheets/main:sheet", NS):
        name = sh_el.attrib["name"]
        rid = sh_el.attrib[f"{{{REL_NS}}}id"]
        sheet_to_path[name] = rid_to_target[rid]
        lower_lookup[name.lower()] = name

    # Inspect first _vs_ sheet instead of Summary_All_21
    probe_sh = next((s for s in SHEETS_13 if (s in sheet_to_path or s.lower() in lower_lookup)), None)
    if probe_sh:
        actual_probe = probe_sh if probe_sh in sheet_to_path else lower_lookup[probe_sh.lower()]
        p_hdr, p_rows = load_sheet_table(zf, sheet_to_path[actual_probe], shared_strings)
        print(f"[偵測] 工作表 '{actual_probe}' 欄位: {p_hdr}")
        if p_rows:
            print(f"[偵測] 第一筆資料: {p_rows[0]}\n")

    out_rows = []
    print(f"{'Strain':<10} {'Total':>6} {'Fix>=0.85':>9} {'Subcl':>6} {'HIGH':>5} {'MOD':>5} {'Med_VAF':>8}")
    print("-" * 58)
    for sh in SHEETS_13:
        actual_name = sh if sh in sheet_to_path else lower_lookup.get(sh.lower())
        if not actual_name:
            continue
        hdr, rows = load_sheet_table(zf, sheet_to_path[actual_name], shared_strings)
        vaf_col = pick_col(hdr, ["VAF", "VAF_S", "S_VAF", "Variant_VAF", "AF"], ["vaf"])
        imp_col = pick_col(hdr, ["Impact", "Annotation_Impact", "Variant_Impact"], ["impact"])

        strain = actual_name.split("_vs_")[0]
        vafs = np.array([v for r in rows if (v := parse_vaf(r.get(vaf_col, "") if vaf_col else "")) is not None], dtype=float)
        impacts = [str(r.get(imp_col, "") if imp_col else "").strip().upper() for r in rows]

        n_fix = int(np.sum(vafs >= 0.85)) if len(vafs) else 0
        n_sub = int(np.sum((vafs >= 0.15) & (vafs < 0.85))) if len(vafs) else 0
        n_high = sum(1 for x in impacts if x == "HIGH")
        n_mod = sum(1 for x in impacts if x == "MODERATE")
        med_vaf = float(np.median(vafs)) if len(vafs) else 0.0
        print(f"{strain:<10} {len(rows):>6} {n_fix:>9} {n_sub:>6} {n_high:>5} {n_mod:>5} {med_vaf:>8.3f}")
        out_rows.append([strain, len(rows), n_fix, n_sub, n_high, n_mod, round(med_vaf, 3)])

with open(OUT_TSV, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Strain", "Total_Variants", "Fixed_VAF_ge_0.85", "Subclonal_0.15_0.85", "HIGH_Impact", "MODERATE_Impact", "Median_VAF"])
    w.writerows(out_rows)
print(f"\n已輸出摘要表至：{OUT_TSV}")
