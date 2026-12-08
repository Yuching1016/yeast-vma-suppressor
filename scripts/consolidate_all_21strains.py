import csv
import gzip
import os
import statistics
import subprocess
import zipfile
from xml.sax.saxutils import escape

ALL_21_STRAINS = [
    "WT",
    "VMA2_DEL", "VMA2_S",
    "VMA4_DEL", "VMA4_S1", "VMA4_S2", "VMA4_S3",
    "VMA5_DEL", "VMA5_S",
    "VMA6_DEL", "VMA6_S1", "VMA6_S2", "VMA6_S3",
    "VMA11_DEL", "VMA11_S",
    "VMA22_DEL", "VMA22_S",
    "VPH2_DEL", "VPH2_S1", "VPH2_S2", "VPH2_S3",
]

NUCLEAR = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
IMPACT_RANK = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}

# 1. 染色體拷貝數 (Aneuploidy_21_Strains)
cov_data = {}
medians = {}
for s in ALL_21_STRAINS:
    cov_file = f"results/{s}_chr_cov.tsv"
    if not os.path.exists(cov_file) and os.path.exists(f"bam/{s}.bam"):
        subprocess.run(f"samtools coverage bam/{s}.bam > {cov_file}", shell=True, check=True)
    with open(cov_file) as f:
        d = {}
        for row in csv.DictReader(f, delimiter="\t"):
            c_col = "#rname" if "#rname" in row else "rname"
            d[row[c_col]] = float(row["meandepth"])
        cov_data[s] = d
        medians[s] = statistics.median(d[c] for c in NUCLEAR)

all_contigs = NUCLEAR + (["Mito"] if "Mito" in cov_data["WT"] else [])
aneu_headers = ["Chr", *ALL_21_STRAINS]
aneu_col_types = ["str"] + ["f2"] * len(ALL_21_STRAINS)
aneu_rows = []
aneu_styles = []
for c in all_contigs:
    row = [c]
    s_row = [0]
    for s in ALL_21_STRAINS:
        val = round(cov_data[s][c] / medians[s], 2)
        row.append(val)
        if c == "Mito":
            s_row.append(0)
        elif val >= 1.65:
            s_row.append(2)
        elif val >= 1.35 or val <= 0.75:
            s_row.append(3)
        else:
            s_row.append(0)
    aneu_rows.append(row)
    aneu_styles.append(s_row)

# 2. 基因剔除驗證 (Genotype_21_Strains)
target_orfs = {
    "YBR127C": "VMA2 (Target KO)",
    "YOR332W": "VMA4 (Target KO)",
    "YKL080W": "VMA5 (Target KO)",
    "YLR447C": "VMA6 (Target KO)",
    "YPL234C": "VMA11 (Target KO)",
    "YHR060W": "VMA22 (Target KO)",
    "YKL119C": "VPH2 (Target KO)",
    "YOR202W": "HIS3 (BY4741 his3Δ1)",
    "YCL018W": "LEU2 (BY4741 leu2Δ0)",
    "YLR303W": "MET15 (BY4741 met15Δ0)",
    "YEL021W": "URA3 (BY4741 ura3Δ0)",
}
bed_lines = []
with gzip.open("ref/S288C.gff3.gz", "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        attrs = dict(item.split("=", 1) for item in p[8].split(";") if "=" in item)
        gid = attrs.get("ID", "")
        if gid.startswith("gene:"):
            orf = gid.split(":", 1)[1]
            if orf in target_orfs:
                bed_lines.append(f"{p[0]}\t{int(p[3])-1}\t{int(p[4])}\t{orf}\t{target_orfs[orf]}\n")

with open("results/tmp_all21_ko.bed", "w") as bed:
    bed.writelines(sorted(set(bed_lines)))

bams = [f"bam/{s}.bam" for s in ALL_21_STRAINS]
bed_out = subprocess.check_output(["samtools", "bedcov", "results/tmp_all21_ko.bed"] + bams, text=True)
os.remove("results/tmp_all21_ko.bed")

ko_headers = ["ORF", "Marker", *ALL_21_STRAINS]
ko_col_types = ["str", "str"] + ["f2"] * len(ALL_21_STRAINS)
ko_rows = []
ko_styles = []
for line in bed_out.splitlines():
    cols = line.split("\t")
    length = max(1, int(cols[2]) - int(cols[1]))
    row = [cols[3], cols[4]]
    s_row = [0, 0]
    for idx, s in enumerate(ALL_21_STRAINS):
        val = round((float(cols[5 + idx]) / length) / medians[s], 2)
        row.append(val)
        s_row.append(2 if val <= 0.10 else 0)
    ko_rows.append(row)
    ko_styles.append(s_row)

# 3. 變異解析與成對比較
def load_vcf(s):
    vcf_path = f"vcf/{s}.ann.vcf.gz"
    variants = {}
    with gzip.open(vcf_path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            chrom, pos, _, ref, alt, qual, _, info, fmt, sample_col = p[:10]
            qual_val = float(qual) if qual != "." else 0.0
            fdict = dict(zip(fmt.split(":"), sample_col.split(":")))
            gt = fdict.get("GT", "./.")
            ads = [int(x) if x.isdigit() else 0 for x in fdict.get("AD", "0,0").split(",")]
            ref_cnt = ads[0] if len(ads) > 0 else 0
            alt_cnt = sum(ads[1:]) if len(ads) > 1 else 0
            tot_cnt = ref_cnt + alt_cnt
            vaf = round(alt_cnt / tot_cnt, 3) if tot_cnt > 0 else 0.0

            best_ann = []
            for item in info.split(";"):
                if item.startswith("ANN="):
                    ann_list = [a.split("|") for a in item[4:].split(",")]
                    ann_list.sort(key=lambda a: IMPACT_RANK.get(a[2] if len(a) > 2 else "", 4))
                    best_ann = ann_list[0]
                    break
            effect = best_ann[1] if len(best_ann) > 1 else ""
            impact = best_ann[2] if len(best_ann) > 2 else ""
            gname = best_ann[3] if len(best_ann) > 3 and best_ann[3] else (best_ann[4] if len(best_ann) > 4 else "")
            gid = best_ann[4] if len(best_ann) > 4 else ""
            hgvs_c = best_ann[9] if len(best_ann) > 9 else ""
            hgvs_p = best_ann[10] if len(best_ann) > 10 else ""

            key = (chrom, int(pos), ref, alt)
            variants[key] = [
                chrom, int(pos), ref, alt, round(qual_val, 1), tot_cnt, gt,
                f"{ref_cnt},{alt_cnt}", vaf, 0.0,
                gname, gid, impact, effect, hgvs_c, hgvs_p
            ]
    return variants

vcf_cache = {s: load_vcf(s) for s in ALL_21_STRAINS}
var_headers = [
    "Chr", "Pos", "Ref", "Alt", "Qual", "Depth", "Genotype", "Ref_Alt_Reads", "VAF", "Ctrl_VAF",
    "Gene_Name", "Gene_ID", "Impact", "Effect", "DNA_Change", "Protein_Change"
]
var_col_types = [
    "str", "int", "str", "str", "f1", "int", "str", "str", "f3", "f3",
    "str", "str", "str", "str", "str", "str"
]

def compare_strains(query_s, ctrl_s):
    q_vars = vcf_cache[query_s]
    c_vars = vcf_cache[ctrl_s]
    rows = []
    for k, v in q_vars.items():
        if v[4] < 30 or v[5] < 10 or v[8] < 0.15:
            continue
        c_vaf = c_vars[k][8] if k in c_vars else 0.0
        if c_vaf < 0.05 or (v[8] - c_vaf) >= 0.25:
            r = list(v)
            r[9] = c_vaf
            rows.append(r)
    rows.sort(key=lambda x: (IMPACT_RANK.get(x[12], 4), -x[8]))
    styles = []
    for r in rows:
        imp = r[12]
        if imp == "HIGH":
            styles.append([2] * len(var_headers))
        elif imp == "MODERATE":
            styles.append([3] * len(var_headers))
        else:
            styles.append([0] * len(var_headers))
    return rows, styles

comparisons = [
    # 13 Suppressors vs Parental (_DEL)
    ("VMA2_S_vs_VMA2_DEL", "VMA2_S", "VMA2_DEL"),
    ("VMA4_S1_vs_VMA4_DEL", "VMA4_S1", "VMA4_DEL"),
    ("VMA4_S2_vs_VMA4_DEL", "VMA4_S2", "VMA4_DEL"),
    ("VMA4_S3_vs_VMA4_DEL", "VMA4_S3", "VMA4_DEL"),
    ("VMA5_S_vs_VMA5_DEL", "VMA5_S", "VMA5_DEL"),
    ("VMA6_S1_vs_VMA6_DEL", "VMA6_S1", "VMA6_DEL"),
    ("VMA6_S2_vs_VMA6_DEL", "VMA6_S2", "VMA6_DEL"),
    ("VMA6_S3_vs_VMA6_DEL", "VMA6_S3", "VMA6_DEL"),
    ("VMA11_S_vs_VMA11_DEL", "VMA11_S", "VMA11_DEL"),
    ("VMA22_S_vs_VMA22_DEL", "VMA22_S", "VMA22_DEL"),
    ("VPH2_S1_vs_VPH2_DEL", "VPH2_S1", "VPH2_DEL"),
    ("VPH2_S2_vs_VPH2_DEL", "VPH2_S2", "VPH2_DEL"),
    ("VPH2_S3_vs_VPH2_DEL", "VPH2_S3", "VPH2_DEL"),
    # All 20 Mutant / Suppressor Strains vs WT
    ("VMA2_DEL_vs_WT", "VMA2_DEL", "WT"),
    ("VMA2_S_vs_WT", "VMA2_S", "WT"),
    ("VMA4_DEL_vs_WT", "VMA4_DEL", "WT"),
    ("VMA4_S1_vs_WT", "VMA4_S1", "WT"),
    ("VMA4_S2_vs_WT", "VMA4_S2", "WT"),
    ("VMA4_S3_vs_WT", "VMA4_S3", "WT"),
    ("VMA5_DEL_vs_WT", "VMA5_DEL", "WT"),
    ("VMA5_S_vs_WT", "VMA5_S", "WT"),
    ("VMA6_DEL_vs_WT", "VMA6_DEL", "WT"),
    ("VMA6_S1_vs_WT", "VMA6_S1", "WT"),
    ("VMA6_S2_vs_WT", "VMA6_S2", "WT"),
    ("VMA6_S3_vs_WT", "VMA6_S3", "WT"),
    ("VMA11_DEL_vs_WT", "VMA11_DEL", "WT"),
    ("VMA11_S_vs_WT", "VMA11_S", "WT"),
    ("VMA22_DEL_vs_WT", "VMA22_DEL", "WT"),
    ("VMA22_S_vs_WT", "VMA22_S", "WT"),
    ("VPH2_DEL_vs_WT", "VPH2_DEL", "WT"),
    ("VPH2_S1_vs_WT", "VPH2_S1", "WT"),
    ("VPH2_S2_vs_WT", "VPH2_S2", "WT"),
    ("VPH2_S3_vs_WT", "VPH2_S3", "WT"),
]

comp_data = {}
comp_styles = {}
for name, q, c in comparisons:
    r, s = compare_strains(q, c)
    comp_data[name] = r
    comp_styles[name] = s

summary_headers = ["Comparison", "Total_Filtered_Variants", "HIGH_Impact", "MODERATE_Impact", "Top_Coding_Genes"]
summary_col_types = ["str", "int", "int", "int", "str"]
summary_rows = []
summary_styles = []
for name, _, _ in comparisons:
    rows = comp_data[name]
    n_high = sum(1 for r in rows if r[12] == "HIGH")
    n_mod = sum(1 for r in rows if r[12] == "MODERATE")
    seen = []
    for r in rows:
        if r[12] in ("HIGH", "MODERATE") and r[10] and r[10] not in seen:
            lbl = f"{r[10]} ({r[15]})" if r[15] else r[10]
            if lbl not in seen:
                seen.append(lbl)
    summary_rows.append([name, len(rows), n_high, n_mod, ", ".join(seen[:6]) if seen else "None"])
    if n_high > 0:
        summary_styles.append([2] * len(summary_headers))
    elif n_mod > 0:
        summary_styles.append([3] * len(summary_headers))
    else:
        summary_styles.append([0] * len(summary_headers))

def col_letter(idx):
    s = ""
    idx += 1
    while idx > 0:
        idx, rem = divmod(idx - 1, 26)
        s = chr(65 + rem) + s
    return s

def clean_xml_str(val):
    return "".join(ch for ch in str(val) if ch in ("\t", "\n", "\r") or ord(ch) >= 32)

def write_pro_xlsx(out_path, sheets):
    styles_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <numFmts count="3">
    <numFmt numFmtId="164" formatCode="0.00"/>
    <numFmt numFmtId="165" formatCode="0.000"/>
    <numFmt numFmtId="166" formatCode="0.0"/>
  </numFmts>
  <fonts count="4">
    <font><sz val="10"/><color rgb="FF000000"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FFFFFFFF"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FF9C0006"/><name val="Calibri"/></font>
    <font><sz val="10"/><color rgb="FF9C6500"/><name val="Calibri"/></font>
  </fonts>
  <fills count="5">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF1F4E78"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFFC7CE"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFFEB9C"/><bgColor indexed="64"/></patternFill></fill>
  </fills>
  <borders count="2">
    <border><left/><right/><top/><bottom/><diagonal/></border>
    <border>
      <left style="thin"><color rgb="FFD9D9D9"/></left>
      <right style="thin"><color rgb="FFD9D9D9"/></right>
      <top style="thin"><color rgb="FFD9D9D9"/></top>
      <bottom style="thin"><color rgb="FFD9D9D9"/></bottom>
      <diagonal/>
    </border>
  </borders>
  <cellStyleXfs count="1">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
  </cellStyleXfs>
  <cellXfs count="13">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="2" fillId="3" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="3" fillId="4" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>
    <xf numFmtId="164" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="164" fontId="2" fillId="3" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="164" fontId="3" fillId="4" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="165" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="165" fontId="2" fillId="3" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="165" fontId="3" fillId="4" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="166" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="166" fontId="2" fillId="3" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
    <xf numFmtId="166" fontId="3" fillId="4" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="top"/></xf>
  </cellXfs>
  <cellStyles count="1">
    <cellStyle name="Normal" xfId="0" builtinId="0"/>
  </cellStyles>
</styleSheet>"""

    with zipfile.ZipFile(out_path, "w", zipfile.ZIP_DEFLATED) as zf:
        ct_overrides = "\n".join(
            f'  <Override PartName="/xl/worksheets/sheet{i}.xml" '
            f'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            for i in range(1, len(sheets) + 1)
        )
        zf.writestr("[Content_Types].xml", f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
{ct_overrides}
</Types>""")
        zf.writestr("_rels/.rels", """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>""")
        sheet_tags = "\n".join(
            f'    <sheet name="{escape(name[:31])}" sheetId="{i}" r:id="rId{i}"/>'
            for i, (name, _, _, _, _) in enumerate(sheets, 1)
        )
        zf.writestr("xl/workbook.xml", f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets>
{sheet_tags}
  </sheets>
</workbook>""")
        rel_tags = "\n".join(
            f'  <Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>'
            for i in range(1, len(sheets) + 1)
        )
        style_rid = f"rId{len(sheets) + 1}"
        zf.writestr("xl/_rels/workbook.xml.rels", f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
{rel_tags}
  <Relationship Id="{style_rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>""")
        zf.writestr("xl/styles.xml", styles_xml)

        for i, (sh_name, headers, rows, cell_styles, col_formats) in enumerate(sheets, 1):
            n_cols = len(headers)
            n_rows = len(rows) + 1
            last_col = col_letter(n_cols - 1)
            max_w = 52 if sh_name == "Summary_All_21" else 28

            col_xmls = []
            for c_idx, h in enumerate(headers):
                max_len = len(str(h)) + 3
                for r in rows[:250]:
                    val_len = len(str(r[c_idx])) + 2 if r[c_idx] is not None else 0
                    if val_len > max_len:
                        max_len = val_len
                width = min(max(max_len, 9), max_w)
                col_xmls.append(f'    <col min="{c_idx+1}" max="{c_idx+1}" width="{width}" customWidth="1"/>')

            row_xmls = []
            h_cells = [
                f'<c r="{col_letter(c_idx)}1" s="1" t="inlineStr"><is><t>{escape(clean_xml_str(val))}</t></is></c>'
                for c_idx, val in enumerate(headers)
            ]
            row_xmls.append(f'    <row r="1" ht="24" customHeight="1">{"".join(h_cells)}</row>')

            for r_idx, row in enumerate(rows, 2):
                s_row = cell_styles[r_idx - 2] if cell_styles else [0] * n_cols
                cells = []
                for c_idx, val in enumerate(row):
                    ref = f"{col_letter(c_idx)}{r_idx}"
                    base_st = s_row[c_idx]
                    fmt_type = col_formats[c_idx] if col_formats else "str"
                    if fmt_type == "f2":
                        st = {0: 4, 2: 5, 3: 6}.get(base_st, 4)
                    elif fmt_type == "f3":
                        st = {0: 7, 2: 8, 3: 9}.get(base_st, 7)
                    elif fmt_type == "f1":
                        st = {0: 10, 2: 11, 3: 12}.get(base_st, 10)
                    else:
                        st = base_st
                    if isinstance(val, (int, float)) and not isinstance(val, bool):
                        cells.append(f'<c r="{ref}" s="{st}"><v>{val}</v></c>')
                    else:
                        txt = escape(clean_xml_str("" if val is None else val))
                        cells.append(f'<c r="{ref}" s="{st}" t="inlineStr"><is><t>{txt}</t></is></c>')
                row_xmls.append(f'    <row r="{r_idx}">{"".join(cells)}</row>')

            zf.writestr(f"xl/worksheets/sheet{i}.xml", f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <sheetViews>
    <sheetView tabSelected="{1 if i == 1 else 0}" workbookViewId="0">
      <pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/>
    </sheetView>
  </sheetViews>
  <cols>
{chr(10).join(col_xmls)}
  </cols>
  <sheetData>
{chr(10).join(row_xmls)}
  </sheetData>
  <autoFilter ref="A1:{last_col}{n_rows}"/>
</worksheet>""")

sheets_to_write = [
    ("Summary_All_21", summary_headers, summary_rows, summary_styles, summary_col_types),
    *[(name, var_headers, comp_data[name], comp_styles[name], var_col_types) for name, _, _ in comparisons],
    ("Aneuploidy_21_Strains", aneu_headers, aneu_rows, aneu_styles, aneu_col_types),
    ("Genotype_21_Strains", ko_headers, ko_rows, ko_styles, ko_col_types),
]

write_pro_xlsx("results/yeast_mutations_all_21strains.xlsx", sheets_to_write)
with open("results/all_21strains_aneuploidy.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(aneu_headers)
    w.writerows(aneu_rows)
with open("results/all_21strains_genotype_verification.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(ko_headers)
    w.writerows(ko_rows)
print("已重新產出大小寫全統一版 yeast_mutations_all_21strains.xlsx")
