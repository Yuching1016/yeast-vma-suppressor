import csv
import os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment

files = [
    "VMA4_S1_vs_VMA4_DEL",
    "VMA6_S3_vs_VMA6_DEL",
    "VMA4_DEL_vs_WT",
    "VMA4_S1_vs_WT",
    "VMA6_DEL_vs_WT",
    "VMA6_S3_vs_WT",
]

wb = Workbook()
summary = wb.active
summary.title = "Summary"
summary.append(["Comparison", "Total_Variants", "HIGH", "MODERATE", "Genotype_1_1"])

header_fill = PatternFill("solid", fgColor="1F4E78")
header_font = Font(bold=True, color="FFFFFF")
high_fill = PatternFill("solid", fgColor="FFC7CE")
mod_fill = PatternFill("solid", fgColor="FFEB9C")

for cell in summary[1]:
    cell.fill = header_fill
    cell.font = header_font

impact_rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}

for name in files:
    path = f"results/{name}.tsv"
    if not os.path.exists(path):
        continue

    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))

    header = rows[0]
    data = rows[1:]

    imp_idx = header.index("Impact") if "Impact" in header else -1
    gt_idx = header.index("Genotype") if "Genotype" in header else -1

    data.sort(key=lambda r: (
        impact_rank.get(r[imp_idx], 9) if imp_idx >= 0 and len(r) > imp_idx else 9,
        0 if (gt_idx >= 0 and len(r) > gt_idx and r[gt_idx] == "1/1") else 1,
    ))

    ws = wb.create_sheet(title=name)
    ws.append(header)
    for cell in ws[1]:
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center")

    high_cnt = mod_cnt = hom_cnt = 0
    for r in data:
        parsed = []
        for i, val in enumerate(r):
            col_name = header[i] if i < len(header) else ""
            if col_name in ("Pos", "Depth"):
                try:
                    val = int(val)
                except ValueError:
                    pass
            elif col_name == "Qual":
                try:
                    val = round(float(val), 1)
                except ValueError:
                    pass
            parsed.append(val)
        ws.append(parsed)

        imp = r[imp_idx] if imp_idx >= 0 and len(r) > imp_idx else ""
        gt = r[gt_idx] if gt_idx >= 0 and len(r) > gt_idx else ""
        if imp == "HIGH":
            high_cnt += 1
            for cell in ws[ws.max_row]:
                cell.fill = high_fill
        elif imp == "MODERATE":
            mod_cnt += 1
            for cell in ws[ws.max_row]:
                cell.fill = mod_fill
        if gt == "1/1":
            hom_cnt += 1

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions

    for col in ws.columns:
        max_len = max(len(str(c.value or "")) for c in col)
        ws.column_dimensions[col[0].column_letter].width = min(max_len + 3, 40)

    summary.append([name, len(data), high_cnt, mod_cnt, hom_cnt])

summary.freeze_panes = "A2"
for col in summary.columns:
    max_len = max(len(str(c.value or "")) for c in col)
    summary.column_dimensions[col[0].column_letter].width = max_len + 4

out_file = "results/yeast_mutations_all.xlsx"
wb.save(out_file)
print("完成！已產生:", out_file)
