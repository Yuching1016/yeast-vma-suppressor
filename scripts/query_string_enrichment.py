import os, urllib.parse, urllib.request

OUT_RES = "/mnt/c/Users/admin/OneDrive/桌面/北醫/實驗室/大四上/NGS/github_upload/results"
OUT_FIG = "/mnt/c/Users/admin/OneDrive/桌面/北醫/實驗室/大四上/NGS/github_upload/figures"
os.makedirs(OUT_RES, exist_ok=True)
os.makedirs(OUT_FIG, exist_ok=True)

genes = [
    "VMA2", "VMA4", "VMA5", "VMA6", "VMA11", "VMA22",
    "ROX1", "PKH2", "RAV1", "WHI2", "APL5", "CBP1", "BUD27",
    "FET4", "STV1", "YAP1"
]
identifiers = "%0d".join(genes)
species = 4932  # Saccharomyces cerevisiae S288C

# 1. 下載 STRING 交互作用分數表 (TSV)
net_url = (
    f"https://string-db.org/api/tsv/network?"
    f"identifiers={identifiers}&species={species}&required_score=400&caller_identity=yeast_vma_wgs"
)
urllib.request.urlretrieve(net_url, os.path.join(OUT_RES, "string_interactions.tsv"))

# 2. 下載 STRING GO / KEGG / UniProt 功能富集分析表 (TSV)
enr_url = (
    f"https://string-db.org/api/tsv/enrichment?"
    f"identifiers={identifiers}&species={species}&caller_identity=yeast_vma_wgs"
)
urllib.request.urlretrieve(enr_url, os.path.join(OUT_RES, "string_functional_enrichment.tsv"))

# 3. 下載官方高解析度 STRING 蛋白質交互作用網路圖 (PNG)
img_url = (
    f"https://string-db.org/api/highres_image/network?"
    f"identifiers={identifiers}&species={species}&required_score=400&network_flavor=evidence&caller_identity=yeast_vma_wgs"
)
urllib.request.urlretrieve(img_url, os.path.join(OUT_FIG, "string_official_network.png"))

print("完成！已從 STRING-db 下載：")
print("  1. results/string_interactions.tsv")
print("  2. results/string_functional_enrichment.tsv")
print("  3. figures/string_official_network.png")
