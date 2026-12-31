import os
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from SUtils import *


diag_file = os.path.join(data_path, "Diag_MDD-0.0.csv")
output_file = os.path.join(result_path, "Main_VS_OLS_res_Concordance.xlsx")

# ===================== 读取数据 =====================
main_clust = load_final_cluster('Hae_Bio_0.0', 2)
main_clust = main_clust.rename(columns={"final_cluster": "cluster_main"})

ols_clust = load_final_cluster('Hae_Bio_0.0_OLS_res', 2)
ols_clust = ols_clust.rename(columns={"final_cluster": "cluster_ols"})

sex = pd.read_csv(diag_file, usecols=["eid", "Sex_cate"])

df = reduce(lambda left, right: pd.merge(left, right, on=['eid'], how='inner'),
                    [sex, main_clust, ols_clust])

df["cluster_main"] = df["cluster_main"].astype(int)
df["cluster_ols"] = df["cluster_ols"].astype(int)

# 标签对齐：原始 Cluster 1 -> OLS Cluster 2；原始 Cluster 2 -> OLS Cluster 1
df["cluster_ols_aligned"] = df["cluster_ols"].map({1: 2, 2: 1}).astype(int)


female_code, male_code = 'L1_Female', 'L2_Male'
# ===================== 指标计算函数 =====================
def calc_metrics(sub):
    y = sub["cluster_main"].values
    p = sub["cluster_ols_aligned"].values

    ari = adjusted_rand_score(y, p)
    nmi = normalized_mutual_info_score(y, p)
    agreement = np.mean(y == p)

    jaccard = {}
    for k in [1, 2]:
        a = (y == k)
        b = (p == k)
        union = np.logical_or(a, b).sum()
        inter = np.logical_and(a, b).sum()
        jaccard[k] = inter / union if union > 0 else np.nan

    return ari, nmi, agreement, jaccard[1], jaccard[2]

# ===================== 分层计算 =====================
groups = [
    ("Overall", df),
    ("Female", df[df["Sex_cate"] == female_code]),
    ("Male", df[df["Sex_cate"] == male_code]),
]

summary_rows = []
transfer_data = {}

for group_name, sub in groups:
    if len(sub) == 0:
        continue

    ari, nmi, agreement, j1, j2 = calc_metrics(sub)

    summary_rows.append({
        "Group": group_name,
        "N": len(sub),
        "ARI": ari,
        "NMI": nmi,
        "Agreement_rate": agreement,
        "Agreement_percent": agreement * 100,
        # 对齐后亚型1 = 原始Cluster2 对应 OLS Cluster1
        "Jaccard_Subtype1_vs_OLS_2": j1,
        # 对齐后亚型2 = 原始Cluster1 对应 OLS Cluster2
        "Jaccard_Subtype2_vs_OLS_1": j2,
    })

    # 转移矩阵：行=对齐后的原始Cluster，列=OLS Cluster
    counts = pd.crosstab(
        sub["cluster_main"],
        sub["cluster_ols_aligned"]
    ).reindex(index=[1, 2], columns=[1, 2], fill_value=0)

    row_pct = counts.div(
        counts.sum(axis=1).replace(0, np.nan), axis=0
    ) * 100

    transfer_data[group_name] = (counts, row_pct)

summary_df = pd.DataFrame(summary_rows)

# ===================== 输出 Excel =====================
with pd.ExcelWriter(output_file, engine="openpyxl") as writer:
    summary_df.to_excel(writer, sheet_name="Summary", index=False)

    for group_name, (counts, row_pct) in transfer_data.items():
        sheet_name = f"Transfer_{group_name}"

        note = pd.DataFrame({
            "说明": [
                f"{group_name}: 行=Main Cluster，列=aligned OLS Cluster。"
                "标签对应：原始Cluster1↔OLS Cluster2，原始Cluster2↔OLS Cluster1。"
                "因此对角线为一致。"
                "下方先为人数矩阵，再为行百分比矩阵。"
            ]
        })
        note.to_excel(writer, sheet_name=sheet_name, index=False)

        counts.to_excel(writer, sheet_name=sheet_name, startrow=2)
        row_pct.round(2).to_excel(
            writer,
            sheet_name=sheet_name,
            startrow=2 + len(counts) + 3
        )

print("已输出：", output_file)
print("性别编码：Female =", female_code, ", Male =", male_code)
print("匹配样本数：", len(df))