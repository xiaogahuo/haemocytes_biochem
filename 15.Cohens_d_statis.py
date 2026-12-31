import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from SUtils import *


diag_file = os.path.join(data_path, "Diag_MDD-0.0.csv")
output_png = os.path.join(result_path, "Cohen's_d.png")
output_xlsx = os.path.join(result_path, "Cohen's_d.xlsx")
df = pd.read_csv(diag_file, usecols=['eid'] + Hae_Bio)

main_clust = load_final_cluster('Hae_Bio_0.0', 2)
main_clust = main_clust.rename(columns={"final_cluster": "cluster_main"})

ols_clust = load_final_cluster('Hae_Bio_0.0_OLS_res', 2)
ols_clust = ols_clust.rename(columns={"final_cluster": "cluster_ols"})

merged = reduce(lambda left, right: pd.merge(left, right, on=['eid'], how='inner'), [df, main_clust, ols_clust])

print("merged n =", len(merged))
print("main cluster counts:\n", merged['cluster_main'].value_counts().sort_index())
print("OLS cluster counts:\n", merged['cluster_ols'].value_counts().sort_index())

# =========================
# 4. Cohen's d 计算函数
# =========================
def cohen_d_one(data, col, label_col, pos_label, neg_label):
    """
    计算 pos_label - neg_label 的 Cohen's d。
    d = (mean_pos - mean_neg) / pooled_sd
    """
    x_pos = pd.to_numeric(
        data.loc[data[label_col] == pos_label, col], errors='coerce'
    ).dropna()
    x_neg = pd.to_numeric(
        data.loc[data[label_col] == neg_label, col], errors='coerce'
    ).dropna()

    n_pos, n_neg = len(x_pos), len(x_neg)

    if n_pos < 2 or n_neg < 2:
        return dict(
            n_pos=n_pos, n_neg=n_neg,
            mean_pos=np.nan, mean_neg=np.nan,
            sd_pos=np.nan, sd_neg=np.nan,
            d=np.nan
        )

    mean_pos = x_pos.mean()
    mean_neg = x_neg.mean()
    sd_pos = x_pos.std(ddof=1)
    sd_neg = x_neg.std(ddof=1)

    pooled_sd = np.sqrt(
        ((n_pos - 1) * sd_pos ** 2 + (n_neg - 1) * sd_neg ** 2)
        / (n_pos + n_neg - 2)
    )

    d = (mean_pos - mean_neg) / pooled_sd if pooled_sd > 0 else np.nan

    return dict(
        n_pos=n_pos, n_neg=n_neg,
        mean_pos=mean_pos, mean_neg=mean_neg,
        sd_pos=sd_pos, sd_neg=sd_neg,
        d=d
    )


rows = []

for col in Hae_Bio:
    # 原始聚类方向：raw Cluster 1 - raw Cluster 2
    r = cohen_d_one(merged, col, 'cluster_main', 1, 2)

    # OLS 校正后方向：OLS Cluster 2 - OLS Cluster 1
    o = cohen_d_one(merged, col, 'cluster_ols', 2, 1)

    rows.append({
        'indicator': col,

        'raw_n_C1': r['n_pos'],
        'raw_n_C2': r['n_neg'],
        'raw_mean_C1': r['mean_pos'],
        'raw_mean_C2': r['mean_neg'],
        'raw_sd_C1': r['sd_pos'],
        'raw_sd_C2': r['sd_neg'],
        'raw_cohen_d_C1_minus_C2': r['d'],

        'ols_n_C2': o['n_pos'],
        'ols_n_C1': o['n_neg'],
        'ols_mean_C2': o['mean_pos'],
        'ols_mean_C1': o['mean_neg'],
        'ols_sd_C2': o['sd_pos'],
        'ols_sd_C1': o['sd_neg'],
        'ols_cohen_d_C2_minus_C1': o['d'],
    })

detail = pd.DataFrame(rows)

# =========================
# 5. 相关性及方向一致率
# =========================
valid = detail[
    ['indicator', 'raw_cohen_d_C1_minus_C2', 'ols_cohen_d_C2_minus_C1']
].dropna().copy()

pearson_r, pearson_p = stats.pearsonr(
    valid['raw_cohen_d_C1_minus_C2'],
    valid['ols_cohen_d_C2_minus_C1']
)
spearman_rho, spearman_p = stats.spearmanr(
    valid['raw_cohen_d_C1_minus_C2'],
    valid['ols_cohen_d_C2_minus_C1']
)

same_sign = (
    np.sign(valid['raw_cohen_d_C1_minus_C2']) ==
    np.sign(valid['ols_cohen_d_C2_minus_C1'])
)
direction_consistency_rate = same_sign.mean()
n_direction_consistent = int(same_sign.sum())

summary = pd.DataFrame([{
    'n_common_eid': len(merged),
    'n_raw_C1': int((merged['cluster_main'] == 1).sum()),
    'n_raw_C2': int((merged['cluster_main'] == 2).sum()),
    'n_ols_C1': int((merged['cluster_ols'] == 1).sum()),
    'n_ols_C2': int((merged['cluster_ols'] == 2).sum()),
    'n_indicators': len(Hae_Bio),
    'n_valid_effect_sizes': len(valid),
    'raw_direction': 'raw Cluster 1 - raw Cluster 2',
    'ols_direction': 'OLS Cluster 2 - OLS Cluster 1',
    'pearson_r': pearson_r,
    'pearson_p': pearson_p,
    'spearman_rho': spearman_rho,
    'spearman_p': spearman_p,
    'n_direction_consistent': n_direction_consistent,
    'direction_consistency_rate': direction_consistency_rate,
    'direction_consistency_percent': direction_consistency_rate * 100
}])

print(summary.T)

# =========================
# 6. 保存 Excel
# =========================
xlsx_path = os.path.join(
    result_path,
    "cohen_d_effect_details_and_consistency_summary.xlsx"
)

with pd.ExcelWriter(xlsx_path, engine='openpyxl') as writer:
    detail.to_excel(writer, sheet_name='effect_size_details', index=False)
    summary.to_excel(writer, sheet_name='consistency_summary', index=False)


# =========================
# 7. 绘制散点图（按指标类别着色 + 重点指标标注）
# =========================
# 需要标注且点大一号的指标
annotate_indicators = [
    'TRIG', 'WBC', 'CRP', 'HDL', 'RBC', 'HGB',
    'HCT', 'HLRc', 'UA', 'TEST', 'LDL', 'CHOL'
]
print(valid.head())
# 保证 valid 中带 indicator 列
plot_df = valid.copy()
plot_df['is_haemocyte'] = plot_df['indicator'].isin(Haemocytes)
plot_df['is_biochem'] = plot_df['indicator'].isin(Biochem)

haem = plot_df[plot_df['is_haemocyte']]
bio = plot_df[plot_df['is_biochem']]
annot = plot_df[plot_df['indicator'].isin(annotate_indicators)]

x_all = plot_df['raw_cohen_d_C1_minus_C2'].values
y_all = plot_df['ols_cohen_d_C2_minus_C1'].values

fig, ax = plt.subplots(figsize=(7, 7))

# 血常规：蓝色
ax.scatter(
    haem['raw_cohen_d_C1_minus_C2'],
    haem['ols_cohen_d_C2_minus_C1'],
    s=28, alpha=0.85, edgecolors='none',
    color='tab:blue', label=f'Haemocytes (n={len(haem)})'
)

# 血生化：橙色
ax.scatter(
    bio['raw_cohen_d_C1_minus_C2'],
    bio['ols_cohen_d_C2_minus_C1'],
    s=28, alpha=0.85, edgecolors='none',
    color='tab:orange', label=f'Biochem (n={len(bio)})'
)

# 重点指标：大一号 + 标注
ax.scatter(
    annot['raw_cohen_d_C1_minus_C2'],
    annot['ols_cohen_d_C2_minus_C1'],
    s=70, alpha=0.95,
    facecolors='none', edgecolors='black', linewidths=1.0,
    label='Annotated indicators'
)

for _, row in annot.iterrows():
    ax.annotate(
        row['indicator'],
        xy=(row['raw_cohen_d_C1_minus_C2'], row['ols_cohen_d_C2_minus_C1']),
        xytext=(4, 4), textcoords='offset points',
        fontsize=8, fontweight='bold'
    )

# 坐标范围
lo = min(x_all.min(), y_all.min())
hi = max(x_all.max(), y_all.max())
pad = (hi - lo) * 0.05 if hi > lo else 0.1
lo -= pad
hi += pad

# y=x 参考线
ax.plot([lo, hi], [lo, hi], 'k--', lw=1, label='y = x')
ax.axhline(0, color='gray', lw=0.5)
ax.axvline(0, color='gray', lw=0.5)
ax.set_xlim(lo, hi)
ax.set_ylim(lo, hi)

ax.set_xlabel("Cohen's d (original clustering)")
ax.set_ylabel("Cohen's d (age- and sex-adjusted clustering)")
ax.set_title("Concordance of biomarker effect sizes before and after age and sex adjustment")

ax.text(
    0.05, 0.95,
    f"Pearson r = {pearson_r:.3f}\n"
    f"Spearman ρ = {spearman_rho:.3f}\n"
    f"Direction consistency = {direction_consistency_rate * 100:.1f}%",
    transform=ax.transAxes,
    va='top',
    fontsize=9
)

ax.legend(loc='lower right')
plt.tight_layout()

png_path = os.path.join(result_path, "cohen_d_concordance_scatter.png")
plt.savefig(png_path, dpi=300)
plt.close()

print("Saved Excel:", xlsx_path)
print("Saved PNG:", png_path)