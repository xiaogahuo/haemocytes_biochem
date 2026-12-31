from SUtils import *
import os
import numpy as np
import pandas as pd

# ========== 1. 加载与合并数据 ==========
subtype_num = 2
df_Y = load_final_cluster('Hae_Bio_0.0', subtype_num)

df_MDD = pd.read_csv(
    data_path + "Diag_MDD-0.0_Not_Fill_NA.csv",
    usecols=Hae_Bio + ['eid', 'Sex_cate', 'MDD'],
    low_memory=False
)
df_MDD = pd.merge(df_MDD, df_Y, on='eid', how='inner')

df_NC = pd.read_csv(
    data_path + "Diag_NC-0.0_Not_Fill_NA.csv",
    usecols=Hae_Bio + ['eid', 'Sex_cate', 'MDD'],
    low_memory=False
)
df_NC['final_cluster'] = 0

df = pd.concat([df_MDD, df_NC], ignore_index=True)

print("Hae_Bio 列数:", len(Hae_Bio))
print("总样本数:", len(df))
print("Sex_cate 取值:", df['Sex_cate'].value_counts(dropna=False).to_dict())
print("MDD 取值:", df['MDD'].value_counts(dropna=False).to_dict())
print("final_cluster 取值:", df['final_cluster'].value_counts(dropna=False).to_dict())

# ========== 2. 定义子组 ==========
groups = {
    'Total':                        df,
    'HC(MDD=0)':                    df[df['MDD'] == 0],
    'Current depression(MDD=1)':    df[df['MDD'] == 1],
    'Subtype 1':                    df[df['final_cluster'] == 1],
    'Subtype 2':                    df[df['final_cluster'] == 2],
    'Female with depression':       df[(df['MDD'] == 1) & (df['Sex_cate'] == 'L1_Female')],
    'Male with depression':         df[(df['MDD'] == 1) & (df['Sex_cate'] == 'L2_Male')],
    'Female with HC':               df[(df['MDD'] == 0) & (df['Sex_cate'] == 'L1_Female')],
    'Male with HC':                 df[(df['MDD'] == 0) & (df['Sex_cate'] == 'L2_Male')],
}

# 打印各组样本量，便于核对
for name, g in groups.items():
    print(f"{name}: n = {len(g)}")

# ========== 3. 逐列统计各组缺失情况 ==========
rows = []
for col in Hae_Bio:
    row = {'列名': col}
    for gname, gdf in groups.items():
        n_total = len(gdf)
        n_na = int(gdf[col].isna().sum()) if n_total > 0 else 0
        ratio = n_na / n_total if n_total > 0 else np.nan

        row[f'{gname}_Sample']   = n_total
        row[f'{gname}_NA_Sample']   = n_na
        row[f'{gname}_NA_Ratio(%)'] = round(ratio * 100, 4) if n_total > 0 else np.nan

        vals = pd.to_numeric(gdf[col], errors='coerce') if n_total > 0 else pd.Series(dtype=float)
        n_valid = int(vals.notna().sum())
        row[f'{gname}_Mean'] = round(float(vals.mean()), 4)
        row[f'{gname}_SD'] = round(float(vals.std(ddof=1)), 4) if n_valid > 1 else np.nan

    rows.append(row)

stats_df = pd.DataFrame(rows)

# ========== 4. 保存结果 ==========
output_path = os.path.join(result_path, "Diag-0.0_Hae_Bio_NA_Statistics.xlsx")
stats_df.to_excel(output_path, index=False)

print(f"统计结果已保存到: {output_path}")
print(stats_df.to_string(index=False))