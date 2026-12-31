import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from SUtils import *


df = pd.read_csv(data_path + "Diag-0.0.csv")
all_cols = df.columns.tolist()
cols = [x for x in all_cols if x not in Hae_Bio]

# ========== 3. 逐个指标拟合 OLS 并提取残差 ==========
res_df = df[cols]

for i, col in enumerate(Hae_Bio, 1):
    sub = df[['eid', col, 'Age', 'Sex_cate']]
    model = smf.ols(f'Q("{col}") ~ Age + C(Sex_cate)', data=sub).fit(cov_type="HC3")

    # model.resid 的 index 与 sub 一致，直接 reindex 回原 df
    resid = pd.Series(model.resid, index=sub.index)
    res_df[col] = resid.reindex(df.index).values

    print(f"[{i:02d}/{len(Hae_Bio)}] {col:<10s} "
          f"n={len(sub):>7d}  R²={model.rsquared:.4f}  "
          f"resid_mean={model.resid.mean():+.4f}")

# ========== 4. 保存 ==========
out_path = data_path + "Diag-0.0_OLS_res.csv"
res_df.to_csv(out_path, index=False)

res_df_MDD = res_df[res_df['MDD'] == MDD]
out_path = data_path + "Diag_MDD-0.0_OLS_res.csv"
res_df_MDD.to_csv(out_path, index=False)

print(f"\n✅ 已保存: {out_path}  shape={res_df.shape}")
print(res_df.head())