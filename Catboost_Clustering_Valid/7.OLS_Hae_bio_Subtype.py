import pandas as pd
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
from SUtils import *

MDD_Cluster_df = load_final_cluster('Hae_Bio_0.0', 2)
HC_catboost_Cluster_df = pd.read_csv(multiview_result_path + "{}/{}_test_eval.csv".format('Final_cluster1_vs_2', 'Hae_Bio'))
HC_catboost_Cluster_df.rename(columns={'pred_label': 'final_cluster'}, inplace=True)
HC_catboost_Cluster_df['final_cluster'] = HC_catboost_Cluster_df['final_cluster'].replace({1: 1, 0: 2})

df_cluster = pd.concat([HC_catboost_Cluster_df[['eid', 'final_cluster']], MDD_Cluster_df[['eid', 'final_cluster']]])
print(df_cluster.groupby('final_cluster').size())

df = pd.read_csv(data_path+'Diag-0.0.csv', usecols=['eid', 'MDD', 'Age', 'Sex_cate', 'chronic_num']+ Hae_Bio)
print(df.groupby('MDD').size())
df = pd.merge(df, df_cluster, on=['eid'], how='inner')


all_results = []

for cl in [1, 2]:
    df_sub = df[df['final_cluster'] == cl].copy()
    print(f"\n===== Cluster {cl} (n = {len(df_sub)}) =====")

    rows = []
    for col in Hae_Bio:
        model_str = f'Q("{col}") ~ C(MDD) + Age + C(Sex_cate) + chronic_num'
        try:
            model = smf.ols(model_str, data=df_sub).fit(cov_type="HC3")
        except Exception as e:
            print(f"[skip] {col}: {e}")
            continue

        # 提取 MDD 项（C(MDD)[T.1]）
        mdd_key = 'C(MDD)[T.1]'
        if mdd_key not in model.params.index:
            print(f"[skip] {col}: no MDD term")
            continue

        coef = model.params[mdd_key]
        se   = model.bse[mdd_key]
        p    = model.pvalues[mdd_key]
        ci   = model.conf_int().loc[mdd_key]

        rows.append({
            'Cluster':   cl,
            'Feature':   col,
            'Beta': coef,
            'SE':        se,
            '95% CI Lower': ci[0],
            '95% CI Upper': ci[1],
            'P value':   p,
            'FDR q': np.nan
        })

    res = pd.DataFrame(rows)

    # ---- FDR (BH) 校正 ----
    if len(res) > 0:
        res['FDR q'] = multipletests(res['P value'].values, method='fdr_bh')[1]
        res['Sig_P']   = res['P value'].apply(
            lambda x: '***' if x < 1e-3 else ('**' if x < 1e-2 else ('*' if x < 0.05 else '')))
        res['Sig_FDR'] = res['FDR q'].apply(
            lambda x: '***' if x < 1e-3 else ('**' if x < 1e-2 else ('*' if x < 0.05 else '')))

    all_results.append(res)

# ---------- 4. 合并结果并保存 ----------
result_df = pd.concat(all_results, ignore_index=True)

# 数值保留小数
num_cols = ['Beta', 'SE', '95% CI Lower', '95% CI Upper']
result_df[num_cols] = result_df[num_cols].round(4)
print(result_df.to_string(index=False))

# 保存 xlsx（两 sheet：合并表 + 分 cluster 表）
out_file = result_path + 'OLS_MDD_Catboost_HC_cluster1_vs_2_result.xlsx'
with pd.ExcelWriter(out_file, engine='openpyxl') as writer:
    # result_df.to_excel(writer, sheet_name='All', index=False)
    result_df[result_df['Cluster'] == 1].to_excel(writer, sheet_name='Cluster1', index=False)
    result_df[result_df['Cluster'] == 2].to_excel(writer, sheet_name='Cluster2', index=False)

print(f"\n✅ 结果已保存: {out_file}")
