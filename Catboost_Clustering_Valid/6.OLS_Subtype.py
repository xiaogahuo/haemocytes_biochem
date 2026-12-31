import pandas as pd
import statsmodels.formula.api as smf
from SUtils import *

MDD_Cluster_df = load_final_cluster('Hae_Bio_0.0', 2)
MDD_Cluster_df['final_cluster'] = MDD_Cluster_df['final_cluster'].replace({1: 1, 2: 0})
HC_catboost_Cluster_df = pd.read_csv(multiview_result_path + "{}/{}_test_eval.csv".format('Final_cluster1_vs_2', 'Hae_Bio'))
HC_catboost_Cluster_df.rename(columns={'pred_label': 'final_cluster'}, inplace=True)

df_cluster = pd.concat([HC_catboost_Cluster_df[['eid', 'final_cluster']], MDD_Cluster_df[['eid', 'final_cluster']]])
print(df_cluster.groupby('final_cluster').size())

df = pd.read_csv(data_path+'Diag-0.0.csv', usecols=['eid', 'MDD', 'Age', 'Sex_cate', 'chronic_num'])
print(df.groupby('MDD').size())

df = pd.merge(df, df_cluster, on=['eid'], how='inner')
model_str = 'final_cluster ~ C(MDD) + Age + C(Sex_cate) + chronic_num'
print("smf.logit: " + model_str)
model = smf.logit(model_str, data=df).fit(cov_type="HC3")

# ---- 提取系数、标准误 ----
params = model.params
bse    = model.bse
pvals  = model.pvalues
conf   = model.conf_int()          # DataFrame: col0 = lower, col1 = upper (log-odds scale)

# ---- 计算 OR 及其 95%CI ----
or_      = np.exp(params)
ci_lower = np.exp(conf[0])
ci_upper = np.exp(conf[1])

# ---- 组装结果表 ----
res = pd.DataFrame({
    'Coef (log-odds)': params.round(3),
    'SE':              bse.round(3),
    'OR':              or_.round(3),
    '95% CI Lower':    ci_lower.round(3),
    '95% CI Upper':    ci_upper.round(3),
    'P value':         pvals.apply(lambda x: f'{x:.4f}' if x >= 1e-4 else '<0.0001'),
})

# 可选的显著性标记
def add_star(p):
    if p < 0.001: return '***'
    if p < 0.01:  return '**'
    if p < 0.05:  return '*'
    return ''
res['Sig'] = pvals.apply(add_star)

print(res.to_string())
