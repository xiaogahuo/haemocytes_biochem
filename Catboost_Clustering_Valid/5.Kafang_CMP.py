from SUtils import *

MDD_Cluster_df = load_final_cluster('Hae_Bio_0.0', 2)
HC_catboost_Cluster_df = pd.read_csv(multiview_result_path + "{}/{}_test_eval.csv".format('Final_cluster1_vs_2', 'Hae_Bio'))
HC_catboost_Cluster_df['pred_label'] = HC_catboost_Cluster_df['pred_label'].replace({1: 1, 0: 2})

MDD_labels = MDD_Cluster_df['final_cluster'].astype(int)
HC_labels  = HC_catboost_Cluster_df['pred_label'].astype(int)

kf_data = pd.DataFrame(
    {
        'cluster1': [(MDD_labels == 1).sum(), (HC_labels == 1).sum()],
        'cluster2': [(MDD_labels == 2).sum(), (HC_labels == 2).sum()],
    },
    index=['MDD', 'HC'],
)
print("Contingency table:\n", kf_data)


statistic, pvalue, dof, expected_freq = chi2_contingency(kf_data)
print("\nchi2 statistic={:.4f}, pvalue={:.4g}, dof={}".format(statistic, pvalue, dof))
print("Expected freq:\n", expected_freq)


# ---------- 5. 结果写入日志 ----------
# 'chi2_MDD_vs_HC.txt'
