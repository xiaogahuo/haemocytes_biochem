
from SUtils import *
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, confusion_matrix

HC_Cluster_df = load_final_cluster('Hae_Bio_NC_0.0', 2)
print(HC_Cluster_df.groupby('final_cluster').size())
print(HC_Cluster_df.head(100))
HC_catboost_Cluster_df = pd.read_csv(multiview_result_path + "{}/{}_test_eval.csv".format('Final_cluster1_vs_2', 'Hae_Bio'))
HC_catboost_Cluster_df.rename(columns={'pred_label': 'final_cluster'}, inplace=True)
HC_catboost_Cluster_df['final_cluster'] = HC_catboost_Cluster_df['final_cluster'].replace({1: 1, 0: 2})
print(HC_catboost_Cluster_df.groupby('final_cluster').size())
print(HC_catboost_Cluster_df.head(100))

y_hc = HC_Cluster_df['final_cluster'].values
y_cb = HC_catboost_Cluster_df['final_cluster'].values

ari = adjusted_rand_score(y_hc, y_cb)
nmi = normalized_mutual_info_score(y_hc, y_cb)

labels = [1, 2]
cm = confusion_matrix(y_hc, y_cb, labels=labels)

perm_candidates = {
    'identity (CB 1->1, 2->2)': {1: 1, 2: 2},
    'swap     (CB 1->2, 2->1)': {1: 2, 2: 1},
}

best_perm_name = None
best_correct = -1
best_cm_aligned = None
perm_results = {}

for name, mapping in perm_candidates.items():
    # Realign CatBoost labels to HC label space under this permutation
    y_cb_aligned = np.array([mapping[v] for v in y_cb])
    cm_aligned = confusion_matrix(y_hc, y_cb_aligned, labels=labels)
    # Diagonal sum = number of "matched" samples
    correct = int(np.trace(cm_aligned))
    acc = correct / len(y_hc)
    perm_results[name] = {
        'mapping': mapping,
        'cm_aligned': cm_aligned,
        'correct': correct,
        'accuracy': acc,
    }
    if correct > best_correct:
        best_correct = correct
        best_perm_name = name
        best_cm_aligned = cm_aligned

best = perm_results[best_perm_name]
print(f"ARI = {ari:.6f}")
print(f"NMI = {nmi:.6f}")
print(f"Best permutation: {best_perm_name}")
print(f"Best accuracy (matched / total) = {best['correct']} / {len(y_hc)} = {best['accuracy']:.6f}")
print("Confusion matrix under best permutation (rows = HC, cols = CB aligned to HC):")
print(pd.DataFrame(best_cm_aligned, index=['HC_1', 'HC_2'], columns=['CB_aligned_1', 'CB_aligned_2']))

# Also report the raw (identity-aligned) confusion matrix for transparency
print("Raw confusion matrix (rows = HC, cols = CB original labels):")
print(pd.DataFrame(cm, index=['HC_1', 'HC_2'], columns=['CB_1', 'CB_2']))

# ---------- 5. Build tidy mapping / agreement table ----------
# For each HC label, report the best-matching CatBoost label and the count
row_sums = cm.sum(axis=1)
best_match = {}
for i, hc_lab in enumerate(labels):
    j = int(np.argmax(cm[i]))
    best_match[hc_lab] = {
        'HC_label': hc_lab,
        'best_CB_label': labels[j],
        'matched': int(cm[i, j]),
        'HC_total': int(row_sums[i]),
        'match_rate': cm[i, j] / row_sums[i] if row_sums[i] > 0 else np.nan,
    }
mapping_df = pd.DataFrame(list(best_match.values()))

# ---------- 6. Save to xlsx ----------
out_path = result_path + "HC_clusters_vs_HC_catboost_clusters_agreement.xlsx"

metrics_df = pd.DataFrame({
    'Metric': ['ARI', 'NMI',
               'Best_permutation', 'Matched_samples', 'Best_accuracy'],
    'Value':  [ari, nmi,
               best_perm_name, best['correct'], best['accuracy']]
})

cm_raw_df = pd.DataFrame(cm, index=['HC_1', 'HC_2'], columns=['CB_1', 'CB_2'])
cm_aligned_df = pd.DataFrame(best_cm_aligned,
                             index=['HC_1', 'HC_2'],
                             columns=['CB_aligned_1', 'CB_aligned_2'])

# Per-permutation comparison sheet
perm_rows = []
for name, res in perm_results.items():
    perm_rows.append({
        'permutation': name,
        'CB_1 ->': res['mapping'][1],
        'CB_2 ->': res['mapping'][2],
        'matched_samples': res['correct'],
        'accuracy': res['accuracy'],
    })
perm_df = pd.DataFrame(perm_rows)

with pd.ExcelWriter(out_path) as writer:
    metrics_df.to_excel(writer, sheet_name='Metrics', index=False)
    cm_raw_df.to_excel(writer, sheet_name='ConfusionMatrix_raw')
    cm_aligned_df.to_excel(writer, sheet_name='ConfusionMatrix_best_perm')
    perm_df.to_excel(writer, sheet_name='Permutation_Comparison', index=False)
    mapping_df.to_excel(writer, sheet_name='BestMatch_per_HC_label', index=False)

print(f"Saved to: {out_path}")
print(mapping_df)

