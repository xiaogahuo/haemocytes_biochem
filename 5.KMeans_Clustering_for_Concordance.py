from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from SUtils import *


def perform_clustering():
    # ---------- 读取数据 ----------
    df_MDD = pd.read_csv(
        data_path + "Diag_MDD-0.0.csv",
        usecols=Hae_Bio + ['eid'],
        low_memory=False
    )

    # ---------- 提取特征 ----------
    X = df_MDD[Hae_Bio].apply(pd.to_numeric, errors='coerce')

    # ---------- 标准化（KMeans） ----------
    X_scaled = StandardScaler().fit_transform(X.values)

    # ---------- KMeans 聚类，k=2，50 轮不同随机种子 ----------
    n_clusters = 2
    seeds = list(range(1, 51))

    # 构建结果表：eid + 每轮 cluster
    result_df = pd.DataFrame({"eid": df_MDD["eid"].values})

    for seed in seeds:
        kmeans = KMeans(
            n_clusters=n_clusters,
            random_state=seed,
            n_init="auto",
        ).fit(X_scaled)
        col_name = f"seed{seed}"
        result_df[col_name] = kmeans.labels_
        sizes = pd.Series(kmeans.labels_).value_counts().sort_index().to_dict()
        print(f"seed {seed} cluster size: {sizes}")

    # ---------- 保存结果 ----------
    os.makedirs(multiview_result_path, exist_ok=True)

    out_path = os.path.join(multiview_result_path, "kmeans_Subtype_2.xlsx")

    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        for seed in seeds:
            col_name = f"seed{seed}"
            sheet_df = result_df[["eid", col_name]].rename(
                columns={col_name: "final_cluster"}
            )
            sheet_df.to_excel(writer, sheet_name=f"seed{seed}", index=False)

    print("Saved to:", out_path)


def comb2(x):
    return x * (x - 1) / 2.0


def adjusted_rand_index(l1, l2):
    """调整兰德指数（标签置换不变）"""
    l1 = np.asarray(l1).astype(int)
    l2 = np.asarray(l2).astype(int)
    n = len(l1)
    classes1 = np.unique(l1)
    classes2 = np.unique(l2)
    contingency = np.zeros((len(classes1), len(classes2)))
    for i, c1 in enumerate(classes1):
        for j, c2 in enumerate(classes2):
            contingency[i, j] = np.sum((l1 == c1) & (l2 == c2))

    sum_comb = np.sum(comb2(contingency))
    sum_rows = np.sum(comb2(contingency.sum(axis=1)))
    sum_cols = np.sum(comb2(contingency.sum(axis=0)))
    comb_n = comb2(n)
    expected = sum_rows * sum_cols / comb_n
    max_index = 0.5 * (sum_rows + sum_cols)
    if max_index == expected:
        return 0.0
    return (sum_comb - expected) / (max_index - expected)


def align_labels(ref, lab):
    """把 lab 的 1/2 标签对齐到 ref（k=2 时比较是否交换 1<->2）"""
    ref = np.asarray(ref).astype(int)
    lab = np.asarray(lab).astype(int)
    direct = np.sum(lab == ref)
    swap = np.sum((3 - lab) == ref)
    if swap > direct:
        lab = 3 - lab
    return lab


def partition_jaccard(ref, lab_aligned):
    """分区级 Jaccard：各簇 Jaccard 的均值"""
    jc = []
    for c in [1, 2]:
        rc = (ref == c)
        bc = (lab_aligned == c)
        inter = np.sum(rc & bc)
        union = np.sum(rc | bc)
        jc.append(inter / union if union > 0 else np.nan)
    return float(np.nanmean(jc))


# ---------------- 主流程 ----------------
def perform_concordance():
    # 1) 读主结果（ESD=1, SMD=2）
    df_main = load_final_cluster('Hae_Bio_0.0', 2)
    df_main = df_main.drop_duplicates('eid').set_index('eid')
    label_ref = df_main['final_cluster'].to_numpy().astype(int)
    eids = df_main.index.to_numpy()
    n = len(eids)

    # 2) 一次性读入 kmeans_Subtype_2.xlsx 的所有 sheet
    KMEANS_XLSX = os.path.join(multiview_result_path, "kmeans_Subtype_2.xlsx")
    print(f"读取 kmeans 结果：{KMEANS_XLSX}")
    sheets = pd.read_excel(KMEANS_XLSX, sheet_name=None)  # dict: sheet_name -> DataFrame

    # 3) 逐 seed 计算
    rows = []
    ind_sum = np.zeros(n)
    ind_cnt = np.zeros(n)

    for s in range(1, 51):
        sheet_name = f"seed{s}"
        if sheet_name not in sheets:
            print(f"⚠️ 缺少 sheet: {sheet_name}，跳过")
            continue

        df_s = sheets[sheet_name].drop_duplicates('eid').set_index('eid')

        # kmeans 标签是 0/1 -> 转为 1/2，与主结果编码一致
        lab = df_s.loc[eids, 'final_cluster'].to_numpy().astype(int) + 1

        ari = adjusted_rand_index(label_ref, lab)
        lab_a = align_labels(label_ref, lab)
        jac = partition_jaccard(label_ref, lab_a)

        # SMD/ESD 样本量（对齐后：cluster1=ESD, cluster2=SMD）
        esd_count = int(np.sum(lab_a == 1))
        smd_count = int(np.sum(lab_a == 2))

        rows.append([s, ari, jac, smd_count, esd_count])

        # 个体稳定性累加：按 (参考簇, seed 簇) 组合
        for c_ref in [1, 2]:
            ref_mask = (label_ref == c_ref)
            for c_seed in np.unique(lab_a):
                seed_mask = (lab_a == c_seed)
                denom = np.sum(ref_mask | seed_mask)
                if denom == 0:
                    continue
                J = np.sum(ref_mask & seed_mask) / denom
                sub = ref_mask & seed_mask
                ind_sum[sub] += J
                ind_cnt[sub] += 1

    # 4) 汇总
    df_seed = pd.DataFrame(rows, columns=['Seed', 'ARI', 'Jaccard', 'SMD_count', 'ESD_count'])
    individual = ind_sum / np.where(ind_cnt > 0, ind_cnt, np.nan)

    summary = {
        'n_seed': len(df_seed),
        'mean_ARI': float(np.mean(df_seed['ARI'])),
        'std_ARI': float(np.std(df_seed['ARI'])),
        'mean_Jaccard': float(np.mean(df_seed['Jaccard'])),
        'std_Jaccard': float(np.std(df_seed['Jaccard'])),
        'mean_individual_stability': float(np.nanmean(individual)),
        'median_individual_stability': float(np.nanmedian(individual)),
        'min_individual_stability': float(np.nanmin(individual)),
    }
    df_stab = pd.DataFrame([summary])

    df_ind = pd.DataFrame({
        'components': 2,
        'clust_num': 2,
        'group': 'MDD',
        'method': 'kmeans',
        'ID': eids,
        'orig_label': label_ref - 1,     # 1/2 -> 0/1
        'individual_stability': individual,
    })

    # 5) 写 Excel（三个 sheet）
    OUT_XLSX = f"{multiview_result_path}Kmeans_seed1-50_stability_summary.xlsx"
    with pd.ExcelWriter(OUT_XLSX) as writer:
        df_stab.to_excel(writer, sheet_name='Stability', index=False)
        df_ind.to_excel(writer, sheet_name='Individual_stability', index=False)
        df_seed.to_excel(writer, sheet_name='Seed_summary', index=False)


if __name__ == "__main__":
    perform_clustering()
    perform_concordance()
