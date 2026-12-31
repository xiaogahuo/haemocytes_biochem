# -*- coding: utf-8 -*-
"""
15.Seed_Stability_Summary.py
基于 50 个 seed 的聚类结果（Get_cluster_results_seed1_50.m 生成），
统计相对主结果的 ARI、Jaccard、个体 Jaccard 稳定性，
并导出 50 行 Seed 汇总（Seed、ARI、Jaccard、SMD样本量、ESD样本量）。
输出 Excel 三个 sheet：Stability / Individual_stability / Seed_summary。
"""
import numpy as np
import pandas as pd
from SUtils import multiview_result_path

# ---------------- 路径配置 ----------------
RESULT_DIR = multiview_result_path   # 服务器路径
# 若已把 50 个 CSV 下载到本地，改成下面这行：


DATA_NAME = "Hae_Bio_0.0"
MAIN_CSV = f"{RESULT_DIR}{DATA_NAME}_Subtype_2_anchor_2_beta_0.2500_lambda_0.0010_results.csv"
SEED_CSV = f"{RESULT_DIR}{DATA_NAME}_Subtype_2_seed_{{s}}_anchor_2_beta_0.2500_lambda_0.0010_results.csv"
OUT_XLSX = f"{RESULT_DIR}{DATA_NAME}_seed1-50_stability_summary.xlsx"

SEEDS = range(1, 51)   # seed 1-50


# ---------------- 指标函数 ----------------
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

    sum_comb = np.sum(comb2(contingency))          # Σ C(n_ij, 2)
    sum_rows = np.sum(comb2(contingency.sum(axis=1)))  # Σ C(a_i, 2)
    sum_cols = np.sum(comb2(contingency.sum(axis=0)))  # Σ C(b_j, 2)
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
def main():
    # 1) 读主结果（ESD=1, SMD=2）
    df_main = pd.read_csv(MAIN_CSV)
    df_main = df_main.drop_duplicates('eid').set_index('eid')
    label_ref = df_main['final_cluster'].to_numpy()
    eids = df_main.index.to_numpy()
    n = len(eids)

    # 2) 逐 seed 计算
    rows = []
    ind_sum = np.zeros(n)
    ind_cnt = np.zeros(n)

    for s in SEEDS:
        df_s = pd.read_csv(SEED_CSV.format(s=s)).drop_duplicates('eid').set_index('eid')
        lab = df_s.loc[eids, 'final_cluster'].to_numpy()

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

    # 3) 汇总
    df_seed = pd.DataFrame(rows, columns=['Seed', 'ARI', 'Jaccard', 'SMD_count', 'ESD_count'])
    individual = ind_sum / np.where(ind_cnt > 0, ind_cnt, np.nan)

    summary = {
        'n_seed': len(SEEDS),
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
        'method': 'multiview_NMF',
        'ID': eids,
        'orig_label': label_ref - 1,     # 1/2 -> 0/1
        'individual_stability': individual,
    })

    # 4) 写 Excel（三个 sheet）
    with pd.ExcelWriter(OUT_XLSX) as writer:
        df_stab.to_excel(writer, sheet_name='Stability', index=False)
        df_ind.to_excel(writer, sheet_name='Individual_stability', index=False)
        df_seed.to_excel(writer, sheet_name='Seed_summary', index=False)

    # 5) seed=12 复现检查
    df12 = pd.read_csv(SEED_CSV.format(s=12)).drop_duplicates('eid').set_index('eid')
    lab12 = df12.loc[eids, 'final_cluster'].to_numpy()
    direct = int(np.sum(lab12 == label_ref))
    swap = int(np.sum((3 - lab12) == label_ref))
    if direct == n:
        print(f"✅ seed=12 完全复现主结果（无需交换标签，{direct}/{n}）")
    elif swap == n:
        print(f"✅ seed=12 复现主结果（仅 1/2 标签相反，{swap}/{n}）")
    else:
        print(f"❌ seed=12 未复现，{n - max(direct, swap)} 个样本不同")

    print(f"已输出：{OUT_XLSX}")
    print(summary)


if __name__ == '__main__':
    main()
