import numpy as np
import pandas as pd
from scipy import stats
import SUtils

# ============================================================
# 路径：请按实际情况修改
# ============================================================
input_path = SUtils.result_path + "Subtype_1VS2_rg_delete_by_block.xlsx"
result_path = SUtils.result_path + "Subtype_1VS2_rg_difference_jackknife_BH.xlsx"

# ============================================================
# paired block jackknife SE
# SE = sqrt((B-1)/B * sum((x_i - mean(x))^2))
# ============================================================
def jackknife_se(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    B = len(x)
    if B <= 1:
        return np.nan
    xbar = np.mean(x)
    return np.sqrt((B - 1) / B * np.sum((x - xbar) ** 2))

# ============================================================
# BH-FDR
# ============================================================
def bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    qvals = np.full(pvals.shape, np.nan, dtype=float)

    mask = np.isfinite(pvals)
    p = pvals[mask]
    m = len(p)
    if m == 0:
        return qvals

    order = np.argsort(p)
    ranked_p = p[order]
    ranks = np.arange(1, m + 1)

    q_ranked = ranked_p * m / ranks
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.minimum(q_ranked, 1.0)

    q = np.empty_like(q_ranked)
    q[order] = q_ranked
    qvals[mask] = q
    return qvals

# ============================================================
# 读取所有 sheet
# ============================================================
sheets = pd.read_excel(input_path, sheet_name=None)

rows = []

for trait, df in sheets.items():
    df = df.copy()
    df.columns = [str(c).strip() for c in df.columns]

    # 点估计：从 LDSC 日志解析的完整样本 Genetic Correlation
    if "Subtype1_rg_full" not in df.columns or "Subtype2_rg_full" not in df.columns:
        print(f"[跳过] {trait}: 缺少完整样本 rg 列（Subtype1_rg_full/Subtype2_rg_full），请先重跑 3.scz_rg_delete_cmp.py")
        continue

    full1 = float(df["Subtype1_rg_full"].iloc[0])
    full2 = float(df["Subtype2_rg_full"].iloc[0])
    delta_rg = float(df["delta_rg_full"].iloc[0])  # = full1 - full2

    # delete 差值 D_i 仍来自 200 个 block，用于 jackknife SE
    rg1 = df["Subtype1_rg"].to_numpy(dtype=float)
    rg2 = df["Subtype2_rg"].to_numpy(dtype=float)
    D = rg1 - rg2

    se1 = jackknife_se(rg1)
    se2 = jackknife_se(rg2)
    se_delta = jackknife_se(D)

    se1 = jackknife_se(rg1)
    se2 = jackknife_se(rg2)
    se_delta = jackknife_se(D)

    if np.isfinite(se_delta) and se_delta > 0:
        Z = delta_rg / se_delta
        P = 2 * stats.norm.sf(np.abs(Z))
    else:
        Z = np.nan
        P = np.nan

    rows.append({
        "Trait": trait,
        "Subtype1 rg": full1,
        "SE1": se1,
        "Subtype2 rg": full2,
        "SE2": se2,
        "Δrg": delta_rg,
        "SEΔ": se_delta,
        "Z": Z,
        "P": P,
    })

# ============================================================
# 汇总、BH-FDR、保存
# ============================================================
out_cols = [
    "Trait",
    "Subtype1 rg",
    "SE1",
    "Subtype2 rg",
    "SE2",
    "Δrg",
    "SEΔ",
    "Z",
    "P",
    "FDR q",
]

result = pd.DataFrame(rows)
result["FDR q"] = bh_fdr(result["P"].to_numpy(dtype=float))
result = result[out_cols]

# 按 P 值排序可选；如希望保持 sheet 顺序，注释掉下面这行
# result = result.sort_values("P", na_position="last").reset_index(drop=True)

result.to_excel(result_path, index=False, engine="openpyxl")

print(f"完成：共输出 {len(result)} 行")
print(f"结果已保存到：{result_path}")
print(result.head())