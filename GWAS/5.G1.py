# -*- coding: utf-8 -*-
"""
提取并对齐三个分析组（总体、SMD、ESD 对 HC）的 GWAS 结果。
默认只做：
1) 按 rsID 精确查找未按显著性筛选的 GWAS summary / raw logistic 文件；
2) 将效应等位基因对齐到原稿 EA/NEA；
3) 输出 xlsx 到 SUtils.result_path。

直接检验默认关闭：RUN_DIRECT_LOGISTIC=True。
未执行直接检验时，不生成“亚型特异位点”结论。
"""

import os
import glob
import math
import numpy as np
import pandas as pd

from SUtils import result_path, bed_path, exp_name

# =========================
# 可配置区
# =========================
OUT_XLSX = os.path.join(result_path, "G1.xlsx")

# 三个分析组与 GWAS 文件前缀的对应关系。
# 若你的 SMD/ESD 对应文件前缀不同，只改这里。
ANALYSES = {
    "总体": "0_VS_12",
    "SMD": "0_VS_1",
    "ESD": "0_VS_2",
}

# 原稿效应等位基因 EA / 另一等位基因 NEA（斜线前为 EA，斜线后为 NEA）
SITES = {
    "rs199504": {"EA": "C", "NEA": "T"},
    "rs6936540": {"EA": "G", "NEA": "A"},
    "rs442282":  {"EA": "A", "NEA": "C"},
}

# 原始 logistic_results.assoc.logistic3 中列名为 hg18chr/bp；
# 发表前请人工核对参考基因组版本。本列仅记录“按原始报告列示”。
GENOME_BUILD = "GRCh37"

# 直接检验开关：只有获批后才改为 True，并补充个体基因型/协变量路径。
RUN_DIRECT_LOGISTIC = True

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# 直接检验使用的 SNP 和分组
DIRECT_SITES = ["rs199504", "rs6936540"]
DIRECT_GROUPS = {
    "SMD": (ANALYSES["SMD"], 1),
    "ESD": (ANALYSES["ESD"], 0),
}

# 协变量文件列名：fid, eid, Age, genotyping_array + 5 个 PCA
PCA_new_cols = [f"PC{i}" for i in range(1, 6)]


# =========================
# 工具函数
# =========================
def norm_allele(x):
    if pd.isna(x):
        return None
    s = str(x).strip().upper()
    return s if s else None


def comp_allele(a):
    a = norm_allele(a)
    return COMP.get(a, None)


def is_palindromic(a1, a2):
    a1, a2 = norm_allele(a1), norm_allele(a2)
    return {a1, a2} in ({"A", "T"}, {"C", "G"})


def find_col(df, *candidates):
    """大小写不敏感找列名。"""
    cols = list(df.columns)
    lower_map = {str(c).lower(): c for c in cols}
    for cand in candidates:
        if cand in cols:
            return cand
        if str(cand).lower() in lower_map:
            return lower_map[str(cand).lower()]
    raise KeyError(f"未找到列：{candidates}；现有列：{cols}")


def first_exact(df, col, value):
    if df is None or df.empty:
        return None
    s = df[col].astype(str).str.strip()
    sub = df[s == str(value).strip()]
    if sub.empty:
        return None
    return sub.iloc[0]


def load_table(path, sep=r"\s+", **kwargs):
    if not os.path.exists(path):
        print(f"[WARN] 文件不存在：{path}")
        return None
    return pd.read_csv(path, sep=sep, engine="python", **kwargs)


def get_case_control_counts(file_name):
    """
    从 split_cluster 生成的 step2_chr1.fam 读取病例/对照数。
    split_cluster 中：final_cluster=1 为对照，final_cluster=2 为病例。
    """
    fam_path = os.path.join(bed_path, exp_name, file_name, "step2_chr1.fam")
    if not os.path.exists(fam_path):
        return np.nan, np.nan

    df = pd.read_csv(
        fam_path,
        sep=r"\s+",
        header=None,
        names=["fid", "eid", "pid", "mid", "sid", "final_cluster"],
        engine="python",
    )
    n_case = int((df["final_cluster"] == 2).sum())
    n_control = int((df["final_cluster"] == 1).sum())
    return n_case, n_control


def freq_of_allele(allele, frq_a1, frq_a2, maf):
    """
    PLINK .frq 中 MAF 是 A1 的频率。
    不能把 MAF 直接当 EAF；这里根据目标/原始效应等位基因换算。
    """
    allele = norm_allele(allele)
    frq_a1 = norm_allele(frq_a1)
    frq_a2 = norm_allele(frq_a2)

    if allele is None or frq_a1 is None or frq_a2 is None or pd.isna(maf):
        return np.nan

    maf = float(maf)

    # 先精确匹配
    if allele == frq_a1:
        return maf
    if allele == frq_a2:
        return 1.0 - maf

    # 非回文位点才允许按互补链匹配
    if not is_palindromic(frq_a1, frq_a2):
        if comp_allele(allele) == frq_a1:
            return maf
        if comp_allele(allele) == frq_a2:
            return 1.0 - maf

    return np.nan


def align_alleles(raw_a1, raw_a2, target_ea, target_nea):
    """
    返回 (是否对调, 是否互补链翻转, 状态)
    raw_a1 为原始效应等位基因。
    """
    raw_a1 = norm_allele(raw_a1)
    raw_a2 = norm_allele(raw_a2)
    target_ea = norm_allele(target_ea)
    target_nea = norm_allele(target_nea)

    if None in (raw_a1, raw_a2, target_ea, target_nea):
        return None, None, "missing_allele"

    # 精确匹配
    if raw_a1 == target_ea and raw_a2 == target_nea:
        return False, False, "exact"
    if raw_a1 == target_nea and raw_a2 == target_ea:
        return True, False, "swapped"

    # 互补链匹配；回文位点需特别谨慎
    if is_palindromic(raw_a1, raw_a2):
        return None, None, "palindromic_ambiguous"

    c1, c2 = comp_allele(raw_a1), comp_allele(raw_a2)
    if c1 == target_ea and c2 == target_nea:
        return False, True, "complement"
    if c1 == target_nea and c2 == target_ea:
        return True, True, "complement_swapped"

    return None, None, "allele_mismatch"


def safe_float(x):
    try:
        return float(x)
    except Exception:
        return np.nan


# =========================
# 直接检验所需函数
# =========================
def read_fam_file(fam_path):
    """
    读取 PLINK fam：
    columns = fid, eid, pid, mid, sid, final_cluster
    其中 sid 为性别；final_cluster=2 为病例，1 为对照。
    """
    if not os.path.exists(fam_path):
        raise FileNotFoundError(f"fam 文件不存在：{fam_path}")

    df = pd.read_csv(
        fam_path,
        sep=r"\s+",
        header=None,
        names=["fid", "eid", "pid", "mid", "sid", "final_cluster"],
        dtype={"fid": str, "eid": str, "pid": str, "mid": str},
        engine="python",
    )
    df["fid"] = df["fid"].astype(str).str.strip()
    df["eid"] = df["eid"].astype(str).str.strip()
    df["sid"] = pd.to_numeric(df["sid"], errors="coerce")
    df["final_cluster"] = pd.to_numeric(df["final_cluster"], errors="coerce")
    return df


def read_covariates(file_name):
    """
    读取目录下所有 covr_chr*.txt。
    格式：
    fid eid Age genotyping_array PC1 PC2 PC3 PC4 PC5
    """
    cov_dir = os.path.join(bed_path, exp_name, file_name)
    files = sorted(glob.glob(os.path.join(cov_dir, "covr_chr*.txt")))
    if not files:
        raise FileNotFoundError(
            f"未找到协变量文件：{os.path.join(cov_dir, 'covr_chr*.txt')}"
        )

    cols = ["fid", "eid", "Age", "genotyping_array"] + PCA_new_cols
    frames = []

    for f in files:
        df = pd.read_csv(
            f,
            sep=r"\s+",
            header=None,
            names=cols,
            dtype={"fid": str, "eid": str},
            engine="python",
        )
        df["fid"] = df["fid"].astype(str).str.strip()
        df["eid"] = df["eid"].astype(str).str.strip()
        frames.append(df)

    cov = pd.concat(frames, ignore_index=True)
    cov = cov.drop_duplicates(subset=["fid", "eid"], keep="first").copy()

    cov["Age"] = pd.to_numeric(cov["Age"], errors="coerce")
    for c in PCA_new_cols:
        cov[c] = pd.to_numeric(cov[c], errors="coerce")

    return cov


def read_plink_dosage_for_snp(file_name, rsid, target_ea, target_nea):
    """
    在分析组目录下搜索 step2_chr*.bim/bed/fam，
    找到 rsid 后读取 PLINK .bed 中该 SNP 的 A1 剂量，
    再按目标 EA/NEA 对齐为 EA 剂量。

    PLINK .bed 两位编码：
      00 = A1 纯合 -> A1 剂量 2
      01 = 缺失
      10 = 杂合   -> A1 剂量 1
      11 = A2 纯合 -> A1 剂量 0
    """
    group_dir = os.path.join(bed_path, exp_name, file_name)
    bim_files = sorted(glob.glob(os.path.join(group_dir, "*.bim")))
    if not bim_files:
        raise FileNotFoundError(f"未找到 bim 文件：{group_dir}/*.bim")

    for bim_path in bim_files:
        bim = pd.read_csv(
            bim_path,
            sep=r"\s+",
            header=None,
            names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
            dtype={"SNP": str, "A1": str, "A2": str},
            engine="python",
        )
        bim["SNP"] = bim["SNP"].astype(str).str.strip()

        hit = bim[bim["SNP"] == str(rsid).strip()]
        if hit.empty:
            continue

        idx = int(hit.index[0])
        a1 = hit.iloc[0]["A1"]
        a2 = hit.iloc[0]["A2"]

        swapped, strand_flipped, align_status = align_alleles(
            a1, a2, target_ea, target_nea
        )
        if swapped is None:
            raise ValueError(
                f"{file_name} {rsid} 等位基因无法对齐："
                f"bim A1={a1}, A2={a2}; target EA={target_ea}, NEA={target_nea}; "
                f"status={align_status}"
            )

        prefix = bim_path[:-4]
        bed_file = prefix + ".bed"
        fam_file = prefix + ".fam"

        if not os.path.exists(bed_file):
            raise FileNotFoundError(f"bed 文件不存在：{bed_file}")
        if not os.path.exists(fam_file):
            raise FileNotFoundError(f"fam 文件不存在：{fam_file}")

        fam = read_fam_file(fam_file)
        n = len(fam)
        bytes_per_snp = (n + 3) // 4

        with open(bed_file, "rb") as fh:
            magic = fh.read(3)
            if magic != b"\x6c\x1b\x01":
                raise ValueError(
                    f"{bed_file} 不是 SNP-major PLINK bed 文件，magic={magic!r}"
                )
            fh.seek(3 + idx * bytes_per_snp)
            raw = fh.read(bytes_per_snp)

        if len(raw) != bytes_per_snp:
            raise ValueError(
                f"{bed_file} 读取长度不足：期望 {bytes_per_snp}，实际 {len(raw)}"
            )

        dosage_a1 = np.full(n, np.nan, dtype=float)

        for j in range(n):
            byte = raw[j // 4]
            code = (byte >> (2 * (j % 4))) & 3

            if code == 0:
                dosage_a1[j] = 2.0
            elif code == 1:
                dosage_a1[j] = np.nan
            elif code == 2:
                dosage_a1[j] = 1.0
            elif code == 3:
                dosage_a1[j] = 0.0

        # 若目标 EA 对应 bim 的 A2，则 EA 剂量 = 2 - A1 剂量
        if swapped:
            dosage_ea = np.where(np.isnan(dosage_a1), np.nan, 2.0 - dosage_a1)
        else:
            dosage_ea = dosage_a1

        out = fam[["fid", "eid"]].copy()
        out["dosage_EA"] = dosage_ea
        out["bim_A1"] = a1
        out["bim_A2"] = a2
        out["allele_swapped"] = swapped
        out["strand_flipped"] = strand_flipped
        out["align_status"] = align_status
        return out

    raise ValueError(f"在 {group_dir} 的 bim 文件中未找到 {rsid}")


def prepare_direct_data_for_snp(rsid):
    """
    合并 SMD 病例（outcome=1）和 ESD 病例（outcome=0）。
    只纳入各分析组 final_cluster==2 的病例。
    """
    alleles = SITES[rsid]
    frames = []

    for group_name, (file_name, outcome) in DIRECT_GROUPS.items():
        fam_path = os.path.join(
            bed_path, exp_name, file_name, "step2_chr1.fam"
        )
        fam = read_fam_file(fam_path)

        cases = fam[fam["final_cluster"] == 2][["fid", "eid", "sid"]].copy()
        if cases.empty:
            raise ValueError(f"{group_name} ({file_name}) 没有 final_cluster==2 的病例")

        cov = read_covariates(file_name)
        geno = read_plink_dosage_for_snp(
            file_name=file_name,
            rsid=rsid,
            target_ea=alleles["EA"],
            target_nea=alleles["NEA"],
        )

        df = cases.merge(cov, on=["fid", "eid"], how="inner")
        df = df.merge(
            geno[["fid", "eid", "dosage_EA"]],
            on=["fid", "eid"],
            how="inner",
        )

        df["outcome"] = outcome
        df["direct_group"] = group_name
        frames.append(df)

    combined = pd.concat(frames, ignore_index=True)
    combined = combined.drop_duplicates(subset=["fid", "eid"], keep="first")
    return combined


def make_design_matrix(df):
    """
    构建设计矩阵：
    结局 = outcome（SMD=1, ESD=0）
    自变量 = dosage_EA
    协变量 = Age + 性别 + 5 个 PCA + genotyping_array（分类变量）
    """
    d = df.copy()

    d["Age"] = pd.to_numeric(d["Age"], errors="coerce")
    d["dosage_EA"] = pd.to_numeric(d["dosage_EA"], errors="coerce")
    for c in PCA_new_cols:
        d[c] = pd.to_numeric(d[c], errors="coerce")

    sid = pd.to_numeric(d["sid"], errors="coerce")
    # PLINK sex：1=男，2=女，0/缺失=未知；这里用 sex_female 作为性别协变量
    d["sex_female"] = np.where(
        sid == 2, 1.0, np.where(sid == 1, 0.0, np.nan)
    )

    d["genotyping_array"] = d["genotyping_array"].astype(str).str.strip()
    d.loc[
        d["genotyping_array"].str.lower().isin(["nan", "none", ""]),
        "genotyping_array",
    ] = np.nan

    required = [
        "outcome",
        "dosage_EA",
        "Age",
        "sex_female",
        "genotyping_array",
    ] + PCA_new_cols

    d = d.dropna(subset=required).copy()

    if d.empty:
        raise ValueError("合并协变量、基因型、性别后完整样本数为 0")

    dummies = pd.get_dummies(
        d["genotyping_array"],
        prefix="genotyping_array",
        drop_first=True,
    ).astype(float)

    X = pd.concat(
        [
            pd.Series(1.0, index=d.index, name="Intercept"),
            d[["dosage_EA", "Age", "sex_female"] + PCA_new_cols],
            dummies,
        ],
        axis=1,
    )

    y = d["outcome"].astype(int).values
    return d, X, y


def fit_logistic(y, X, max_iter=100, tol=1e-8):
    """
    牛顿-Raphson / IRLS 拟合 Logistic 回归。
    返回 beta、SE、迭代次数。
    """
    Xv = X.values.astype(float)
    yv = y.astype(float)

    beta = np.zeros(Xv.shape[1], dtype=float)
    n_iter = 0

    for it in range(1, max_iter + 1):
        n_iter = it

        eta = Xv @ beta
        eta = np.clip(eta, -30, 30)
        mu = 1.0 / (1.0 + np.exp(-eta))

        w = mu * (1.0 - mu)
        w = np.clip(w, 1e-8, None)

        grad = Xv.T @ (yv - mu)
        H = Xv.T @ (Xv * w[:, None])

        try:
            delta = np.linalg.solve(
                H + 1e-8 * np.eye(H.shape[0]), grad
            )
        except np.linalg.LinAlgError:
            delta = np.linalg.pinv(H) @ grad

        beta_new = beta + delta

        if np.max(np.abs(delta)) < tol:
            beta = beta_new
            break

        beta = beta_new

    eta = Xv @ beta
    eta = np.clip(eta, -30, 30)
    mu = 1.0 / (1.0 + np.exp(-eta))

    w = mu * (1.0 - mu)
    w = np.clip(w, 1e-8, None)

    H = Xv.T @ (Xv * w[:, None])
    cov = np.linalg.pinv(H)
    se = np.sqrt(np.clip(np.diag(cov), 1e-12, None))

    return beta, se, n_iter


def normal_two_sided_p(z):
    if z is None or pd.isna(z):
        return np.nan
    return math.erfc(abs(float(z)) / math.sqrt(2.0))


def run_direct_logistic_placeholder():
    """
    直接检验：
    只纳入通过原 GWAS 质控的病例，SMD=1、ESD=0；
    分别以 rs199504、rs6936540 的 EA 剂量为自变量，
    沿用 Age、性别、5 个遗传主成分、genotyping_array 分型批次拟合 Logistic 回归。
    """
    rows = []

    for rsid in DIRECT_SITES:
        alleles = SITES[rsid]

        row = {
            "SNP": rsid,
            "EA": alleles["EA"],
            "NEA": alleles["NEA"],
            "status": "",
            "n_total": np.nan,
            "n_SMD": np.nan,
            "n_ESD": np.nan,
            "beta": np.nan,
            "SE": np.nan,
            "OR": np.nan,
            "95% CI": np.nan,
            "P": np.nan,
            "p_fdr": np.nan,
            "p_bonferroni": np.nan,
            "n_iter": np.nan,
            "note": "",
        }

        try:
            df = prepare_direct_data_for_snp(rsid)
            d, X, y = make_design_matrix(df)

            beta, se, n_iter = fit_logistic(y, X)

            if "dosage_EA" not in X.columns:
                raise ValueError("设计矩阵中缺少 dosage_EA")

            idx = list(X.columns).index("dosage_EA")
            b = float(beta[idx])
            s = float(se[idx])

            z = b / s if s > 0 else np.nan
            p = normal_two_sided_p(z)

            OR = float(np.exp(b))
            lo = float(np.exp(b - 1.96 * s))
            hi = float(np.exp(b + 1.96 * s))

            row.update(
                {
                    "status": "OK",
                    "n_total": int(len(d)),
                    "n_SMD": int((d["outcome"] == 1).sum()),
                    "n_ESD": int((d["outcome"] == 0).sum()),
                    "beta": b,
                    "SE": s,
                    "OR": OR,
                    "95% CI": f"{lo:.6g}-{hi:.6g}",
                    "P": p,
                    "n_iter": n_iter,
                    "note": (
                        "直接检验：SMD=1 vs ESD=0；"
                        "自变量为 EA 剂量；协变量为 Age、sex_female、PC1-PC5、"
                        "genotyping_array 分类变量。"
                    ),
                }
            )

        except Exception as e:
            row["status"] = "ERROR"
            row["note"] = f"直接检验失败：{e}"

        rows.append(row)

    out = pd.DataFrame(rows)

    # 两个 SNP 的多重检验校正
    valid = out["status"].eq("OK") & out["P"].notna()
    if valid.any():
        pvals = out.loc[valid, "P"].astype(float).values
        m = len(pvals)

        # Bonferroni
        out.loc[valid, "p_bonferroni"] = np.minimum(pvals * m, 1.0)

        # Benjamini-Hochberg FDR
        order = np.argsort(pvals)
        fdr = np.empty(m, dtype=float)
        prev = 1.0

        for rank_idx in range(m - 1, -1, -1):
            rank = rank_idx + 1
            val = pvals[order[rank_idx]] * m / rank
            prev = min(prev, val)
            fdr[order[rank_idx]] = min(prev, 1.0)

        out.loc[valid, "p_fdr"] = fdr

    return out


# =========================
# 读取一个分析组
# =========================
def read_analysis(file_name):
    base = os.path.join(bed_path, exp_name, file_name)

    summary_path = os.path.join(base, f"{file_name}_gwas_summary.txt.gz")
    raw_path = os.path.join(base, "logistic_results.assoc.logistic2")
    frq_path = os.path.join(base, "MAF.frq")

    df_sum = load_table(summary_path)
    df_raw = load_table(raw_path)
    df_frq = load_table(frq_path)

    # 统一关键列名
    if df_sum is not None:
        df_sum = df_sum.copy()
        df_sum["_snp"] = df_sum[
            find_col(df_sum, "snp", "SNP", "rsid", "ID")
        ].astype(str).str.strip()

    if df_raw is not None:
        df_raw = df_raw.copy()
        df_raw["_snp"] = df_raw[
            find_col(df_raw, "SNP", "snp", "rsid", "ID")
        ].astype(str).str.strip()

    if df_frq is not None:
        df_frq = df_frq.copy()
        df_frq["_snp"] = df_frq[
            find_col(df_frq, "SNP", "snp", "rsid", "ID")
        ].astype(str).str.strip()

    return df_sum, df_raw, df_frq


def extract_one_site(analysis_name, file_name, rsid, target_ea, target_nea,
                     df_sum, df_raw, df_frq, n_case, n_control):
    row = {
        "分析组": analysis_name,
        "rsID": rsid,
        "CHR": np.nan,
        "BP": np.nan,
        "版本": GENOME_BUILD,
        "EA": target_ea,
        "NEA": target_nea,
        "EAF": np.nan,
        "β": np.nan,
        "SE": np.nan,
        "OR": np.nan,
        "95% CI": np.nan,
        "P": np.nan,
        "病例数": n_case,
        "对照数": n_control,
        "status": "",
        "raw_A1": np.nan,
        "raw_A2": np.nan,
        "raw_freq_allele": np.nan,
        "raw_MAF": np.nan,
        "summary_freq": np.nan,
        "allele_swapped": np.nan,
        "strand_flipped": np.nan,
        "eaf_source": "",
        "note": "",
    }

    sum_row = first_exact(df_sum, "_snp", rsid) if df_sum is not None else None
    raw_row = first_exact(df_raw, "_snp", rsid) if df_raw is not None else None
    frq_row = first_exact(df_frq, "_snp", rsid) if df_frq is not None else None

    if sum_row is None and raw_row is None:
        row["status"] = "NOT_FOUND"
        row["note"] = "summary与raw logistic均未精确查到该rsID；不以邻近SNP替代。"
        return row

    # 染色体/位置优先来自 raw logistic2
    if raw_row is not None:
        chr_col = find_col(df_raw, "CHR", "chr")
        bp_col = find_col(df_raw, "BP", "bp", "POS", "pos")
        row["CHR"] = raw_row[chr_col]
        row["BP"] = raw_row[bp_col]

    # 原始效应等位基因 / 另一等位基因
    raw_a1 = None
    raw_a2 = None
    b_raw = np.nan
    se_raw = np.nan
    p_raw = np.nan
    or_raw = np.nan
    n_total = np.nan
    summary_freq = np.nan

    if sum_row is not None:
        a1_col = find_col(df_sum, "A1", "ea", "EA")
        a2_col = find_col(df_sum, "A2", "nea", "NEA")
        raw_a1 = sum_row[a1_col]
        raw_a2 = sum_row[a2_col]

        b_col = find_col(df_sum, "b", "BETA", "beta")
        se_col = find_col(df_sum, "se", "SE")
        p_col = find_col(df_sum, "p", "P", "pval")
        # n_col = find_col(df_sum, "n", "N", "NMISS")

        b_raw = safe_float(sum_row[b_col])
        se_raw = safe_float(sum_row[se_col])
        p_raw = safe_float(sum_row[p_col])
        # n_total = safe_float(sum_row[n_col])

        try:
            freq_col = find_col(df_sum, "freq", "EAF", "eaf")
            summary_freq = safe_float(sum_row[freq_col])
        except Exception:
            summary_freq = np.nan

    # 若 summary 缺失，则用 raw logistic + frq 计算 b/se
    if raw_row is not None:
        if pd.isna(p_raw):
            p_col = find_col(df_raw, "P", "p")
            p_raw = safe_float(raw_row[p_col])
        if pd.isna(or_raw):
            or_col = find_col(df_raw, "OR", "or")
            or_raw = safe_float(raw_row[or_col])
        # if pd.isna(n_total):
            # n_col = find_col(df_raw, "NMISS", "N", "n")
            # n_total = safe_float(raw_row[n_col])

        if pd.isna(b_raw) and not pd.isna(or_raw) and or_raw > 0:
            b_raw = np.log(or_raw)

        if pd.isna(se_raw) and not pd.isna(b_raw):
            z_col = find_col(df_raw, "STAT", "Z", "z")
            z = safe_float(raw_row[z_col])
            if z != 0 and not pd.isna(z):
                se_raw = b_raw / z

        if pd.isna(raw_a1):
            raw_a1 = raw_row[find_col(df_raw, "A1", "ea")]

    # 从 .frq 取频率等位基因与 MAF
    frq_a1 = frq_a2 = maf = None
    if frq_row is not None:
        frq_a1 = frq_row[find_col(df_frq, "A1", "a1")]
        frq_a2 = frq_row[find_col(df_frq, "A2", "a2")]
        maf = safe_float(frq_row[find_col(df_frq, "MAF", "maf")])
        row["raw_freq_allele"] = frq_a1
        row["raw_MAF"] = maf

    # 若 summary 没有 A2，则用 frq 的 A2
    if (raw_a2 is None or pd.isna(raw_a2)) and frq_row is not None:
        raw_a2 = frq_a2

    row["raw_A1"] = raw_a1
    row["raw_A2"] = raw_a2
    row["summary_freq"] = summary_freq
    row["P"] = p_raw

    # 对齐等位基因
    swapped, strand_flipped, align_status = align_alleles(
        raw_a1, raw_a2, target_ea, target_nea
    )
    row["allele_swapped"] = swapped
    row["strand_flipped"] = strand_flipped

    if swapped is None:
        row["status"] = align_status
        row["note"] = "等位基因无法与目标EA/NEA对齐；未计算对齐后的OR/CI。"
        return row

    # 原始效应等位基因频率 EAF_raw
    if frq_row is not None:
        eaf_raw = freq_of_allele(raw_a1, frq_a1, frq_a2, maf)
        row["eaf_source"] = "MAF.frq换算(freq of raw_A1)"
    else:
        eaf_raw = np.nan
        row["eaf_source"] = "MAF.frq缺失，EAF留空；未将summary freq直接当EAF"

    # OR / beta / SE / EAF 对齐
    if pd.isna(or_raw) and not pd.isna(b_raw):
        or_raw = np.exp(b_raw)

    if swapped:
        beta = -b_raw if not pd.isna(b_raw) else np.nan
        or_aligned = 1.0 / or_raw if (not pd.isna(or_raw) and or_raw != 0) else np.nan
        eaf_aligned = 1.0 - eaf_raw if not pd.isna(eaf_raw) else np.nan
    else:
        beta = b_raw
        or_aligned = or_raw
        eaf_aligned = eaf_raw

    row["β"] = beta
    row["SE"] = se_raw
    row["OR"] = or_aligned
    row["EAF"] = eaf_aligned

    if not pd.isna(beta) and not pd.isna(se_raw):
        lo = np.exp(beta - 1.96 * se_raw)
        hi = np.exp(beta + 1.96 * se_raw)
        row["95% CI"] = f"{lo:.6g}-{hi:.6g}"

    row["status"] = align_status
    row["note"] = "已按目标EA/NEA对齐；β/OR/EAF随对调翻转，SE和双侧P不变。"
    return row


def main():
    os.makedirs(result_path, exist_ok=True)

    all_rows = []
    for analysis_name, file_name in ANALYSES.items():
        print(f"===== 读取分析组：{analysis_name} -> {file_name} =====")
        df_sum, df_raw, df_frq = read_analysis(file_name)
        n_case, n_control = get_case_control_counts(file_name)

        for rsid, alleles in SITES.items():
            row = extract_one_site(
                analysis_name=analysis_name,
                file_name=file_name,
                rsid=rsid,
                target_ea=alleles["EA"],
                target_nea=alleles["NEA"],
                df_sum=df_sum,
                df_raw=df_raw,
                df_frq=df_frq,
                n_case=n_case,
                n_control=n_control,
            )
            all_rows.append(row)

    df_out = pd.DataFrame(all_rows)

    required_cols = [
        "分析组", "rsID", "CHR", "BP", "版本", "EA", "NEA",
        "EAF", "β", "SE", "OR", "95% CI", "P", "病例数", "对照数"
    ]
    audit_cols = required_cols + [
        "status", "raw_A1", "raw_A2", "raw_freq_allele", "raw_MAF",
        "summary_freq", "allele_swapped", "strand_flipped", "eaf_source", "note"
    ]

    df_required = df_out[required_cols].copy()
    df_audit = df_out[audit_cols].copy()

    if RUN_DIRECT_LOGISTIC:
        df_direct = run_direct_logistic_placeholder()
    else:
        df_direct = pd.DataFrame([{
            "status": "NOT_RUN",
            "note": "未执行直接检验（RUN_DIRECT_LOGISTIC=False）；不写“亚型特异位点”。"
        }])

    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
        df_required.to_excel(writer, sheet_name="aligned_table", index=False)
        df_audit.to_excel(writer, sheet_name="audit", index=False)
        df_direct.to_excel(writer, sheet_name="direct_logistic_status", index=False)

    print(f"已保存：{OUT_XLSX}")
    print(df_required.to_string(index=False))
    print("\n直接检验结果：")
    print(df_direct.to_string(index=False))


if __name__ == "__main__":
    main()