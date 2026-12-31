#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import pandas as pd
import numpy as np

# =========================
# 需要你修改的参数
# =========================
exp_name = "Hae_Biochem_Clusterings_NUM2"
subtype1 = "0_VS_2"   # 0_VS_1
subtype2 = "0_VS_1"   # 0_VS_2

trait_list_file = "/data/UKBioBank/LDScore_EUR/sumstats_ALL/Hae_Bio_MDD_Subtype_1VS2.txt"

SUMSTATS_DIR = "/data/UKBioBank/LDScore_EUR/sumstats_ALL"
BASE_DIR = "/data/UKBioBank/bed_Data"

# subtype1 / subtype2 的参考 sumstats
ref_path = os.path.join(BASE_DIR, exp_name, subtype1, "scz.sumstats.gz")
subtype2_path = os.path.join(BASE_DIR, exp_name, subtype2, "scz.sumstats.gz")

# 输出目录（不覆盖原始数据）
out_path = os.path.join(BASE_DIR, exp_name, subtype1, "LDGC_Subtype1VS2")
os.makedirs(out_path, exist_ok=True)

# =========================
# 列名候选
# =========================
SNP_CANDIDATES = ["SNP", "SNPID", "SNP_ID", "rsid", "RSID", "MarkerName", "ID", "variant"]
A1_CANDIDATES = ["A1", "ALLELE1", "EFFECT_ALLELE", "EA", "Allele1", "a1"]
A2_CANDIDATES = ["A2", "ALLELE2", "OTHER_ALLELE", "NEA", "Allele2", "a2"]

# 需要翻转符号的效应列（Z / BETA / logOR 等）
SIGN_EFFECT_COLS = {"z", "beta", "b", "logor", "log_or", "effect"}
# OR 型列，翻转时取倒数
OR_EFFECT_COLS = {"or", "oddsratio", "odds_ratio"}
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def find_col(columns, candidates):
    lower_map = {c.lower(): c for c in columns}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    raise ValueError(f"未找到列，候选：{candidates}；实际：{list(columns)}")


def detect_columns(df):
    info = {
        "snp": find_col(df.columns, SNP_CANDIDATES),
        "a1": find_col(df.columns, A1_CANDIDATES),
        "a2": find_col(df.columns, A2_CANDIDATES),
    }
    effect_cols = []
    for c in df.columns:
        lc = c.lower()
        if lc in SIGN_EFFECT_COLS or lc in OR_EFFECT_COLS:
            effect_cols.append(c)
    info["effect_cols"] = effect_cols
    return info


def load_and_clean(path):
    """
    读取 sumstats 并做基础清理：
      1. 统一 SNP/A1/A2 字符串并去除两端空白
      2. 过滤空值/nan、非 A/C/G/T、A1==A2
      3. 过滤回文 SNP（A/T、C/G），方向不明确
      4. 校验效应列（Z/BETA 等）为数值，否则剔除
      5. 过滤重复 SNP（同一 SNP 出现多次全部删除）
    """
    df = pd.read_csv(path, sep=r"\s+", compression="gzip", low_memory=False)
    info = detect_columns(df)

    # 转字符串避免 NaN 判断困难
    df["_SNP"] = df[info["snp"]].astype(str).str.strip()
    df["_A1"] = df[info["a1"]].astype(str).str.strip().str.upper()
    df["_A2"] = df[info["a2"]].astype(str).str.strip().str.upper()

    valid = (
        (df["_SNP"] != "") & (df["_SNP"] != "nan") & (df["_SNP"] != "None") &
        (df["_A1"] != df["_A2"]) &
        df["_A1"].isin(["A", "C", "G", "T"]) &
        df["_A2"].isin(["A", "C", "G", "T"])
    )

    # 回文 SNP 过滤
    palindromic = (
        ((df["_A1"] == "A") & (df["_A2"] == "T")) |
        ((df["_A1"] == "T") & (df["_A2"] == "A")) |
        ((df["_A1"] == "C") & (df["_A2"] == "G")) |
        ((df["_A1"] == "G") & (df["_A2"] == "C"))
    )
    valid &= ~palindromic

    # 校验效应列（至少一个有效即可；这里对每个存在的效应列都要求非空数值）
    for col in info["effect_cols"]:
        vals = pd.to_numeric(df[col], errors="coerce")
        valid &= vals.notna()

    df = df.loc[valid].copy()

    # 去重复 SNP（同 SNP 出现多次全部删除）
    dup_mask = df["_SNP"].duplicated(keep=False)
    df = df.loc[~dup_mask].copy()

    df.reset_index(drop=True, inplace=True)
    return df, info


def align_to_ref(df, ref_snps):
    """按参考 SNP 顺序重排。ref_snps 必须都在 df 中存在。"""
    return df.set_index("_SNP").loc[ref_snps].reset_index()


def compat_and_flip(df, ref):
    """
    判断 df 与 ref 的等位基因是否兼容：
      - A1/A2 完全一致
      - A1/A2 互换（需翻转效应方向）
      - 互补链后一致
      - 互补链后互换（需翻转效应方向）
    返回 (valid_mask, flip_mask)
    """
    a1 = df["_A1"].values
    a2 = df["_A2"].values
    r1 = ref["_A1"].values
    r2 = ref["_A2"].values

    ca1 = df["_A1"].replace(COMPLEMENT).values
    ca2 = df["_A2"].replace(COMPLEMENT).values

    direct_same = (a1 == r1) & (a2 == r2)
    direct_swap = (a1 == r2) & (a2 == r1)
    comp_same = (ca1 == r1) & (ca2 == r2)
    comp_swap = (ca1 == r2) & (ca2 == r1)

    valid = direct_same | direct_swap | comp_same | comp_swap
    flip = direct_swap | comp_swap
    return valid, flip


def apply_flip_and_set_alleles(df, flip_mask, ref, info):
    """对需要翻转的行翻转效应列，并把 A1/A2 统一到参考方向。"""
    for col in info["effect_cols"]:
        lc = col.lower()
        if flip_mask.any():
            vals = pd.to_numeric(df.loc[flip_mask, col], errors="coerce")
            if lc in OR_EFFECT_COLS:
                df.loc[flip_mask, col] = 1.0 / vals
            else:
                df.loc[flip_mask, col] = -vals

    # 统一到参考等位基因方向
    df[info["a1"]] = ref["_A1"].values
    df[info["a2"]] = ref["_A2"].values
    return df


def write_gz(df, path):
    """保存 gz，移除内部临时列，保持原始列顺序与 N 等列。"""
    out = df.drop(columns=["_SNP", "_A1", "_A2"], errors="ignore")
    out.to_csv(path, sep="\t", index=False, compression="gzip")


def sanitize_name(x):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", x.strip())


def main():
    with open(trait_list_file, "r") as f:
        traits = [line.strip() for line in f if line.strip() and not line.strip().startswith("#")]

    for trait in traits:
        print(f"\n[INFO] 处理性状：{trait}")

        trait_path = os.path.join(SUMSTATS_DIR, f"{trait}.sumstats.gz")
        if not os.path.exists(trait_path):
            print(f"[WARN] 文件不存在，跳过：{trait_path}")
            continue

        # 读取并清理三个文件
        ref, info_ref = load_and_clean(ref_path)
        s2, info_s2 = load_and_clean(subtype2_path)
        tr, info_tr = load_and_clean(trait_path)

        # 三个文件的共同 SNP（只保留 ref 中先出现顺序）
        common = set(ref["_SNP"]) & set(s2["_SNP"]) & set(tr["_SNP"])
        if not common:
            print(f"[WARN] {trait}: 无共同 SNP，跳过")
            continue

        ref = ref[ref["_SNP"].isin(common)].reset_index(drop=True)
        ref_snps = ref["_SNP"].tolist()

        # 按 ref 顺序对齐（此时 ref_snps 都在 s2 / tr 中，安全）
        s2 = align_to_ref(s2, ref_snps)
        tr = align_to_ref(tr, ref_snps)

        # 等位基因兼容性判断
        valid_s2, flip_s2 = compat_and_flip(s2, ref)
        valid_tr, flip_tr = compat_and_flip(tr, ref)

        keep = valid_s2 & valid_tr
        if not keep.any():
            print(f"[WARN] {trait}: 无等位基因兼容 SNP，跳过")
            continue

        # 同步过滤，保证三个文件 SNP 顺序一致
        ref = ref.loc[keep].reset_index(drop=True)
        s2 = s2.loc[keep].reset_index(drop=True)
        tr = tr.loc[keep].reset_index(drop=True)
        flip_s2 = flip_s2[keep]
        flip_tr = flip_tr[keep]

        # 翻转效应方向并统一 A1/A2
        s2 = apply_flip_and_set_alleles(s2, flip_s2, ref, info_s2)
        tr = apply_flip_and_set_alleles(tr, flip_tr, ref, info_tr)

        # 输出文件名，不覆盖原始数据
        safe_trait = sanitize_name(trait)
        out_ref = os.path.join(out_path, f"{safe_trait}_common.sumstats.gz")

        write_gz(ref, out_ref)

        print(f"[OK] {trait}: 保留 {len(ref)} 个 SNP")
        print(f"     subtype1 -> {out_ref}")


if __name__ == "__main__":
    main()