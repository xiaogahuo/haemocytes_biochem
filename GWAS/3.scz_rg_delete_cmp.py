import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import SUtils

# ================== 配置路径 ==================
TRAIT_FILE = Path("/data/UKBioBank/LDScore_EUR/sumstats_ALL/Hae_Bio_MDD_Subtype_1VS2.txt")

SUBTYPE1_DIR = Path(
    "/data/UKBioBank/bed_Data/Hae_Biochem_Clusterings_NUM2/0_VS_1/LDGC_Subtype1VS2"
)
SUBTYPE2_DIR = Path(
    "/data/UKBioBank/bed_Data/Hae_Biochem_Clusterings_NUM2/0_VS_2/LDGC_Subtype1VS2"
)

OUT_rg_delete_result_XLSX = Path(
    SUtils.result_path + "Subtype_1VS2_rg_delete_by_block.xlsx"
)

EXPECTED_N_BLOCKS = 200
SKIP_MISSING = False  # True: 缺失文件时跳过该性状；False: 直接报错


# ================== 工具函数 ==================
def read_one_col(path: Path) -> np.ndarray:
    """读取单列数值文件，每行一个数。"""
    arr = np.loadtxt(path, dtype=float)
    arr = np.atleast_1d(arr)
    if arr.ndim > 1:
        arr = arr[:, 0]
    return arr


def compute_rg(gencov: np.ndarray, hsq1: np.ndarray, hsq2: np.ndarray) -> np.ndarray:
    """
    计算 rg = gencov / sqrt(hsq1 * hsq2)
    注意：hsq1/hsq2 文件中的值已经是 h^2。
    """
    rg = np.full_like(gencov, np.nan, dtype=float)

    product = hsq1 * hsq2
    valid = (
        np.isfinite(gencov)
        & np.isfinite(hsq1)
        & np.isfinite(hsq2)
        & np.isfinite(product)
        & (product > 0)
    )

    denom = np.sqrt(product[valid])
    rg[valid] = gencov[valid] / denom
    return rg


def parse_full_rg_from_log(log_path: Path):
    """
    从 LDSC 完整结果日志中解析完整样本的 Genetic Correlation 及其 SE。
    日志中对应行形如：
        Genetic Correlation: -0.2992 (0.0586)
    返回 (rg_full, rg_full_se)。
    """
    text = log_path.read_text(errors="ignore")

    pattern = re.compile(
        r"Genetic\s+Correlation:\s*"
        r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*"
        r"\(\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*\)"
    )
    m = pattern.search(text)
    if m is None:
        raise ValueError(f"未在日志中找到 Genetic Correlation 行: {log_path}")

    rg = float(m.group(1))
    se = float(m.group(2))
    return rg, se


def safe_sheet_name(name: str, used: set) -> str:
    """
    Excel sheet 名称最多 31 个字符，且不能包含 []:*?/\\ 等字符。
    自动处理重名。
    """
    s = re.sub(r"[\[\]:*?/\\]", "_", str(name))
    s = s.strip("'")
    if not s:
        s = "sheet"

    s = s[:31]
    base = s
    i = 1
    while s in used:
        suffix = f"_{i}"
        s = base[: 31 - len(suffix)] + suffix
        i += 1

    used.add(s)
    return s


def trait_files(subdir: Path, trait: str):
    return {
        "gencov": subdir / f"{trait}{trait}.sumstats.gz_{trait}_common.sumstats.gz.gencov.delete",
        "hsq1": subdir / f"{trait}{trait}.sumstats.gz_{trait}_common.sumstats.gz.hsq1.delete",
        "hsq2": subdir / f"{trait}{trait}.sumstats.gz_{trait}_common.sumstats.gz.hsq2.delete",
        # LDSC 日志：由 --out 决定，文件名为 {trait}.log
        "log": subdir / f"{trait}.log",
    }


def compute_subtype_rg(subdir: Path, trait: str):
    """
    返回 (rg_delete, rg_full, rg_full_se)：
      - rg_delete: 每个 block 删除后计算得到的 rg（200 个值）
      - rg_full:   从 LDSC 日志解析得到的完整样本 Genetic Correlation
      - rg_full_se: 完整样本 Genetic Correlation 的 SE
    """
    files = trait_files(subdir, trait)

    missing = [str(p) for p in files.values() if not p.exists()]
    if missing:
        raise FileNotFoundError(f"[{trait}] 缺失文件:\n" + "\n".join(missing))

    gencov = read_one_col(files["gencov"])
    hsq1 = read_one_col(files["hsq1"])
    hsq2 = read_one_col(files["hsq2"])

    n = len(gencov)
    if len(hsq1) != n or len(hsq2) != n:
        raise ValueError(
            f"[{trait}] 文件行数不一致: "
            f"gencov={len(gencov)}, hsq1={len(hsq1)}, hsq2={len(hsq2)}"
        )

    if n != EXPECTED_N_BLOCKS:
        warnings.warn(
            f"[{trait}] 期望 {EXPECTED_N_BLOCKS} 行，但实际为 {n} 行。"
        )

    rg_delete = compute_rg(gencov, hsq1, hsq2)
    rg_full, rg_full_se = parse_full_rg_from_log(files["log"])

    return rg_delete, rg_full, rg_full_se


# ================== 主流程 ==================
def rg_delete_perform():
    traits = [
        line.strip()
        for line in TRAIT_FILE.read_text().splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]

    print(f"读取到 {len(traits)} 个性状。")

    used_sheet_names = set()

    with pd.ExcelWriter(OUT_rg_delete_result_XLSX, engine="openpyxl") as writer:
        for idx, trait in enumerate(traits, start=1):
            print(f"[{idx}/{len(traits)}] 处理: {trait}")

            try:
                rg1_del, rg1_full, rg1_full_se = compute_subtype_rg(SUBTYPE1_DIR, trait)
                rg2_del, rg2_full, rg2_full_se = compute_subtype_rg(SUBTYPE2_DIR, trait)
            except Exception as e:
                if SKIP_MISSING:
                    print(f"跳过 {trait}: {e}")
                    continue
                raise

            if len(rg1_del) != len(rg2_del):
                raise ValueError(
                    f"[{trait}] 两个亚型结果行数不一致: "
                    f"Subtype1={len(rg1_del)}, Subtype2={len(rg2_del)}"
                )

            n = len(rg1_del)

            # 每个 block 的 delete 值（用于 jackknife SE）
            # 以及完整样本的 rg（从 LDSC 日志解析，用于点估计）
            df = pd.DataFrame(
                {
                    "Block": np.arange(1, n + 1),
                    # delete 值（200 行，用于 block jackknife SE）
                    "Subtype1_rg": rg1_del,
                    "Subtype2_rg": rg2_del,
                    "difference": rg1_del - rg2_del,
                    # 完整样本结果（来自 LDSC 日志，每行重复，便于下游直接 iloc[0]）
                    "Subtype1_rg_full": rg1_full,
                    "Subtype1_rg_full_SE": rg1_full_se,
                    "Subtype2_rg_full": rg2_full,
                    "Subtype2_rg_full_SE": rg2_full_se,
                    "delta_rg_full": rg1_full - rg2_full,
                }
            )

            sheet_name = safe_sheet_name(trait, used_sheet_names)
            df.to_excel(writer, sheet_name=sheet_name, index=False)

    print(f"完成，输出文件: {OUT_rg_delete_result_XLSX}")


if __name__ == "__main__":
    rg_delete_perform()