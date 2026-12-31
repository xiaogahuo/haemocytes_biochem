# -*- coding: utf-8 -*-
"""UKB Figure 5 / S15：只做三个全样本任务的 6 项配对 ΔAUC。
依赖：Python 3.9+、numpy、pandas。无需重新训练模型。
把脚本放在 multiview_result_path（直接含 0、1、2、3、4 子目录）中：
  python paired_delta_auc_6.py
若每个任务的15份文件都无 eid，且已核实它们由同一份固定测试集按原行序导出、
未经重排、筛选、拼接，才可以运行：
  python paired_delta_auc_6.py --confirm-order
脚本可放在别处：加 --root "预测结果根目录"。用 --check-only 可先不做重抽样。
文件相对路径：<fold>/<task>/<model>_test_eval.csv；列 label, pred_prob，可选 eid。
1=病例，0=HC。AUC 取五折模型各自在同一测试集上的 AUC 的算术平均。
95% CI 反映给定已拟合模型的测试人群抽样不确定性，不涵盖训练或分型的不确定性。
默认仅输出 6 行汇总，不含任何个体记录；--keep-draws 可另外保留逐次模型 AUC。

main() 现为纯参数函数，可被其它脚本导入调用，例如：
  from paired_delta_AUC import main
  main(root="路径/到/结果", seed=42, keep_draws=True)
命令行入口见 cli()。
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd
from SUtils import *


MODELS = ("covr10", "Top19_covr10", "Top19_covr10_PRS")
CONTRASTS = ("Add 19 biomarkers", "Add depression PRS")
FOLDS = 5
N_BOOT = 1000
# 已有 1000 次结果的质控参照：病例数、HC 数、三个单模型的三位小数 AUC 和区间。
# 仅用于交叉核对，绝不用于计算差值或其置信区间。
REFERENCE = {
    "ALL_cluster12_vs_0": (3942, 80110, [
        (0.746, 0.738, 0.754), (0.757, 0.750, 0.765), (0.762, 0.754, 0.769)]),
    "ALL_cluster1_vs_0": (1931, 80110, [
        (0.816, 0.806, 0.825), (0.876, 0.869, 0.882), (0.878, 0.871, 0.884)]),
    "ALL_cluster2_vs_0": (2011, 80110, [
        (0.759, 0.748, 0.768), (0.820, 0.811, 0.827), (0.822, 0.813, 0.829)]),
}


def load_task(root, task, confirm_order):
    """在任务内按 eid 对齐；仅经显式确认才按原行序配对。"""
    ref_y = ref_ids = has_id = None
    scores = []
    for model in MODELS:
        for fold in range(FOLDS):
            path = root / str(fold) / task / (model + "_test_eval.csv")
            df = pd.read_csv(path, dtype={"eid": str}, encoding="utf-8-sig",
                             float_precision="high", skip_blank_lines=False)
            if not {"label", "pred_prob"}.issubset(df.columns):
                raise ValueError(f"{path}: 缺少 label 或 pred_prob。")
            if has_id is None:
                has_id = "eid" in df
            if has_id != ("eid" in df):
                raise ValueError(f"{path}: 同一任务的文件中仅部分含 eid，必须先统一。")
            if has_id:
                ids = df["eid"].str.strip()
                if ids.isna().any() or (ids == "").any() or not ids.is_unique:
                    raise ValueError(f"{path}: eid 缺失或重复，无法按人配对。")
                df.index = ids
                if ref_ids is None:
                    ref_ids = df.index
                elif len(df) != len(ref_ids) or not ref_ids.isin(df.index).all():
                    raise ValueError(f"{path}: 测试参与者不同。请核实，不能直接配对。")
                else:
                    df = df.reindex(ref_ids)
            elif not confirm_order:
                raise ValueError("没有 eid。仅在核实同一任务内所有文件人员、行序均一致后，"
                                 "才可加 --confirm-order。标签相同不能证明人员顺序相同。")

            y = pd.to_numeric(df["label"], errors="coerce").to_numpy(dtype=float)
            p = pd.to_numeric(df["pred_prob"], errors="coerce").to_numpy(dtype=float)
            if not np.array_equal(np.unique(y), [0, 1]):
                raise ValueError(f"{path}: label 必须同时含 0 和 1，且不能有其他值或缺失。")
            if not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
                raise ValueError(f"{path}: pred_prob 缺失或不在 [0, 1]。")
            if ref_y is None:
                ref_y = y
            elif not np.array_equal(y, ref_y):
                raise ValueError(f"{path}: 测试行数或标签不一致，请核实。")
            scores.append(p)
    return ref_y, scores, ("eid" if has_id else "confirmed_row_order")


def prepare_auc(pos, neg):
    """对照分数只排序一次，记录每个病例在对照中的严格下界和上界。"""
    order = np.argsort(neg, kind="mergesort")
    sorted_neg = neg[order]
    left = np.searchsorted(sorted_neg, pos, side="left")
    right = np.searchsorted(sorted_neg, pos, side="right")
    return order, left, right


def mean_aucs(prepared, w_pos, w_neg):
    """用抽中次数作为权重，与显式复制抽中行等价。病例胜出计 1，平分计 0.5。"""
    cdf = np.empty(len(w_neg) + 1, dtype=np.int64)
    cdf[0] = 0
    denom = 2.0 * w_pos.sum() * w_neg.sum()
    aucs = []
    for order, left, right in prepared:
        np.cumsum(w_neg[order], out=cdf[1:])
        aucs.append(np.dot(w_pos, cdf[left] + cdf[right]) / denom)
    return np.asarray(aucs).reshape(len(MODELS), FOLDS).mean(axis=1)


def prepare_task(y, scores):
    pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    prep = [prepare_auc(s[pos], s[neg]) for s in scores]
    point = mean_aucs(prep, np.ones(pos.size, dtype=np.int64),
                      np.ones(neg.size, dtype=np.int64))
    return pos, neg, prep, point


def paired_bootstrap(pos, neg, prep, seed, n_boot=N_BOOT):
    """和原 13.roc_pr 的次序相同：先抽对照再抽病例，再洗牌。"""
    rng = np.random.default_rng(seed)
    draws = np.empty((n_boot, len(MODELS)))
    for b in range(n_boot):
        ix = np.concatenate((rng.choice(neg, size=neg.size, replace=True),
                             rng.choice(pos, size=pos.size, replace=True)))
        rng.shuffle(ix)
        # 每次仅抽一次；三个模型的全部 15 份预测复用同一套受试者权重。
        counts = np.bincount(ix, minlength=neg.size + pos.size).astype(np.int64, copy=False)
        draws[b] = mean_aucs(prep, counts[pos], counts[neg])
    return draws


def check_reference(task, pos, neg, point):
    n1, n0, ref = REFERENCE[task]
    if (len(pos), len(neg)) != (n1, n0):
        raise ValueError(f"{task}: 期望病例/HC={n1}/{n0}，实际={len(pos)}/{len(neg)}。请核对测试集。")
    print(f"  测试集：病例 {n1}，HC {n0}。五折平均 AUC：", flush=True)
    for model, value, (target, _, _) in zip(MODELS, point, ref):
        print(f"    {model}: {value:.6f}")
        if abs(value - target) > 0.00050000001:
            raise ValueError(f"{task}/{model} 与已提交的 1000 次汇总中 {target:.3f} 不符。"
                             "请核实文件版本、测试集、类别方向与模型。")


def summarize(task, pairing, point, draws, seed):
    n1, n0, ref = REFERENCE[task]
    # 单模型 CI 仅作复现检查；差值区间绝不能用单模型 CI 的端点相减。
    intervals = np.percentile(draws, [2.5, 97.5], axis=0).T
    match = np.all(np.abs(intervals - np.asarray(ref)[:, 1:]) <= 0.00050000001)
    if not match:
        print("  提示：单模型区间与旧表未完全复现，请核对随机种子、文件及抽样顺序。")
    # 第 2 列减第 1 列、第 3 列减第 2 列，按每次配对抽样计算。
    paired_deltas = np.diff(draws, axis=1)
    rows = []
    for j, name in enumerate(CONTRASTS):
        delta = point[j+1] - point[j]
        low, high = np.percentile(paired_deltas[:, j], [2.5, 97.5])
        print(f"  {name}: delta={delta:+.6f}  95% CI [{low:+.6f}, {high:+.6f}]")
        rows.append(dict(task=task, contrast=name, n_cases=n1, n_HC=n0,
                         base_model=MODELS[j], extended_model=MODELS[j+1],
                         base_AUC=f"{point[j]:.8f}", extended_AUC=f"{point[j+1]:.8f}",
                         delta_AUC=f"{delta:.8f}", CI95_low=f"{low:.8f}",
                         CI95_high=f"{high:.8f}", n_boot=len(draws), seed=seed,
                         pairing=pairing, single_model_CI_check="OK" if match else "CHECK"))
    return rows


def write_csv(path, rows):
    with path.open("x", encoding="utf-8-sig", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"保存 {len(rows)} 行：{path}")


def main(root=None, *, confirm_order=True, seed=42, check_only=False,
         keep_draws=False, out=None):
    """执行 6 项配对 ΔAUC 计算。

    参数（全部由调用方传入，命令行入口见 cli()）：
      root          : 含 0 至 4 子目录的结果根目录（str / Path）；None 用脚本所在目录。
      confirm_order : 无 eid 时，仅在核实各任务内受试者及原始行序完全相同后设为 True。
      seed          : 随机种子，须非负；默认 42。
      check_only    : 只检查输入与原始 AUC，不重抽样。
      keep_draws    : 另存不含个人信息的重抽样 AUC。
      out           : 目标 CSV 路径（str / Path）；None 用 root 下默认文件名，不覆盖已有文件。

    返回：本次生成的 6 行汇总列表（dict 组成的 list）。
    """
    if seed < 0:
        raise ValueError("随机种子须非负。")
    root = Path(root).expanduser().resolve() if root is not None \
        else Path(__file__).resolve().parent
    out = (Path(out) if out is not None else root / "paired_delta_AUC_6_B1000.csv")
    out = out.expanduser().resolve()
    detailed = out.with_name(out.stem + "_draws.csv")
    # if not check_only:
    #     for path in ([out, detailed] if keep_draws else [out]):
    #         if path.exists() or not path.parent.is_dir():
    #             raise ValueError(f"文件已存在或父目录不存在：{path}。请用 out 指定新的 CSV 路径。")
    files = [root / str(f) / t / (m + "_test_eval.csv")
             for t in REFERENCE for m in MODELS for f in range(FOLDS)]
    missing = [path for path in files if not path.is_file()]
    if missing:
        raise ValueError(f"45 份预测文件中缺少 {len(missing)} 份，如 {missing[0]}。请检查 root。")
    jobs = []
    for task in REFERENCE:
        print(f"{task}: 核查 15 份测试集预测...", flush=True)
        y, scores, pairing = load_task(root, task, confirm_order)
        pos, neg, prep, point = prepare_task(y, scores)
        check_reference(task, pos, neg, point)
        jobs.append((task, pos, neg, prep, point, pairing))
    if check_only:
        print("输入检查通过。无 eid 时，行序仍以人工核实为准。")
        return []
    rows, reps = [], []
    for task, pos, neg, prep, point, pairing in jobs:
        print(f"{task}: {N_BOOT} 次分层配对 Bootstrap...", flush=True)
        draws = paired_bootstrap(pos, neg, prep, seed)
        rows.extend(summarize(task, pairing, point, draws, seed))
        if keep_draws:
            for b, values in enumerate(draws, 1):
                reps.append(dict(task=task, replicate=b, **dict(zip(MODELS, values)),
                                 delta_biomarkers=values[1]-values[0],
                                 delta_PRS=values[2]-values[1]))
    write_csv(out, rows)
    if keep_draws:
        write_csv(detailed, reps)
    return rows


if __name__ == "__main__":
    try:
        main(root=multiview_result_path)
    except (OSError, ValueError) as exc:
        raise SystemExit(f"停止：{exc}") from exc