# -*- coding: utf-8 -*-
import collections
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *
import numpy as np
import pandas as pd
from sklearn.metrics import (
    auc,
    precision_recall_curve,
    average_precision_score,
    roc_auc_score,
)
import matplotlib.pyplot as plt
from scipy import stats


def get_sensitivity_specificity(y_true, y_scores, threshold):
    y_true = np.asarray(y_true).astype(int)
    y_scores = np.asarray(y_scores, dtype=float)
    y_pred = (y_scores >= threshold).astype(int)

    tp = np.sum((y_true == 1) & (y_pred == 1))
    tn = np.sum((y_true == 0) & (y_pred == 0))
    fp = np.sum((y_true == 0) & (y_pred == 1))
    fn = np.sum((y_true == 1) & (y_pred == 0))
    # print('tp={}, tn={}, fp={}, fn={}'.format(tp, tn, fp, fn))

    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    F1_score = (
        2 * (precision * sensitivity) / (precision + sensitivity)
        if (precision + sensitivity) > 0 else 0.0
    )
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    Acc = (tp + tn) / (tp + tn + fp + fn) if (tp + tn + fp + fn) > 0 else 0.0
    return precision, sensitivity, specificity, Acc, F1_score


def compute_metrics_at_threshold(y_true, y_scores, threshold):
    precision, sensitivity, specificity, Acc, F1_score = get_sensitivity_specificity(
        y_true, y_scores, threshold
    )
    return {
        'precision': precision,
        'sensitivity': sensitivity,
        'specificity': specificity,
        'Acc': Acc,
        'F1_score': F1_score,
    }


def compute_auc_ap(y_true, y_scores):
    y_true = np.asarray(y_true).astype(int)
    y_scores = np.asarray(y_scores, dtype=float)
    if len(np.unique(y_true)) < 2:
        return np.nan, np.nan
    AUC = roc_auc_score(y_true, y_scores)
    AP = average_precision_score(y_true, y_scores, pos_label=1)
    return AUC, AP


def mean_ci95(values):
    """基于若干折结果计算均值和95% CI（t分布）。"""
    values = np.asarray(values, dtype=float)
    n = len(values)
    if n == 0:
        return np.nan, np.nan, np.nan
    mean = np.mean(values)
    if n == 1:
        return mean, mean, mean
    std = np.std(values, ddof=1)
    if std == 0:
        return mean, mean, mean
    t_val = stats.t.ppf(0.975, df=n - 1)
    half = t_val * std / np.sqrt(n)
    return mean, mean - half, mean + half


def get_score_label(fold, exp_Name, model_name, d_type):
    # get the raw scores and labels from the eval csvfile for the ROC PR curves
    df = pd.read_csv(
        multiview_result_path + "{}/{}/{}_{}_eval.csv".format(
            fold, exp_Name, model_name, d_type
        )
    )
    return df['pred_prob'], df['label']


def load_eval(fold, exp_Name, model_name, d_type):
    path = multiview_result_path + "{}/{}/{}_{}_eval.csv".format(
        fold, exp_Name, model_name, d_type
    )
    if not os.path.exists(path):
        print(f"[SKIP] eval file not found: {path}")
        return None
    df = pd.read_csv(path)
    return (
        df['pred_prob'].to_numpy(dtype=float),
        df['label'].to_numpy(dtype=int),
    )


def stratified_bootstrap_indices(labels, rng):
    """按类别分层有放回抽样，返回原始行索引。"""
    labels = np.asarray(labels).astype(int)
    idx0 = np.where(labels == 0)[0]
    idx1 = np.where(labels == 1)[0]

    parts = []
    if len(idx0) > 0:
        parts.append(rng.choice(idx0, size=len(idx0), replace=True))
    if len(idx1) > 0:
        parts.append(rng.choice(idx1, size=len(idx1), replace=True))

    if len(parts) == 0:
        return np.array([], dtype=int)

    idx = np.concatenate(parts)
    rng.shuffle(idx)
    return idx


def generate_roc_pr(exp_Name, model_name, colors):
    lw = 1
    text_size = 18

    types = ['train', 'valid', 'test']

    # 兼容只传入两个颜色的调用，自动补齐第三个颜色
    default_colors = ['#222222', '#1f77b4', 'r']
    colors = list(colors)
    if len(colors) < len(types):
        colors = colors + default_colors[len(colors):len(types)]

    plt.figure(figsize=(14, 6), dpi=720)

    # ============ ROC ============
    plt.subplot(1, 2, 1)
    mean_fpr = np.linspace(0, 1, 100)

    for i, d_type in enumerate(types):
        color = colors[i]
        tprs, aucs, cutoffs, sensitivities, specificities = [], [], [], [], []

        for fold in range(5):
            scores, labels = get_score_label(fold, exp_Name, model_name, d_type)
            fpr, tpr, thres = roc_curve(labels, scores, pos_label=1)
            AUC = auc(fpr, tpr)

            plt.plot(fpr, tpr, lw=lw / 2, alpha=0.15)

            interp_tpr = np.interp(mean_fpr, fpr, tpr)
            interp_tpr[0] = 0.0
            tprs.append(interp_tpr)
            aucs.append(AUC)

            cutoff = get_best_cutoff(labels, scores)
            precision, sensitivity, specificity, Acc, F1_score = get_sensitivity_specificity(
                labels, scores, cutoff
            )
            print(
                '{}: fold{}: {}: best cutoff={:.3f}, sensitivity={:.3f}, specificity={:.3f}'.format(
                    exp_Name, fold, d_type, cutoff, sensitivity, specificity
                )
            )
            cutoffs.append(cutoff)
            sensitivities.append(sensitivity)
            specificities.append(specificity)

        mean_tpr = np.mean(tprs, axis=0)
        mean_tpr[-1] = 1.0

        # 统一使用五折 AUC 的算术平均值，保证与表格一致
        mean_auc = np.mean(aucs)
        std_auc = np.std(aucs)

        plt.plot(
            mean_fpr,
            mean_tpr,
            color=color,
            label='{} AUC={:.3f}$\pm${:.3f}'.format(d_type, mean_auc, std_auc),
            lw=2,
            alpha=.8
        )

        std_tpr = np.std(tprs, axis=0)
        tprs_upper = np.minimum(mean_tpr + std_tpr, 1)
        tprs_lower = np.maximum(mean_tpr - std_tpr, 0)
        plt.fill_between(mean_fpr, tprs_lower, tprs_upper, color=color, alpha=.2)

        print(
            '{}: {}: mean best cutoff={:.3f}$\pm${:.3f}, '
            'mean sensitivity={:.3f}$\pm${:.3f}, mean specificity={:.3f}$\pm${:.3f}'.format(
                exp_Name,
                d_type,
                np.mean(cutoffs, axis=0),
                np.std(cutoffs),
                np.mean(sensitivities, axis=0),
                np.std(sensitivities),
                np.mean(specificities, axis=0),
                np.std(specificities)
            )
        )

    plt.plot([0, 1], [0, 1], 'k--', lw=lw)
    plt.xlim(-0.05, 1.05)
    plt.ylim(-0.05, 1.05)

    legend_properties = {'weight': 'bold', 'size': 12}
    plt.xlabel('False Positive Rate', fontsize=text_size, fontweight='bold')
    plt.ylabel('True Positive Rate', fontsize=text_size, fontweight='bold')
    plt.tick_params(axis='both', which='major', labelsize=16)
    plt.legend(loc="lower right", prop=legend_properties)

    # ============ PR ============
    plt.subplot(1, 2, 2)
    mean_rc = np.linspace(0, 1, 100)

    for i, d_type in enumerate(types):
        color = colors[i]
        prs, aucs = [], []
        labels = None

        for fold in range(5):
            scores, labels = get_score_label(fold, exp_Name, model_name, d_type)
            pr, rc, thres = precision_recall_curve(labels, scores, pos_label=1)
            pr, rc = pr[::-1], rc[::-1]
            AUC = average_precision_score(labels, scores, pos_label=1)

            plt.plot(rc, pr, lw=lw / 2, alpha=0.15)

            interp_pr = np.interp(mean_rc, rc, pr)
            prs.append(interp_pr)
            aucs.append(AUC)

        mean_pr = np.mean(prs, axis=0)
        mean_auc = np.mean(aucs)
        std_auc = np.std(aucs)

        plt.plot(
            mean_rc,
            mean_pr,
            color=color,
            label='{} AP={:.3f}$\pm${:.3f}'.format(d_type, mean_auc, std_auc),
            lw=2,
            alpha=.8
        )

        count = collections.Counter(labels)
        total = count[1] + count[0]
        ratio = count[1] / total if total > 0 else 0.0
        plt.plot([0, 1], [ratio, ratio], 'k--', lw=lw)

        std_pr = np.std(prs, axis=0)
        prs_upper = np.minimum(mean_pr + std_pr, 1)
        prs_lower = np.maximum(mean_pr - std_pr, 0)
        plt.fill_between(mean_rc, prs_lower, prs_upper, color=color, alpha=.2)

    legend_properties = {'weight': 'bold', 'size': 12}
    plt.yticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    plt.xlim(-0.05, 1.05)
    plt.ylim(-0.05, 1.05)
    plt.xlabel('Recall', fontsize=text_size, fontweight='bold')
    plt.ylabel('Precision', fontsize=text_size, fontweight='bold')
    plt.tick_params(axis='both', which='major', labelsize=16)
    plt.legend(loc="upper right", prop=legend_properties)

    if not os.path.exists(multiview_result_path + "{}/".format(exp_Name)):
        os.makedirs(multiview_result_path + "{}/".format(exp_Name))

    plt.savefig(
        multiview_result_path + "{}/{}_ROC_PR.png".format(exp_Name, model_name),
        bbox_inches='tight'
    )
    plt.clf()
    plt.close()
    return


def generate_loss_curve(exp_Name, model_name, colors):
    lw = 1
    text_size = 18

    types = ['train', 'valid']

    colors = list(colors)
    if len(colors) < len(types):
        colors = colors + ['#1f77b4'][:len(types) - len(colors)]

    plt.figure(figsize=(14, 6), dpi=720)
    plt.subplot(1, 2, 1)

    for i, d_type in enumerate(types):
        color = colors[i]
        loss_5folds = []

        for fold in range(5):
            loss_path = multiview_result_path + "{}/{}/{}_{}_loss.csv".format(
                fold, exp_Name, model_name, d_type
            )
            if not os.path.exists(loss_path):
                print(f"[SKIP] loss file not found: {loss_path}")
                continue

            loss = pd.read_csv(loss_path)['loss'].values
            loss_5folds.append(loss)

        if len(loss_5folds) == 0:
            continue

        # 不同 fold 的 early stopping 长度可能不同，按最短长度截断后求均值
        min_len = min(len(x) for x in loss_5folds)
        mean_loss = np.mean([x[:min_len] for x in loss_5folds], axis=0)

        plt.plot(
            np.arange(0, len(mean_loss)),
            mean_loss,
            color=color,
            label=d_type,
            lw=lw,
            alpha=.8
        )

    legend_properties = {'weight': 'bold', 'size': 12}
    plt.xlabel('Epoch', fontsize=text_size, fontweight='bold')
    plt.ylabel('Logloss', fontsize=text_size, fontweight='bold')
    plt.tick_params(axis='both', which='major', labelsize=16)
    plt.legend(loc="upper right", prop=legend_properties)

    plt.savefig(
        multiview_result_path + "{}/{}_Loss_Curve.png".format(exp_Name, model_name),
        bbox_inches='tight'
    )
    plt.clf()
    plt.close()
    return


def generate_sens_speci(exp_Name, model_name, f, n_boot=1000, seed=42):
    """
    每一折：
      1) 用 valid_eval.csv 的 Youden 最佳阈值；
      2) 固定该阈值，应用到对应 test_eval.csv；
      3) 5 折 test 指标取平均作为点估计；
      4) 对 5 折 test 做共享索引的分层 Bootstrap，阈值固定不重新优化。
    """
    metric_names = [
        'AUC', 'AP', 'precision', 'sensitivity',
        'specificity', 'Acc', 'F1_score'
    ]

    folds = []
    for fold in range(5):
        valid_data = load_eval(fold, exp_Name, model_name, 'valid')
        test_data = load_eval(fold, exp_Name, model_name, 'test')

        if valid_data is None or test_data is None:
            print(f"[SKIP] incomplete valid/test files: {exp_Name}, {model_name}, fold{fold}")
            return

        val_scores, val_labels = valid_data
        test_scores, test_labels = test_data

        # 用 valid 确定 Youden 最佳阈值
        cutoff = get_best_cutoff(val_labels, val_scores)

        folds.append({
            'fold': fold,
            'cutoff': cutoff,
            'test_scores': test_scores,
            'test_labels': test_labels,
        })

    # 共享 Bootstrap 索引要求 5 折 test_eval 的行数、标签顺序一致
    base_labels = folds[0]['test_labels']
    for i, fd in enumerate(folds[1:], start=1):
        if (
            len(fd['test_labels']) != len(base_labels)
            or not np.array_equal(fd['test_labels'], base_labels)
        ):
            print(
                f"[SKIP] test labels are not aligned across folds: "
                f"{exp_Name}, {model_name}, fold{i}"
            )
            return

    # ============ 点估计：5 折 test 指标算术平均 ============
    fold_metrics = []
    for fd in folds:
        m = compute_metrics_at_threshold(
            fd['test_labels'], fd['test_scores'], fd['cutoff']
        )
        AUC, AP = compute_auc_ap(fd['test_labels'], fd['test_scores'])
        m['AUC'] = AUC
        m['AP'] = AP
        fold_metrics.append(m)

    point = {
        k: float(np.mean([m[k] for m in fold_metrics]))
        for k in metric_names
    }

    # ============ 分层 Bootstrap：5 折共享同一组重抽样索引 ============
    rng = np.random.default_rng(seed)
    boot_values = {k: [] for k in metric_names}

    for _ in range(n_boot):
        idx = stratified_bootstrap_indices(base_labels, rng)

        per_fold_metrics = []
        for fd in folds:
            y_boot = fd['test_labels'][idx]
            s_boot = fd['test_scores'][idx]

            # 阈值固定为 valid 得到的 cutoff，不重新优化
            m = compute_metrics_at_threshold(y_boot, s_boot, fd['cutoff'])
            AUC, AP = compute_auc_ap(y_boot, s_boot)
            m['AUC'] = AUC
            m['AP'] = AP
            per_fold_metrics.append(m)

        for k in metric_names:
            boot_values[k].append(
                np.mean([m[k] for m in per_fold_metrics])
            )

    # ============ 输出 CSV 行 ============
    out = [exp_Name, model_name, 'test']
    for k in metric_names:
        low, high = np.percentile(boot_values[k], [2.5, 97.5])
        out.extend([
            f"{point[k]:.3f}",
            f"{low:.3f}",
            f"{high:.3f}",
        ])

    print(','.join(out), file=f)


def generate_dataset(exp_Name, model_name, f):
    # generate_roc_pr(exp_Name, model_name, ['#222222', '#1f77b4', 'r'])
    generate_sens_speci(exp_Name, model_name, f)
    # generate_loss_curve(exp_Name, model_name, ['#222222', '#1f77b4'])


if __name__ == "__main__":
    f = open(multiview_result_path + "Sensi_Speci_ALL.csv", "w")

    header_str = (
        "exp_Name,model_name,d_type,"
        "AUC,AUC_CI_low,AUC_CI_high,"
        "AP,AP_CI_low,AP_CI_high,"
        "precision,precision_CI_low,precision_CI_high,"
        "sensitivity,sensitivity_CI_low,sensitivity_CI_high,"
        "specificity,specificity_CI_low,specificity_CI_high,"
        "Acc,Acc_CI_low,Acc_CI_high,"
        "F1_score,F1_score_CI_low,F1_score_CI_high"
    )
    print(header_str, file=f)

    exp_names = [
        'ALL_cluster12_vs_0', 'ALL_cluster1_vs_0', 'ALL_cluster2_vs_0',
        'Male_cluster12_vs_0', 'Male_cluster1_vs_0', 'Male_cluster2_vs_0',
        'Female_cluster12_vs_0', 'Female_cluster1_vs_0', 'Female_cluster2_vs_0',
        'BMI_cluster12_vs_0', 'BMI_cluster1_vs_0', 'BMI_cluster2_vs_0',
        'BMI_Male_cluster12_vs_0', 'BMI_Male_cluster1_vs_0', 'BMI_Male_cluster2_vs_0',
        'BMI_Female_cluster12_vs_0', 'BMI_Female_cluster1_vs_0', 'BMI_Female_cluster2_vs_0',
        'Chronic_cluster12_vs_0', 'Chronic_cluster1_vs_0', 'Chronic_cluster2_vs_0',
        'Chronic_Male_cluster12_vs_0', 'Chronic_Male_cluster1_vs_0', 'Chronic_Male_cluster2_vs_0',
        'Chronic_Female_cluster12_vs_0', 'Chronic_Female_cluster1_vs_0', 'Chronic_Female_cluster2_vs_0'
    ]

    model_names = [
        'Hae_Bio', 'covr10', 'Hae_Bio_covr10',
        'Top19', 'Top19_covr10', 'Top19_covr3',
        'Hae_Bio_PRS', 'covr10_PRS', 'Hae_Bio_covr10_PRS',
        'Top19_PRS', 'Top19_covr10_PRS', 'Top19_covr3_PRS'
    ]

    for exp in exp_names:
        for model in model_names:
            print(exp, model)
            generate_dataset(exp, model, f)

    f.close()