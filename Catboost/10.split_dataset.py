from functools import reduce
import pandas as pd
from sklearn.model_selection import train_test_split, StratifiedKFold
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *


ALL_COLS = Hae_Bio + covr10 + ['PRS_Score_5e-02']

def build_xy(base_df, clu_list, hc_list):
    """
    从 base_df 中提取指定病例组和对照组，并生成二分类标签：
    clu_list -> label = 1
    hc_list  -> label = 0
    """
    df_case = base_df[base_df['final_cluster'].isin(clu_list)].copy()
    df_ctrl = base_df[base_df['final_cluster'].isin(hc_list)].copy()

    df_case['label'] = 1
    df_ctrl['label'] = 0

    df_sub = pd.concat([df_case, df_ctrl], ignore_index=True)

    X = df_sub[ALL_COLS].copy()
    y = df_sub['label'].astype(int).copy()
    return X, y

def cross_valid_exp(dev_df, test_df, dataset_Name, clu_list, hc_list):
    """
    对统一 Development set 做 5 折分层交叉验证；
    对统一 Held-out Test set 提取独立测试集。
    """
    X_dev, y_dev = build_xy(dev_df, clu_list, hc_list)
    X_heldout, y_heldout = build_xy(test_df, clu_list, hc_list)

    dev_counts = y_dev.value_counts().to_dict()
    test_counts = y_heldout.value_counts().to_dict()
    stats = {
        '实验名称': dataset_Name,
        'Development_Label0数量': int(dev_counts.get(0, 0)),
        'Development_Label1数量': int(dev_counts.get(1, 0)),
        'Test_Label0数量': int(test_counts.get(0, 0)),
        'Test_Label1数量': int(test_counts.get(1, 0)),
    }

    print("\n==========", dataset_Name, "==========")
    print("Development:", X_dev.shape, "label counts:", dev_counts)
    print("Held-out Test:", X_heldout.shape, "label counts:", test_counts)

    # 保存独立留出测试集
    heldout_dir = os.path.join(data_path, "cross_valid", "heldout_test", dataset_Name)
    os.makedirs(heldout_dir, exist_ok=True)

    X_heldout.to_csv(os.path.join(heldout_dir, "X_test.csv"), index=False)
    y_heldout.to_frame().to_csv(os.path.join(heldout_dir, "y_test.csv"), index=False)

    # Development set 做 5 折
    if len(y_dev) == 0 or y_dev.nunique() < 2:
        print(f"[SKIP] {dataset_Name}: Development set 类别不足，无法做 StratifiedKFold")
        return

    min_class_count = y_dev.value_counts().min()
    if min_class_count < 5:
        print(f"[SKIP] {dataset_Name}: Development set 最小类别样本数={min_class_count} < 5，无法做 5 折")
        return

    skf = StratifiedKFold(n_splits=5, random_state=42, shuffle=True)

    for fold, (train_index, val_index) in enumerate(skf.split(X_dev, y_dev)):
        fold_dir = os.path.join(data_path, "cross_valid", str(fold), dataset_Name)
        os.makedirs(fold_dir, exist_ok=True)

        X_train = X_dev.iloc[train_index].copy()
        y_train = y_dev.iloc[train_index].copy()

        # 折内验证集
        X_val = X_dev.iloc[val_index].copy()
        y_val = y_dev.iloc[val_index].copy()

        X_train.to_csv(os.path.join(fold_dir, "X_train.csv"), index=False)
        y_train.to_frame().to_csv(os.path.join(fold_dir, "y_train.csv"), index=False)

        X_val.to_csv(os.path.join(fold_dir, "X_valid.csv"), index=False)
        y_val.to_frame().to_csv(os.path.join(fold_dir, "y_valid.csv"), index=False)

        print(
            f"fold {fold}: train={X_train.shape}, val={X_val.shape}, "
            f"train labels={y_train.value_counts().to_dict()}, "
            f"val labels={y_val.value_counts().to_dict()}"
        )
    return stats


if __name__ == '__main__':
    subtype_num = 2
    df_Y = load_final_cluster('Hae_Bio_0.0', subtype_num)
    df_MDD = pd.read_csv(data_path + "Diag_MDD-0.0_Not_Fill_NA.csv", low_memory=False)
    df_MDD = pd.merge(df_MDD, df_Y, on='eid', how='inner')
    print(df_MDD.columns.tolist())

    df_NC = pd.read_csv(data_path + "Diag_NC-0.0_Not_Fill_NA.csv", low_memory=False)
    df_NC['final_cluster'] = 0
    df = pd.concat([df_MDD, df_NC], ignore_index=True)

    # 按原始分组 final_cluster 和性别 Sex_cate 分层，做一次 7:3 划分
    df['strata'] = (df['final_cluster'].astype(str) + '_' + df['Sex_cate'].astype(str))

    development_df, test_df = train_test_split(
        df,
        test_size=0.30,
        random_state=42,
        stratify=df['strata']
    )

    development_df = development_df.reset_index(drop=True)
    test_df = test_df.reset_index(drop=True)

    assert set(development_df['eid']).isdisjoint(set(test_df['eid'])), \
        "Development 和 Test 中存在重叠 eid"
    assert len(development_df) + len(test_df) == len(df), \
        "Development + Test 样本数不等于总样本数"

    #27 个实验：9 个人群组 × 3 个分类任务
    groups = [
        ('ALL', lambda d: pd.Series(True, index=d.index)),
        ('Male', lambda d: d['Sex_cate'] == 'L2_Male'),
        ('Female', lambda d: d['Sex_cate'] == 'L1_Female'),
        ('BMI', lambda d: d['BMI_cate'].isin(['BMI1', 'BMI3'])),
        ('BMI_Male', lambda d: d['BMI_cate'].isin(['BMI1', 'BMI3']) & (d['Sex_cate'] == 'L2_Male')),
        ('BMI_Female', lambda d: d['BMI_cate'].isin(['BMI1', 'BMI3']) & (d['Sex_cate'] == 'L1_Female')),
        ('Chronic', lambda d: d['chronic_num'] == 0),
        ('Chronic_Male', lambda d: (d['chronic_num'] == 0) & (d['Sex_cate'] == 'L2_Male')),
        ('Chronic_Female', lambda d: (d['chronic_num'] == 0) & (d['Sex_cate'] == 'L1_Female')),
    ]

    tasks = [
        ('cluster12_vs_0', [1, 2], [0]),
        ('cluster1_vs_0', [1], [0]),
        ('cluster2_vs_0', [2], [0]),
    ]

    stats_list = []
    for group_name, mask_func in groups:
        dev_group = development_df[mask_func(development_df)].copy()
        test_group = test_df[mask_func(test_df)].copy()

        for task_name, clu_list, hc_list in tasks:
            dataset_Name = f"{group_name}_{task_name}"
            stats = cross_valid_exp(
                dev_group,
                test_group,
                dataset_Name,
                clu_list,
                hc_list
            )
            stats_list.append(stats)

    stats_df = pd.DataFrame(stats_list, columns=[
        '实验名称',
        'Development_Label0数量',
        'Development_Label1数量',
        'Test_Label0数量',
        'Test_Label1数量',
    ])
    stats_path = os.path.join(result_path, "Catboost_samples_statistics.xlsx")
    os.makedirs(result_path, exist_ok=True)
    stats_df.to_excel(stats_path, index=False)
    print("\n样本量统计已保存到:", stats_path)
    print(stats_df.to_string(index=False))

    


 