from functools import reduce
import pandas as pd
from sklearn.model_selection import train_test_split, StratifiedKFold
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *


def cross_valid_exp(df, dataset_Name):
    # 创建 StratifiedKFold 对象，设置折数为 5
    skf = StratifiedKFold(n_splits=5, random_state=42, shuffle=True)

    all_cols=Hae_Bio+covr10+['PRS_Score_5e-02']
    X, y = df[all_cols], df['final_cluster']
    # 使用 StratifiedKFold 对象的 split 方法进行数据集划分
    for fold, (train_index, test_index) in enumerate(skf.split(X, y)):
        if not os.path.exists(data_path + "cross_valid/{}/{}/".format(fold, dataset_Name)):
            os.makedirs(data_path + "cross_valid/{}/{}/".format(fold, dataset_Name))
        # print("TRAIN:", train_index, "TEST:", test_index)
        X_train, X_test = X.loc[train_index], X.loc[test_index]
        y_train, y_test = y.loc[train_index], y.loc[test_index]
        X_train.to_csv(data_path + "cross_valid/{}/{}/X_train.csv".format(fold, dataset_Name), index=None)
        y_train.to_csv(data_path + "cross_valid/{}/{}/y_train.csv".format(fold, dataset_Name), index=None)
        X_test.to_csv(data_path + "cross_valid/{}/{}/X_test.csv".format(fold, dataset_Name), index=None)
        y_test.to_csv(data_path + "cross_valid/{}/{}/y_test.csv".format(fold, dataset_Name), index=None)


if __name__ == '__main__':
    subtype_num = 2
    df_Y = load_final_cluster('Hae_Bio_0.0', subtype_num)
    df_MDD = pd.read_csv(data_path + "Diag_MDD-0.0.csv", low_memory=False)
    df_MDD = pd.merge(df_MDD, df_Y, on='eid', how='inner')
    df_MDD['final_cluster'] = df_MDD['final_cluster'].replace({1: 1, 2: 0})

    cross_valid_exp(df_MDD.copy(), 'Hae_Bio_cluster1_vs_2')

    


 