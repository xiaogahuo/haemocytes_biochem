import shap
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *


# 设置 matplotlib 使用无显示后端
import matplotlib
matplotlib.use('Agg')

def get_topN_reason(exp_Name, feature_importance, cols, model_name, top_num=20):
    feature_importance_dict = {f: i for i, f in zip(feature_importance, cols)}
    new_dict = dict(sorted(feature_importance_dict.items(), key=lambda e: e[1], reverse=True))
    
    # 确保保存路径存在
    save_dir = os.path.join(multiview_result_path, exp_Name)
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)
        
    with open(os.path.join(save_dir, f"{model_name}_SHAP.csv"), "w") as f:
        print("key,value", file=f)
        for k, v in new_dict.items():
            if top_num > 0:
                print(f"{k},{v}", file=f)
                top_num -= 1
            else:
                break

def plot_shap(exp_Name, model_name, cols):
    # 读取数据并检查文件是否存在
    shap_values, X_valid = [], []
    for fold in range(5):
        data_dir = os.path.join(data_path, "cross_valid", str(fold), exp_Name)
        valid = pd.read_csv(os.path.join(data_dir, "X_valid.csv"), usecols=cols)[cols]
        X_valid.append(valid)
        shap_result = np.load(multiview_result_path + "{}/{}/{}_valid_shap.npy".format(fold, exp_Name, model_name))
        shap_values.append(shap_result)

    X_valid = pd.concat(X_valid, ignore_index=True, axis=0)
    shap_values = np.concatenate(shap_values, axis=0)

    # 绘制 SHAP 图像
    plt.figure(figsize=(20, 8), dpi=720)
    plt.subplot(1, 2, 1)

    shap.plots.violin(shap_values, features=X_valid, feature_names=cols, plot_type="layered_violin", show=False, max_display=20)
    plt.xlabel('SHAP value')
    plt.subplot(1, 2, 2)
    shap.summary_plot(shap_values, features=X_valid, feature_names=cols, plot_type="bar", show=False, max_display=20)
    plt.xlabel('Mean(|SHAP|)')
    
    # 确保图片保存路径存在
    save_dir = os.path.join(multiview_result_path, exp_Name)
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)
    plt.savefig(os.path.join(save_dir, f"{model_name}_SHAP.png"), dpi=720)
    plt.clf()  # 清除图形

    # 计算特征重要性并保存
    feature_importance = np.absolute(shap_values).mean(axis=0)
    get_topN_reason(exp_Name, feature_importance, cols, model_name, top_num=len(cols))


if __name__ == '__main__':
    pass
