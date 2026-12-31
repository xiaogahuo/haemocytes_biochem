from catboost import CatBoostClassifier
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *
import csv
import shap
from plot_shap import plot_shap


def run_cat(exp_Name, model_name, cols, cat_features, n_estimators):
    for fold in range(5):
        fold_dir = data_path + "cross_valid/{}/{}/".format(fold, exp_Name)
        heldout_dir = data_path + "cross_valid/heldout_test/{}/".format(exp_Name)

        # 检查数据文件是否存在（部分小数据集可能因样本不足而被跳过）
        if not (os.path.exists(fold_dir + "X_train.csv")
                and os.path.exists(fold_dir + "X_valid.csv")
                and os.path.exists(heldout_dir + "X_test.csv")):
            print(f"[SKIP] fold {fold} for {exp_Name}: data files not found")
            continue

        # ============ 读取三个数据集 ============
        X_train = pd.read_csv(fold_dir + "X_train.csv")[cols]
        X_valid = pd.read_csv(fold_dir + "X_valid.csv")[cols]
        X_test = pd.read_csv(heldout_dir + "X_test.csv")[cols]

        # 注意：10.split_dataset.py 中 y 的列名为 'label'（不是 final_cluster）
        y_train = pd.read_csv(fold_dir + "y_train.csv")['label']
        y_valid = pd.read_csv(fold_dir + "y_valid.csv")['label']
        y_test = pd.read_csv(heldout_dir + "y_test.csv")['label']

        if not os.path.exists(multiview_result_path + "{}/{}/".format(fold, exp_Name)):
            os.makedirs(multiview_result_path + "{}/{}/".format(fold, exp_Name))

        # ============ 类别权重 ============
        count_0 = (y_train == 0).sum()
        count_1 = (y_train == 1).sum()
        if count_1 == 0:
            print(f"[SKIP] fold {fold} for {exp_Name}: no positive samples in train")
            continue
        ratio = int(count_0 / count_1)
        print(f"class_weights: {ratio}")
        class_weights = {NC: 1, MDD: ratio}

        # ============ 模型训练 ============
        model = CatBoostClassifier(
            subsample=0.55, learning_rate=0.02, max_depth=5, eval_metric='F1',
            loss_function='Logloss', cat_features=cat_features,
            n_estimators=n_estimators, class_weights=class_weights
        )
        # 重新计算 cat_features（与原逻辑一致）
        cat_features = [col for col in cols if col in cat_cols]

        # 用 validation set 做 early stopping（test 集仅用于最终评估）
        model.fit(
            X_train, y_train,
            cat_features=cat_features,
            eval_set=(X_valid, y_valid),
            use_best_model=True,
            verbose=False
        )

        # ============ loss：train / valid 来自训练过程 ============
        results = model.get_evals_result()
        train_loss = results['learn']['Logloss']
        valid_loss = results['validation']['Logloss']

        pd.DataFrame({'loss': train_loss}).to_csv(
            multiview_result_path + "{}/{}/{}_train_loss.csv".format(fold, exp_Name, model_name),
            index=None
        )
        pd.DataFrame({'loss': valid_loss}).to_csv(
            multiview_result_path + "{}/{}/{}_valid_loss.csv".format(fold, exp_Name, model_name),
            index=None
        )

        # ============ eval：三个数据集分别保存预测结果 ============
        for ds_name, X, y in [('train', X_train, y_train),
                              ('valid', X_valid, y_valid),
                              ('test', X_test, y_test)]:
            pred_prob = model.predict_proba(X)
            df_eval = pd.DataFrame()
            df_eval['label'] = y.values
            df_eval['pred_prob'] = pred_prob[:, 1]
            df_eval['pred_label'] = model.predict(X)
            df_eval.to_csv(
                multiview_result_path + "{}/{}/{}_{}_eval.csv".format(fold, exp_Name, model_name, ds_name),
                index=None
            )

        # ============ SHAP（在 held-out test 上） ============
        explainer = shap.TreeExplainer(model)
        shap_values = explainer.shap_values(X_valid)
        np.save(
            multiview_result_path + "{}/{}/{}_valid_shap.npy".format(fold, exp_Name, model_name),
            shap_values
        )


def run(exp_Name, model_name, cols, cat_features, n_estimators):
    print(f"exp_Name: {exp_Name}, model_name: {model_name}, cols: {cols}, cat_features: {cat_features}, n_estimators: {n_estimators}")
    run_cat(exp_Name, model_name, cols, cat_features, n_estimators)
    plot_shap(exp_Name, model_name, cols)


if __name__ == '__main__':
    exps = ['ALL_cluster12_vs_0', 'ALL_cluster1_vs_0', 'ALL_cluster2_vs_0']
    for exp_Name in exps:
        run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)
        run(exp_Name, 'covr10', covr10, cat_cols, 500)
        run(exp_Name, 'Hae_Bio_covr10', Hae_Bio + covr10, cat_cols, 500)
        run(exp_Name, 'Top19', Top19, None, 500)
        run(exp_Name, 'Top19_covr10', Top19 + covr10, cat_cols, 500)
        run(exp_Name, 'Top19_covr3', Top19 + covr3, ['BMI_cate', 'Sex_cate'], 500)

        run(exp_Name, 'Hae_Bio_PRS', Hae_Bio + ['PRS_Score_5e-02'], None, 500)
        run(exp_Name, 'covr10_PRS', covr10 + ['PRS_Score_5e-02'], cat_cols, 500)
        run(exp_Name, 'Hae_Bio_covr10_PRS', Hae_Bio + covr10 + ['PRS_Score_5e-02'], cat_cols, 500)
        run(exp_Name, 'Top19_PRS', Top19 + ['PRS_Score_5e-02'], None, 500)
        run(exp_Name, 'Top19_covr10_PRS', Top19 + covr10 + ['PRS_Score_5e-02'], cat_cols, 500)
        run(exp_Name, 'Top19_covr3_PRS', Top19 + covr3 + ['PRS_Score_5e-02'], ['BMI_cate', 'Sex_cate'], 500)


    # exps = ['Male_cluster12_vs_0', 'Male_cluster1_vs_0', 'Male_cluster2_vs_0',
    #             'Female_cluster12_vs_0', 'Female_cluster1_vs_0', 'Female_cluster2_vs_0']
    # covr10_no_Gender, cat_no_Gender, covr3_no_Gender = covr10.copy(), cat_cols.copy(), covr3.copy()
    # covr10_no_Gender.remove('Sex_cate'), cat_no_Gender.remove('Sex_cate'), covr3_no_Gender.remove('Sex_cate')
    # for exp_Name in exps:
    #     run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)
    #     run(exp_Name, 'covr10', covr10_no_Gender, cat_no_Gender, 500)
    #     run(exp_Name, 'Hae_Bio_covr10', Hae_Bio + covr10_no_Gender, cat_no_Gender, 500)
    #     run(exp_Name, 'Top19', Top19, None, 500)
    #     run(exp_Name, 'Top19_covr10', Top19 + covr10_no_Gender, cat_no_Gender, 500)
    #     run(exp_Name, 'Top19_covr3', Top19 + covr3_no_Gender, ['BMI_cate'], 500)
    #
    #     run(exp_Name, 'Hae_Bio_PRS', Hae_Bio + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'covr10_PRS', covr10_no_Gender + ['PRS_Score_5e-02'], cat_no_Gender, 500)
    #     run(exp_Name, 'Hae_Bio_covr10_PRS', Hae_Bio + covr10_no_Gender + ['PRS_Score_5e-02'], cat_no_Gender, 500)
    #     run(exp_Name, 'Top19_PRS', Top19 + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'Top19_covr10_PRS', Top19 + covr10_no_Gender + ['PRS_Score_5e-02'], cat_no_Gender, 500)
    #     run(exp_Name, 'Top19_covr3_PRS', Top19 + covr3_no_Gender + ['PRS_Score_5e-02'], ['BMI_cate'], 500)
    #
    #
    # exps = ['BMI_cluster12_vs_0', 'BMI_cluster1_vs_0', 'BMI_cluster2_vs_0']
    # covr10_no_BMI, cat_no_BMI, covr3_no_BMI = covr10.copy(), cat_cols.copy(), covr3.copy()
    # covr10_no_BMI.remove('BMI_cate'), cat_no_BMI.remove('BMI_cate'), covr3_no_BMI.remove('BMI_cate')
    # for exp_Name in exps:
    #     run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)
    #     run(exp_Name, 'covr10', covr10_no_BMI, cat_no_BMI, 500)
    #     run(exp_Name, 'Hae_Bio_covr10', Hae_Bio + covr10_no_BMI, cat_no_BMI, 500)
    #     run(exp_Name, 'Top19', Top19, None, 500)
    #     run(exp_Name, 'Top19_covr10', Top19 + covr10_no_BMI, cat_no_BMI, 500)
    #     run(exp_Name, 'Top19_covr3', Top19 + covr3_no_BMI, ['Sex_cate'], 500)
    #
    #     run(exp_Name, 'Hae_Bio_PRS', Hae_Bio + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'covr10_PRS', covr10_no_BMI + ['PRS_Score_5e-02'], cat_no_BMI, 500)
    #     run(exp_Name, 'Hae_Bio_covr10_PRS', Hae_Bio + covr10_no_BMI + ['PRS_Score_5e-02'], cat_no_BMI, 500)
    #     run(exp_Name, 'Top19_PRS', Top19 + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'Top19_covr10_PRS', Top19 + covr10_no_BMI + ['PRS_Score_5e-02'], cat_no_BMI, 500)
    #     run(exp_Name, 'Top19_covr3_PRS', Top19 + covr3_no_BMI + ['PRS_Score_5e-02'], ['Sex_cate'], 500)
    #
    # exps = ['BMI_Male_cluster12_vs_0', 'BMI_Male_cluster1_vs_0', 'BMI_Male_cluster2_vs_0',
    #         'BMI_Female_cluster12_vs_0', 'BMI_Female_cluster1_vs_0', 'BMI_Female_cluster2_vs_0']
    # covr10_no_BMI_Sex, cat_no_BMI_Sex, covr3_no_BMI_Sex = covr10.copy(), cat_cols.copy(), covr3.copy()
    # covr10_no_BMI_Sex.remove('BMI_cate'), cat_no_BMI_Sex.remove('BMI_cate'), covr3_no_BMI_Sex.remove('BMI_cate')
    # covr10_no_BMI_Sex.remove('Sex_cate'), cat_no_BMI_Sex.remove('Sex_cate'), covr3_no_BMI_Sex.remove('Sex_cate')
    # for exp_Name in exps:
    #     run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)
    #     run(exp_Name, 'covr10', covr10_no_BMI_Sex, cat_no_BMI_Sex, 500)
    #     run(exp_Name, 'Hae_Bio_covr10', Hae_Bio + covr10_no_BMI_Sex, cat_no_BMI_Sex, 500)
    #     run(exp_Name, 'Top19', Top19, None, 500)
    #     run(exp_Name, 'Top19_covr10', Top19 + covr10_no_BMI_Sex, cat_no_BMI_Sex, 500)
    #     run(exp_Name, 'Top19_covr3', Top19 + covr3_no_BMI_Sex, None, 500)
    #
    #     run(exp_Name, 'Hae_Bio_PRS', Hae_Bio + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'covr10_PRS', covr10_no_BMI_Sex + ['PRS_Score_5e-02'], cat_no_BMI_Sex, 500)
    #     run(exp_Name, 'Hae_Bio_covr10_PRS', Hae_Bio + covr10_no_BMI_Sex + ['PRS_Score_5e-02'], cat_no_BMI_Sex, 500)
    #     run(exp_Name, 'Top19_PRS', Top19 + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'Top19_covr10_PRS', Top19 + covr10_no_BMI_Sex + ['PRS_Score_5e-02'], cat_no_BMI_Sex, 500)
    #     run(exp_Name, 'Top19_covr3_PRS', Top19 + covr3_no_BMI_Sex + ['PRS_Score_5e-02'], None, 500)
    #
    #
    # exps = ['Chronic_cluster12_vs_0', 'Chronic_cluster1_vs_0', 'Chronic_cluster2_vs_0']
    # covr10_no_Chronic = covr10.copy()
    # covr10_no_Chronic.remove('chronic_num')
    # for exp_Name in exps:
    #     run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)
    #     run(exp_Name, 'covr10', covr10_no_Chronic, cat_cols, 500)
    #     run(exp_Name, 'Hae_Bio_covr10', Hae_Bio + covr10_no_Chronic, cat_cols, 500)
    #     run(exp_Name, 'Top19', Top19, None, 500)
    #     run(exp_Name, 'Top19_covr10', Top19 + covr10_no_Chronic, cat_cols, 500)
    #     run(exp_Name, 'Top19_covr3', Top19 + covr3, ['BMI_cate', 'Sex_cate'], 500)
    #
    #     run(exp_Name, 'Hae_Bio_PRS', Hae_Bio + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'covr10_PRS', covr10_no_Chronic + ['PRS_Score_5e-02'], cat_cols, 500)
    #     run(exp_Name, 'Hae_Bio_covr10_PRS', Hae_Bio + covr10_no_Chronic + ['PRS_Score_5e-02'], cat_cols, 500)
    #     run(exp_Name, 'Top19_PRS', Top19 + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'Top19_covr10_PRS', Top19 + covr10_no_Chronic + ['PRS_Score_5e-02'], cat_cols, 500)
    #     run(exp_Name, 'Top19_covr3_PRS', Top19 + covr3 + ['PRS_Score_5e-02'], ['BMI_cate', 'Sex_cate'], 500)
    #
    #
    # exps = ['Chronic_Male_cluster12_vs_0', 'Chronic_Male_cluster1_vs_0', 'Chronic_Male_cluster2_vs_0',
    #         'Chronic_Female_cluster12_vs_0', 'Chronic_Female_cluster1_vs_0', 'Chronic_Female_cluster2_vs_0']
    # covr10_no_Chronic_Sex, cat_no_Sex, covr3_no_Sex = covr10.copy(), cat_cols.copy(), covr3.copy()
    # covr10_no_Chronic_Sex.remove('Sex_cate'), cat_no_Sex.remove('Sex_cate'), covr3_no_Sex.remove('Sex_cate')
    # covr10_no_Chronic_Sex.remove('chronic_num')
    # for exp_Name in exps:
    #     run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)
    #     run(exp_Name, 'covr10', covr10_no_Chronic_Sex, cat_no_Sex, 500)
    #     run(exp_Name, 'Hae_Bio_covr10', Hae_Bio + covr10_no_Chronic_Sex, cat_no_Sex, 500)
    #     run(exp_Name, 'Top19', Top19, None, 500)
    #     run(exp_Name, 'Top19_covr10', Top19 + covr10_no_Chronic_Sex, cat_no_Sex, 500)
    #     run(exp_Name, 'Top19_covr3', Top19 + covr3_no_Sex, ['BMI_cate'], 500)
    #
    #     run(exp_Name, 'Hae_Bio_PRS', Hae_Bio + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'covr10_PRS', covr10_no_Chronic_Sex + ['PRS_Score_5e-02'], cat_no_Sex, 500)
    #     run(exp_Name, 'Hae_Bio_covr10_PRS', Hae_Bio + covr10_no_Chronic_Sex + ['PRS_Score_5e-02'], cat_no_Sex, 500)
    #     run(exp_Name, 'Top19_PRS', Top19 + ['PRS_Score_5e-02'], None, 500)
    #     run(exp_Name, 'Top19_covr10_PRS', Top19 + covr10_no_Chronic_Sex + ['PRS_Score_5e-02'], cat_no_Sex, 500)
    #     run(exp_Name, 'Top19_covr3_PRS', Top19 + covr3_no_Sex + ['PRS_Score_5e-02'], ['BMI_cate'], 500)
