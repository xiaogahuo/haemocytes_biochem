from catboost import CatBoostClassifier
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *
import csv
import shap


def run_cat(exp_Name, model_name, cols, cat_features, n_estimators):
    for fold in range(5):
        X_train = pd.read_csv(data_path + "cross_valid/{}/{}/X_train.csv".format(fold, exp_Name))[cols]
        X_test = pd.read_csv(data_path + "cross_valid/{}/{}/X_test.csv".format(fold, exp_Name))[cols]
        y_train = pd.read_csv(data_path + "cross_valid/{}/{}/y_train.csv".format(fold, exp_Name))['final_cluster']
        y_test = pd.read_csv(data_path + "cross_valid/{}/{}/y_test.csv".format(fold, exp_Name))['final_cluster']
        if not os.path.exists(multiview_result_path + "{}/{}/".format(fold, exp_Name)):
            os.makedirs(multiview_result_path + "{}/{}/".format(fold, exp_Name))

        class_weights = {0: 1, 1: 1}
        model = CatBoostClassifier(subsample=0.55, learning_rate=0.02, max_depth=5, eval_metric='F1',
                                   loss_function='Logloss', cat_features=cat_features, n_estimators=n_estimators, class_weights=class_weights)
        #将性别特征 改成 类别选择  不是浮点数
        cat_features = [col for col in cols if col in cat_cols]
        model.fit(X_train, y_train,cat_features=cat_features, eval_set=[(X_test, y_test)], use_best_model=True, verbose=True)
        # Extract the loss values for training and validation datasets
        results = model.get_evals_result()
        train_loss = results['learn']['Logloss']
        test_loss = results['validation']['Logloss']
        pd.DataFrame({'loss': train_loss}).to_csv(multiview_result_path + "{}/{}/{}_train_loss.csv".format(fold, exp_Name, model_name), index=None)
        pd.DataFrame({'loss': test_loss}).to_csv(multiview_result_path + "{}/{}/{}_test_loss.csv".format(fold, exp_Name, model_name), index=None)

        predict_test_prob = model.predict_proba(X_test)  # 返回预测概率
        df_test = pd.DataFrame()
        df_test['label'] = y_test
        df_test['pred_prob'] = predict_test_prob[:, 1] 
        df_test['pred_label'] = model.predict(X_test)
        df_test.to_csv(multiview_result_path + "{}/{}/{}_test_eval.csv".format(fold, exp_Name, model_name), index=None)

        predict_train_prob = model.predict_proba(X_train)  # 返回预测概率 
        df_train = pd.DataFrame()
        df_train['label'] = y_train
        df_train['pred_prob'] = predict_train_prob[:, 1]
        df_train['pred_label'] = model.predict(X_train)
        df_train.to_csv(multiview_result_path + "{}/{}/{}_train_eval.csv".format(fold, exp_Name, model_name), index=None)
  
        # save SHAP_values
        explainer = shap.TreeExplainer(model)  # #这里的model在准备工作中已经完成建模，模型名称就是model
        shap_values = explainer.shap_values(X_test)  # 传入特征矩阵X，计算SHAP值
        # print("shap_values shape: {}".format(shap_values.shape))
        np.save(multiview_result_path + "{}/{}/{}_test_shap.npy".format(fold, exp_Name, model_name), shap_values)


def run(exp_Name, model_name, cols, cat_features, n_estimators):
    print(f"exp_Name: {exp_Name}, model_name: {model_name}, cols: {cols}, cat_features: {cat_features}, n_estimators: {n_estimators}")
    run_cat(exp_Name, model_name, cols, cat_features, n_estimators)


if __name__ == '__main__':
    exps = ['Hae_Bio_cluster1_vs_2']
    for exp_Name in exps:
        run(exp_Name, 'Hae_Bio', Hae_Bio, None, 500)


