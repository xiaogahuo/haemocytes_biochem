from catboost import CatBoostClassifier
import sys
import os
sys.path.append(os.path.abspath(".."))
from SUtils import *
import csv
import shap


def run_cat(exp_Name, model_name, cols, cat_features, n_estimators):
    train_df = pd.read_csv(data_path + "Diag_MDD-0.0.csv", usecols=['eid']+cols)
    df_Y_groundTrouth = load_final_cluster('Hae_Bio_0.0', 2)
    train_df = pd.merge(train_df, df_Y_groundTrouth, on='eid', how='inner')
    train_df['final_cluster'] = train_df['final_cluster'].replace({1: 1, 2: 0})

    X_train = train_df[cols]
    y_train = train_df['final_cluster']

    test_df = pd.read_csv(data_path + "Diag_NC-0.0.csv", usecols=['eid']+cols)
    X_test = test_df[cols]

    if not os.path.exists(multiview_result_path + "{}/".format(exp_Name)):
        os.makedirs(multiview_result_path + "{}/".format(exp_Name))

    class_weights = {0: 1, 1: 1}
    model = CatBoostClassifier(subsample=0.55, learning_rate=0.02, max_depth=5, eval_metric='F1',
                               loss_function='Logloss', cat_features=cat_features, n_estimators=n_estimators, class_weights=class_weights)
    #将性别特征 改成 类别选择  不是浮点数
    cat_features = [col for col in cols if col in cat_cols]
    model.fit(X_train, y_train, cat_features=cat_features, use_best_model=False, verbose=True)
    # Extract the loss values for training and validation datasets
    results = model.get_evals_result()
    train_loss = results['learn']['Logloss']
    pd.DataFrame({'loss': train_loss}).to_csv(multiview_result_path + "{}/{}_train_loss.csv".format(exp_Name, model_name), index=None)

    predict_test_prob = model.predict_proba(X_test)  # 返回预测概率
    df_test = pd.DataFrame()
    df_test['eid'] = test_df['eid']
    df_test['pred_prob'] = predict_test_prob[:, 1]
    df_test['pred_label'] = model.predict(X_test)
    df_test.to_csv(multiview_result_path + "{}/{}_test_eval.csv".format(exp_Name, model_name), index=None)


def run(exp_Name, model_name, cols, cat_features, n_estimators):
    print(f"exp_Name: {exp_Name}, model_name: {model_name}, cols: {cols}, cat_features: {cat_features}, n_estimators: {n_estimators}")
    run_cat(exp_Name, model_name, cols, cat_features, n_estimators)


if __name__ == '__main__':
    exps = ['Final_cluster1_vs_2']
    for exp_Name in exps:
        run(exp_Name, 'Hae_Bio', Hae_Bio, None, 490) # choose with 5 fold results


