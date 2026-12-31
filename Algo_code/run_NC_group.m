function run_NC_group(dataName, group, B, seed)
% run_NC_group  跑单个 NC 组 × 单个 B 值的稳定性验证
%   dataName : .mat 数据名（不含 .mat），如 'Hae_Bio_NC_0.0'
%   group    : 组名，如 'NC' / 'NC_Male' / 'NC_Female'
%   B        : bootstrap 次数
%   seed     : 随机种子

    root_path = "/data/UKBioBank/FileHandler_And_Dataset/";
    path = root_path + "Hae_Bio/";
    data_path = path + "dataset/";
    multiview_result_path = path + "multiview_cluster_0/";
    stability_result_path = path + "multiview_cluster_0/stability/";
    if ~exist(stability_result_path, 'dir'), mkdir(stability_result_path); end

    ref_csv = multiview_result_path + sprintf("%s_Subtype_2_anchor_2_beta_0.2500_lambda_0.0010_results.csv", dataName);
    load(data_path + dataName + ".mat");   % 载入 X, Y, eid

    R = bootstrap_stability(X, 2, 2, 2^-2, 0.001, B, seed, eid, ref_csv);
    save_stability_xlsx(R, eid, group, stability_result_path + sprintf("%s_B%d_stability.xlsx", group, B));
    fprintf('%s B=%d 完成：ARI=%.3f Jaccard=%.3f 个体稳定性均值=%.3f\n', group, B, R.mean_ARI, R.mean_Jacc, R.mean_ind);
end
