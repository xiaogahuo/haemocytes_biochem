% NC_clustering.m  健康对照组聚类稳定性验证（阴性对照，bootstrap 100/200）
clear; clc; warning off;
addpath(genpath('./'));

% 限制并行池 worker 数，避免多脚本并行时抢资源（3 脚本并行时建议 ≤ 服务器核数/3）
N_WORKERS = 64;
if isempty(gcp('nocreate'))
    parpool(N_WORKERS);
end

root_path = "/data/UKBioBank/FileHandler_And_Dataset/";
path = root_path + "Hae_Bio/";
data_path = path + "dataset/";
multiview_result_path = path + "multiview_cluster_0/";
stability_result_path = path + "multiview_cluster_0/stability/";
if ~exist(stability_result_path, 'dir'), mkdir(stability_result_path); end

ref_csv = multiview_result_path + "Hae_Bio_NC_0.0_Subtype_2_anchor_2_beta_0.2500_lambda_0.0010_results.csv";
load(data_path + "Hae_Bio_NC_0.0.mat");            % 载入 X, Y, eid

for B = [100 200]
    R = bootstrap_stability(X, 2, 2, 2^-2, 0.001, B, 12, eid, ref_csv);   % 固定参数 + 基准CSV
    save_stability_xlsx(R, eid, 'NC', stability_result_path + sprintf("NC_B%d_stability.xlsx", B));
    fprintf('健康对照 B=%d 完成：ARI=%.3f Jaccard=%.3f 个体稳定性均值=%.3f\n', B, R.mean_ARI, R.mean_Jacc, R.mean_ind);
end
