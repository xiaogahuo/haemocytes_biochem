% write_stability_excel.m  汇总六组稳定性结果（读各组的 *_stability.xlsx）到一个 summary xlsx
clear; clc; warning off;
addpath(genpath('./'));

root_path = "/data/UKBioBank/FileHandler_And_Dataset/";
path = root_path + "Hae_Bio/";
stability_result_path = path + "multiview_cluster_0/stability/";
outfile = stability_result_path + "stability_summary.xlsx";

groups = {'male','female','MDD','NC','NC_Female','NC_Male'};
S = cell(0, 12);
for g = 1:6
    f = stability_result_path + groups{g} + "_stability.xlsx";
    T = readtable(f, 'Sheet', 'Stability');
    S(end+1,:) = table2cell(T);
end
S = cell2table(S, 'VariableNames', {'components','clust_num','group','method', ...
    'n_bootstrap_valid','mean_ARI','std_ARI','mean_Jaccard','std_Jaccard', ...
    'mean_individual_stability','median_individual_stability','min_individual_stability'});
writetable(S, outfile, 'Sheet', 'Stability');
fprintf('已输出汇总：%s\n', outfile);
