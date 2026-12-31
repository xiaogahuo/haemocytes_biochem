root_path = "/data/UKBioBank/FileHandler_And_Dataset/";
path = root_path + "Hae_Bio/";
data_path = path + "dataset/";

features_Haemocytes = ["WBC","RBC","HGB","HCT","MCV","MCH","MCHC","RDW","PLT","PCT","MPV","PDW","LYcnt","MOcnt","NEcnt","EOcnt","BAnt","NRBCcnt","Lyp","Mop","Nep","Eop","Bap","NRBCp","RETp","RETcnt","MRV","MSCV","IRF","HLRp","HLRc"];   % 31个特征
features_Biochem = ["ALB","ALP","ALT","APOA.bio","APOB.bio","AST","DBIL","UREA","CALC","CHOL","CREA","CRP","CYSC","GGT","GLU","HbA1c","HDL","IGF1","LDL","LPa","OEST","PHOS","RF","SHBG.bio","TBIL","TEST","TP","TRIG","UA","VITD"];   % 30个特征

features_Biochem_LESS = ["ALB","ALP","ALT","APOA.bio","APOB.bio","AST","UREA","CALC","CHOL","CREA","CRP","CYSC","GGT","GLU","HbA1c","HDL","IGF1","LDL","PHOS","SHBG.bio","TBIL","TEST","TP","TRIG","UA","VITD"];   % 30个特征


% 读取 MDD 与健康对照数据
data_MDD_mean_imputation = readtable(data_path + 'Diag_MDD-0.0_mean_imputation.csv', 'VariableNamingRule', 'preserve');
data_MDD_median_imputation = readtable(data_path + 'Diag_MDD-0.0_median_imputation.csv', 'VariableNamingRule', 'preserve');


save_mat(data_MDD_mean_imputation,   data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_0.0_mean_imputation.mat');
save_mat(data_MDD_median_imputation, data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_0.0_median_imputation.mat');
save_mat(data_MDD_mean_imputation,   data_path, features_Haemocytes, features_Biochem_LESS, 'Hae_Bio_0.0_mean_imputation_LESS_BIO.mat');
save_mat(data_MDD_median_imputation, data_path, features_Haemocytes, features_Biochem_LESS, 'Hae_Bio_0.0_median_imputation_LESS_BIO.mat');


% ---- 本地函数（脚本末尾，R2016b+）----
function save_mat(data, data_path, features_Haemocytes, features_Biochem, fname)
    X = cell(2,1);
    X{1} = data{:, features_Haemocytes};
    X{2} = data{:, features_Biochem};
    Y    = data.MDD;              % NC 的 MDD 全为 0，算法只用其长度
    eid  = data.eid;
    save(data_path + fname, 'X', 'Y', 'eid');
    fprintf('已生成 %s（n=%d）\n', fname, size(X{1},1));
end
