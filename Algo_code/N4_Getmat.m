root_path = "/data/UKBioBank/FileHandler_And_Dataset/";
path = root_path + "Hae_Bio/";
data_path = path + "dataset/";

features_Haemocytes = ["WBC","RBC","HGB","HCT","MCV","MCH","MCHC","RDW","PLT","PCT","MPV","PDW","LYcnt","MOcnt","NEcnt","EOcnt","BAnt","NRBCcnt","Lyp","Mop","Nep","Eop","Bap","NRBCp","RETp","RETcnt","MRV","MSCV","IRF","HLRp","HLRc"];   % 31个特征
features_Biochem = ["ALB","ALP","ALT","APOA.bio","APOB.bio","AST","DBIL","UREA","CALC","CHOL","CREA","CRP","CYSC","GGT","GLU","HbA1c","HDL","IGF1","LDL","LPa","OEST","PHOS","RF","SHBG.bio","TBIL","TEST","TP","TRIG","UA","VITD"];   % 30个特征

% 读取 MDD 与健康对照数据
% data_MDD = readtable(data_path + 'Diag_MDD-0.0.csv', 'VariableNamingRule', 'preserve');
data_MDD_OLS_res = readtable(data_path + 'Diag_MDD-0.0_OLS_res.csv', 'VariableNamingRule', 'preserve');
% data_NC  = readtable(data_path + 'Diag_NC-0.0.csv',  'VariableNamingRule', 'preserve');

% 按性别拆分 MDD 与 NC
% male   = data_MDD(strcmp(data_MDD.Sex_cate, 'L2_Male'),   :);   % 男性MDD
% female = data_MDD(strcmp(data_MDD.Sex_cate, 'L1_Female'), :);   % 女性MDD
% NC_male   = data_NC(strcmp(data_NC.Sex_cate, 'L2_Male'),   :);   % 男性健康对照
% NC_female = data_NC(strcmp(data_NC.Sex_cate, 'L1_Female'), :);   % 女性健康对照

% 生成 6 组 .mat（MDD 全部/男/女，NC 全部/男/女）
% save_mat(data_MDD,   data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_0.0.mat');          % MDD 全部（男女合并）
save_mat(data_MDD_OLS_res,   data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_0.0_OLS_res.mat');          % MDD 全部（男女合并）
% save_mat(male,       data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_male_0.0.mat');     % 男性MDD
% save_mat(female,     data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_female_0.0.mat');   % 女性MDD
% save_mat(data_NC,    data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_NC_0.0.mat');       % NC 全部（男女合并）
% save_mat(NC_male,    data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_NC_male_0.0.mat');  % 男性NC
% save_mat(NC_female,  data_path, features_Haemocytes, features_Biochem, 'Hae_Bio_NC_female_0.0.mat');% 女性NC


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
