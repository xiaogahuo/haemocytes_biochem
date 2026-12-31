% run_NC_seq.m  先跑三个 NC 组的 B=100，再跑三个 NC 组的 B=200
clear; clc; warning off;
addpath(genpath('./'));

% 限制并行池 worker 数（服务器 88 核，64 保险；license 允许可试 80）
N_WORKERS = 64;
if isempty(gcp('nocreate'))
    parpool(N_WORKERS);
end

% ---- 第一阶段：三个组的 B=100 ----
run_NC_group('Hae_Bio_NC_0.0',        'NC',        100, 12);
run_NC_group('Hae_Bio_NC_male_0.0',   'NC_Male',   100, 12);
run_NC_group('Hae_Bio_NC_female_0.0', 'NC_Female', 100, 12);

% ---- 第二阶段：三个组的 B=200 ----
run_NC_group('Hae_Bio_NC_0.0',        'NC',        200, 12);
run_NC_group('Hae_Bio_NC_male_0.0',   'NC_Male',   200, 12);
run_NC_group('Hae_Bio_NC_female_0.0', 'NC_Female', 200, 12);

disp('全部 NC 稳定性验证完成');
