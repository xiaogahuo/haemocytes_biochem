% run_NC_500.m  三个 NC 组的 B=500
clear; clc; warning off;
addpath(genpath('./'));

% 限制并行池 worker 数（服务器 88 核，64 保险；license 允许可试 80）
N_WORKERS = 64;
if isempty(gcp('nocreate'))
    parpool(N_WORKERS);
end

run_NC_group('Hae_Bio_NC_0.0',        'NC',        500, 12);
run_NC_group('Hae_Bio_NC_male_0.0',   'NC_Male',   500, 12);
run_NC_group('Hae_Bio_NC_female_0.0', 'NC_Female', 500, 12);

disp('B=500 三组完成');
