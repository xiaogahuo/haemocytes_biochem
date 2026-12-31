% run_NC_200.m  三个 NC 组的 B=200（在 B=100 三组跑完之后手动运行）
clear; clc; warning off;
addpath(genpath('./'));

% 限制并行池 worker 数（服务器 88 核，64 保险；license 允许可试 80）
N_WORKERS = 64;
if isempty(gcp('nocreate'))
    parpool(N_WORKERS);
end

run_NC_group('Hae_Bio_NC_0.0',        'NC',        200, 12);
run_NC_group('Hae_Bio_NC_male_0.0',   'NC_Male',   200, 12);
run_NC_group('Hae_Bio_NC_female_0.0', 'NC_Female', 200, 12);

disp('B=200 三组完成');
