% run_NC_parallel.m  并行启动三个 NC 驱动（后台独立进程）
% 用法：在 MATLAB 里运行 run_NC_parallel 即可（不要求当前目录是 Algo_code）

% 定位本脚本所在目录（= Algo_code），不依赖当前 pwd
algo_dir = fileparts(mfilename('fullpath'));

% 三个后台命令：MATLAB 后台进程自己 cd 到 Algo_code 再跑脚本（nohup + & 实现并行）
cmd = {
    sprintf('nohup matlab -nodisplay -nosplash -nodesktop -r "cd(''%s''); NC_clustering; exit" > "%s/NC.log" 2>&1 &', algo_dir, algo_dir);
    sprintf('nohup matlab -nodisplay -nosplash -nodesktop -r "cd(''%s''); NC_Male_clustering; exit" > "%s/NC_Male.log" 2>&1 &', algo_dir, algo_dir);
    sprintf('nohup matlab -nodisplay -nosplash -nodesktop -r "cd(''%s''); NC_Female_clustering; exit" > "%s/NC_Female.log" 2>&1 &', algo_dir, algo_dir);
};

for i = 1:3
    [status, ~] = system(cmd{i});
    if status ~= 0
        warning('第 %d 个任务启动失败，请检查 matlab 命令是否在 PATH 中', i);
    end
end

fprintf('已提交 3 个并行任务：NC / NC_Male / NC_Female\n');
fprintf('日志在：%s\n', algo_dir);
