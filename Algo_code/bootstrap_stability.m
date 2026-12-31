function R = bootstrap_stability(X, subtype_k, anchor, beta, lambda, B, seed, eid, ref_csv)
% bootstrap_stability 聚类稳定性验证（bootstrap + ARI/Jaccard/个体稳定性）
%   X         : cell(numview,1)，X{v} 为 n×d_v
%   subtype_k : 亚型数
%   anchor    : 锚点数
%   beta      : 阶段1正则系数
%   lambda    : 阶段2正则系数
%   B         : bootstrap 次数（有放回抽样）
%   seed      : 随机种子
%   返回结构体 R：
%     R.n_bootstrap_valid              有效 bootstrap 次数
%     R.mean_ARI / R.std_ARI           ARI 均值/标准差
%     R.mean_Jacc / R.std_Jacc         分区级 Jaccard 均值/标准差
%     R.ind                            每个受试者的个体稳定性（n×1）
%     R.mean_ind / R.median_ind / R.min_ind  个体稳定性均值/中位数/最小值
%     R.label_ref                      参考聚类标签（n×1，1..k）

    n = size(X{1}, 1);

    % 参考标签：优先从基准结果 CSV 读取（定稿解）；没有基准 CSV 时重新跑聚类（兼容旧用法）
    if nargin >= 9 && ~isempty(ref_csv)
        ref_tbl = readtable(ref_csv);
        [~, loc] = ismember(eid, ref_tbl.eid);   % 按 eid 对齐到 X 的行顺序
        label_ref = ref_tbl.final_cluster(loc);
    else
        label_ref = run_clustering(X, subtype_k, anchor, beta, lambda, seed);
    end

    ARI   = nan(B,1);        % 每次 bootstrap 的 ARI
    Jpart = nan(B,1);        % 每次 bootstrap 的分区级 Jaccard（各簇均值）
    ind_sum = zeros(n,1);    % 个体稳定性累加
    ind_cnt = zeros(n,1);    % 每个受试者出现次数

    % 预先生成 B 组有放回抽样索引（放在聚类调用之前）：
    % run_clustering 内部的 myNMIACCwithmean 会调用 reset(stream) 重置全局随机流，
    % 若在循环里直接 randsample 会导致每次抽到完全相同的样本（std≈0、个体稳定性 NaN 的根源）
    boot_idx = cell(B,1);
    rng(seed, 'twister');   % 显式指定 twister，避免与 Get_cluster_results 的 rand('twister',..) legacy 模式冲突
    for b = 1:B
        boot_idx{b} = randsample(n, n, true);      % 有放回抽样（有重复）
    end

    for b = 1:B
        idx = boot_idx{b};
        X_b{1} = X{1}(idx,:);  X_b{2} = X{2}(idx,:);
        lab_all = run_clustering(X_b, subtype_k, anchor, beta, lambda, seed);

        [uniq, ia, ~] = unique(idx, 'stable');
        lab = lab_all(ia);       % 每个唯一受试者的 bootstrap 标签（重复者取首次出现）
        ref = label_ref(uniq);   % 对应的参考标签

        if numel(unique(lab)) < subtype_k
            continue;            % 退化 bootstrap（某簇为空）跳过，不计入有效次数
        end

        % ① ARI（对标签置换不变，无需对齐；measure/RandIndex.m 第一项即 ARI）
        [ARI(b), ~, ~, ~] = RandIndex(ref, lab);

        % ② 分区级 Jaccard：先对齐标签（k=2 只有两种映射，取一致率更高者，等价匈牙利最优匹配）
        if sum(3 - lab == ref) > sum(lab == ref)
            lab_a = 3 - lab;   % 交换标签 1 和 2
        else
            lab_a = lab;
        end
        jc = zeros(subtype_k,1);
        for c = 1:subtype_k
            rc = find(ref == c);  bc = find(lab_a == c);
            jc(c) = numel(intersect(rc,bc)) / numel(union(rc,bc));
        end
        Jpart(b) = mean(jc);

        % ③ 个体稳定性：按 (参考簇, bootstrap簇) 组合批量算
        for c_ref = 1:subtype_k
            ref_mask = (ref == c_ref);
            for c_boot = unique(lab)'
                boot_mask = (lab == c_boot);
                J = sum(ref_mask & boot_mask) / sum(ref_mask | boot_mask);
                sub_idx = uniq(ref_mask & boot_mask);        % 属于该组合的受试者
                ind_sum(sub_idx) = ind_sum(sub_idx) + J;
                ind_cnt(sub_idx) = ind_cnt(sub_idx) + 1;
            end
        end
    end

    % ---- 汇总 ----
    R.n_bootstrap_valid = sum(~isnan(ARI));
    R.mean_ARI   = mean(ARI, 'omitnan');  R.std_ARI   = std(ARI, 'omitnan');
    R.mean_Jacc  = mean(Jpart,'omitnan'); R.std_Jacc  = std(Jpart,'omitnan');
    R.ind = ind_sum ./ ind_cnt;           % 每个受试者的个体稳定性
    R.mean_ind = mean(R.ind, 'omitnan');  R.median_ind = median(R.ind, 'omitnan');  R.min_ind = min(R.ind);
    R.label_ref = label_ref;
end
