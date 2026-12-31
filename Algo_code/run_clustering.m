function label = run_clustering(X, subtype_k, anchor, beta, lambda, seed)
% run_clustering 单次完整多视图聚类：归一化 → 选锚点 → 阶段1(adjustdemo_qp) → 阶段2(F_qp) → k-means
%   X         : cell(numview,1)，X{v} 为 n×d_v（样本×特征）
%   subtype_k : 亚型数（聚类数）
%   anchor    : 锚点数
%   beta      : 阶段1正则系数
%   lambda    : 阶段2正则系数
%   seed      : 随机种子（可选，保证可复现）
%   返回 label : n×1 标签（1..subtype_k）

    if nargin >= 6 && ~isempty(seed)
        rng(seed, 'twister');                     % 固定随机种子
    end

    numview = length(X);
    n = size(X{1}, 1);
    Y = ones(n, 1);                    % 算法只用 Y 的长度，标签内容不参与聚类

    % 1) 归一化 + 选锚点（与 Get_cluster_results.m 完全一致）
    for v = 1:numview
        X_norm{v} = mapstd(X{v}', 0, 1)';
        [~, A{v}] = litekmeans(X_norm{v}, anchor, 'maxiter', 100, 'replicates', 3);
        AA{v} = A{v} * A{v}';
        A{v}  = A{v}';
    end

    % 2) 阶段1：锚点多视图聚类
    [U, ~, ~, ~, ~, ~] = adjustdemo_qp(X_norm, Y, A, AA, anchor, beta);

    % 3) 阶段2：共享隐表示精修
    [UU, ~, ~, ~, ~, ~] = F_qp(X_norm, Y, lambda, anchor, U, subtype_k);

    % 4) 最终 k-means 得到标签
    label = myNMIACCwithmean(UU, subtype_k);
end
