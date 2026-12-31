import os
import glob
import pandas as pd
from statsmodels.stats.multitest import multipletests
import SUtils

# ================= 配置路径 =================
# 请修改为实际的 result_path 路径
output_excel = SUtils.result_path+"PWAS_FDR_results.xlsx"

# 需要排除的子目录
exclude_dirs = {
    "Banner.n152.fusion.WEIGHTS",
    "ROSMAP.n376.fusion.WEIGHTS_v2"
}

# 需要保留的列
cols = [
    'PANEL', 'ID', 'CHR',
    'TWAS.Z', 'TWAS.P',
    'COLOC.PP0', 'COLOC.PP1', 'COLOC.PP2',
    'COLOC.PP3', 'COLOC.PP4', 'FDR'
]


# ================= 处理函数 =================
def process_group(group_name):
    """
    读取指定分组（0_VS_1_PWAS 或 0_VS_2_PWAS）下的所有子目录文件，
    合并并计算 adj_FDR。
    """
    group_path = os.path.join(SUtils.result_path, group_name)

    # 优先匹配 .dat，兼容附件中的 .txt
    file_patterns = [
        os.path.join(group_path, "*", "all_chr_with_FDR_noNA.dat"),
        os.path.join(group_path, "*", "all_chr_with_FDR_noNA.txt")
    ]

    file_list = []
    for pattern in file_patterns:
        file_list.extend(glob.glob(pattern))

    # 去重并排序
    file_list = sorted(list(set(file_list)))

    dfs = []
    for file_path in file_list:
        # 获取 * 对应的目录名
        sub_dir_name = os.path.basename(os.path.dirname(file_path))

        # 排除指定目录
        if sub_dir_name in exclude_dirs:
            print(f"[跳过] {group_name}/{sub_dir_name}")
            continue

        print(f"[读取] {file_path}")
        try:
            # 读取制表符分隔文件
            df = pd.read_csv(file_path, sep='\t', low_memory=False)

            # 只保留存在的目标列
            existing_cols = [c for c in cols if c in df.columns]
            missing_cols = [c for c in cols if c not in df.columns]
            if missing_cols:
                print(f"  [警告] 文件缺少列: {missing_cols}")

            df = df[existing_cols].copy()
            dfs.append(df)
        except Exception as e:
            print(f"  [错误] 读取 {file_path} 失败: {e}")

    if not dfs:
        print(f"[警告] {group_name} 未找到任何有效文件！")
        return pd.DataFrame()

    # 合并所有组织/表型的数据
    merged_df = pd.concat(dfs, ignore_index=True)
    print(f"[{group_name}] 合并后总行数: {len(merged_df)}")

    # 基于 TWAS.P 做 FDR (Benjamini-Hochberg) 校正
    if 'TWAS.P' in merged_df.columns:
        # 确保为数值型，处理可能的字符串空格或非法字符
        pvals = pd.to_numeric(merged_df['TWAS.P'], errors='coerce')
        mask = pvals.notna()

        merged_df['adj_FDR'] = pd.NA
        if mask.sum() > 0:
            _, adj_pvals, _, _ = multipletests(pvals[mask], method='fdr_bh')
            merged_df.loc[mask, 'adj_FDR'] = adj_pvals
    else:
        print(f"[警告] {group_name} 缺少 TWAS.P 列，无法计算 adj_FDR")

    return merged_df


# ================= 主流程 =================
if __name__ == "__main__":
    print("开始处理 0_VS_1_PWAS ...")
    df_0_vs_1 = process_group("0_VS_1_PWAS")

    print("开始处理 0_VS_2_PWAS ...")
    df_0_vs_2 = process_group("0_VS_2_PWAS")

    print(f"正在保存至 Excel: {output_excel} ...")
    with pd.ExcelWriter(output_excel, engine='openpyxl') as writer:
        if not df_0_vs_1.empty:
            df_0_vs_1.to_excel(writer, sheet_name="0_VS_1_PWAS", index=False)
        if not df_0_vs_2.empty:
            df_0_vs_2.to_excel(writer, sheet_name="0_VS_2_PWAS", index=False)

    print("处理完成！")