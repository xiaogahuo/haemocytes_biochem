from SUtils import *
import os
import numpy as np
import pandas as pd

# ========== 加载与合并数据 ==========
subtype_num = 2
df_Y = load_final_cluster('Hae_Bio_0.0', subtype_num)

df_MDD = pd.read_csv(
    data_path + "Diag_MDD-0.0_Not_Fill_NA.csv",
    usecols=Hae_Bio + ['eid', 'Sex_cate', 'MDD'],
    low_memory=False
)
df_MDD = pd.merge(df_MDD, df_Y, on='eid', how='inner')

df_NC = pd.read_csv(
    data_path + "Diag_NC-0.0_Not_Fill_NA.csv",
    usecols=Hae_Bio + ['eid', 'Sex_cate', 'MDD'],
    low_memory=False
)
df_NC['final_cluster'] = 0

df = pd.concat([df_MDD, df_NC], ignore_index=True)

print("Hae_Bio 列数:", len(Hae_Bio))
print("总样本数:", len(df))
print("Sex_cate 取值:", df['Sex_cate'].value_counts(dropna=False).to_dict())
print("MDD 取值:", df['MDD'].value_counts(dropna=False).to_dict())
print("final_cluster 取值:", df['final_cluster'].value_counts(dropna=False).to_dict())

# ========== 读取参考限 ==========
limits_file = os.path.join(data_path, "BBI_61_Reference_Limits.xlsx")
if not os.path.exists(limits_file):
    limits_file = "BBI_61_Reference_Limits.xlsx"

limits_df = pd.read_excel(limits_file, sheet_name="Limits")
limits_df.columns = [str(c).strip() for c in limits_df.columns]

# 参考限列转为数值
limit_cols = ['Female_LL', 'Female_UL', 'Male_LL', 'Male_UL']
for c in limit_cols:
    if c not in limits_df.columns:
        limits_df[c] = np.nan
    limits_df[c] = pd.to_numeric(limits_df[c], errors='coerce')

limits_df['Marker'] = limits_df['Marker'].astype(str).str.strip()
limits_dict = limits_df.set_index('Marker').to_dict('index')

# ========== 3. 筛选需要统计的指标 ==========
stat_cols = []
skip_cols = []

for col in Hae_Bio:
    marker = str(col).strip()

    if marker not in limits_dict:
        skip_cols.append((col, "Limits 中无此 Marker"))
        continue

    r = limits_dict[marker]
    rule = str(r.get('Rule', '')).strip().upper()
    vals = [
        r.get('Female_LL'),
        r.get('Female_UL'),
        r.get('Male_LL'),
        r.get('Male_UL')
    ]

    # RAW 不计算越界比例；男女四列全为空也跳过
    if rule == 'RAW':
        skip_cols.append((col, "Rule=RAW，不计算越界比例"))
        continue

    if all(pd.isna(v) for v in vals):
        skip_cols.append((col, "Female_LL/Female_UL/Male_LL/Male_UL 四列全空"))
        continue

    stat_cols.append(col)

print("将统计指标数:", len(stat_cols))
print("跳过指标数:", len(skip_cols))
for c, reason in skip_cols:
    print(f"跳过 {c}: {reason}")

# ========== 4. 分组与统计函数 ==========
group_order = [
    'Total',
    'HC(MDD=0)',
    'Current depression(MDD=1)',
    'Subtype 1',
    'Subtype 2'
]

output_cols = [
    'Field', 'Marker', 'Group', 'Sex', 'N',
    'Low_n', 'Low_pct',
    'Within_n', 'Within_pct',
    'High_n', 'High_pct'
]


def make_groups(sex_df):
    return {
        'Total': sex_df,
        'HC(MDD=0)': sex_df[sex_df['MDD'] == 0],
        'Current depression(MDD=1)': sex_df[sex_df['MDD'] == 1],
        'Subtype 1': sex_df[sex_df['final_cluster'] == 1],
        'Subtype 2': sex_df[sex_df['final_cluster'] == 2],
    }


def calc_pct(n, N):
    """百分比 = 100 * n / N，保留4位小数；N=0 或 n 缺失返回 NA。"""
    if N == 0 or pd.isna(n):
        return np.nan
    return round(100.0 * float(n) / float(N), 4)


def process_sex(sex_df, sex_label):
    """
    sex_label: 'Female' 或 'Male'
    """
    rows = []
    groups = make_groups(sex_df)

    for col in stat_cols:
        marker = str(col).strip()
        r = limits_dict[marker]
        rule = str(r.get('Rule', '')).strip().upper()

        if sex_label == 'L1_Female':
            LL = r.get('Female_LL')
            UL = r.get('Female_UL')
        else:
            LL = r.get('Male_LL')
            UL = r.get('Male_UL')

        LL = pd.to_numeric(pd.Series([LL]), errors='coerce').iloc[0]
        UL = pd.to_numeric(pd.Series([UL]), errors='coerce').iloc[0]

        has_LL = not pd.isna(LL)
        has_UL = not pd.isna(UL)

        # 该性别下没有可用界限则跳过
        if rule == 'RAW' or (not has_LL and not has_UL):
            continue

        for gname in group_order:
            gdf = groups[gname]

            # 有效测量值：非空且可转为数值
            x = pd.to_numeric(gdf[col], errors='coerce')
            N = int(x.notna().sum())

            low_n = np.nan
            within_n = np.nan
            high_n = np.nan

            if N > 0:
                if rule == 'BOTH':
                    # 双侧：低值 x < LL，高值 x > UL，区间内 LL <= x <= UL
                    if has_LL and has_UL:
                        low_mask = x < LL
                        high_mask = x > UL
                        within_mask = (x >= LL) & (x <= UL)

                        low_n = int(low_mask.sum())
                        high_n = int(high_mask.sum())
                        within_n = int(within_mask.sum())

                    elif has_LL:
                        # 只有下限：只统计低值
                        low_n = int((x < LL).sum())

                    elif has_UL:
                        # 只有上限：只统计高值
                        high_n = int((x > UL).sum())

                elif rule == 'UPPER':
                    # 单侧上限：来源只给正常值 x < UL，因此 x >= UL 计为达到或超过界限
                    if has_UL:
                        high_n = int((x >= UL).sum())
                        low_n = int((x < UL).sum())


            rows.append({
                'Field': col,
                'Marker': marker,
                'Group': gname,
                'Sex': sex_label,
                'N': N,
                'Low_n': low_n,
                'Low_pct': calc_pct(low_n, N),
                'Within_n': within_n,
                'Within_pct': calc_pct(within_n, N),
                'High_n': high_n,
                'High_pct': calc_pct(high_n, N),
            })

    return pd.DataFrame(rows, columns=output_cols)


# ========== 5. 分男女统计 ==========
female_df = df[df['Sex_cate'] == 'L1_Female'].copy()
male_df = df[df['Sex_cate'] == 'L2_Male'].copy()

unknown_sex_df = df[~df['Sex_cate'].isin(['L1_Female', 'L2_Male'])].copy()

print("Female 样本数:", len(female_df))
print("Male 样本数:", len(male_df))
print("性别不明/其他样本数:", len(unknown_sex_df))

female_out = process_sex(female_df, 'L1_Female')
male_out = process_sex(male_df, 'L2_Male')

# ========== 6. 保存结果 ==========
os.makedirs(result_path, exist_ok=True)
output_path = os.path.join(
    result_path,
    "Diag-0.0_Hae_Bio_unNormal_statistics.xlsx"
)

with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
    female_out.to_excel(writer, sheet_name='L1_Female', index=False)
    male_out.to_excel(writer, sheet_name='L2_Male', index=False)

print(f"统计结果已保存到: {output_path}")
print("Female 输出行数:", len(female_out))
print("Male 输出行数:", len(male_out))