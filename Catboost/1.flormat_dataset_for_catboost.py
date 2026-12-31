import pandas as pd
from SUtils import *
from datetime import datetime
from functools import reduce


# ICD10 Disease Columns - -41270   from '41270-0.0' to '41270-0.242'
diagnosis_ICD = ['41270-0.'+str(i) for i in range(243)]
# print(diagnosis_ICD)
# ICD10-Affective-Disorder  Disease Code ---- 精分双相，成瘾，脑血管相关疾病
# https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=41270
code_ICD10_F = ['F0', 'F112', 'F122', 'F132', 'F142', 'F162', 'F2', 'F30', 'F31', 'F34', 'F38', 'F39', 'F7']
code_ICD10_G = ['G45', 'G46', 'G30', 'G31', 'G35', 'G20']
code_ICD10_I = ['I60', 'I61', 'I62', 'I63', 'I64', 'I67']
ICD_exclude_code = code_ICD10_F + code_ICD10_G + code_ICD10_I
chronic_code_ICD10 = ['I10', 'I11', 'I12', 'I13', 'I14', 'I15', 'I20', 'I21', 'I22', 'I23', 'I24', 'I25', 'E10', 'E11']


def ICD_exclude(row):
    diag_lst = row[diagnosis_ICD].tolist()
    diag_lst = [x for x in diag_lst if not pd.isna(x)]
    exclude_num = startCnt(ICD_exclude_code, diag_lst)
    return exclude_num


def cnt_chronic_diseases(x):
    # print(x[diagnosis_ICD].tolist())
    result = [str(elem) if not pd.isna(elem) else None for elem in x[diagnosis_ICD].tolist()]
    result = list(filter(None, result))
    chronic_num = startCnt(chronic_code_ICD10, result)
    # print("ICD_disease: {}, chronic_num: {}".format(result, chronic_num))
    # return result, chronic_num
    return chronic_num


codes_mdd = [20, 21, 30, 31, 40, 41, 50, 51]
def mdd(v):
    if pd.isna(v):
        return NC  # NC
    elif int(v) in codes_mdd:
        return MDD  # MDD
    else:
        return UNNORMAL  # Un-normal data


def base_time(row):
    mdd_tab, diag_time, base_time = row['MDD'], row['130894-0.0'], row['53-0.0']
    if mdd_tab == NC:
        return 0   # NC
    elif pd.isna(diag_time):  # mdd == 1, diag_time == NA, exclude
        return -1  # drop
    elif datetime.strptime(diag_time, "%Y-%m-%d") <= datetime.strptime(base_time, "%Y-%m-%d"):  # 基线之前诊断为抑郁症
        return 1
    else:  # 基线之后诊断为抑郁症
        return 2


# 判断字符串result是否以某个子串tag开头, 统计总数
def startCnt(listTag, listResult):
    num = 0
    for result in listResult:
        for tag in listTag:
            if result.startswith(tag):
                num += 1
    return num


# 1-3 Drug_Yes    4, 5, -7 Drug_No     others   Drug_Unknown
def drug_intake(x):
    result = [x['6177-0.0'], x['6177-0.1'], x['6177-0.2'], x['6153-0.0'], x['6153-0.1'], x['6153-0.2'], x['6153-0.3']]
    result = [x for x in result if x]
    if set([1, 2, 3]).intersection(set(result)):
        return 'Drug_Yes'  # 'Drug_Yes'
    elif set([4, 5, -7]).intersection(set(result)):
        return 'Drug_No'  # 'Drug_No'
    else:
        return 'Drug_Unknown'  # 'Drug_Unknown'


def format2Dataset(suffix):
    #血常规
    df_haemocytes = pd.read_csv(path + "Cate_100081_filtered{}.csv".format(suffix), low_memory=False)
    df_codings = pd.read_excel(path + '多组学字典.xlsx', sheet_name="haemocytes")
    id_cols, names_cols = df_codings['FieldID'].tolist(), df_codings['FieldName'].tolist()
    id_cols = [str(code)+suffix for code in id_cols]
    df_haemocytes.rename(columns=dict(zip(id_cols, names_cols)), inplace=True)
    print("Haemocytes_cols: {}".format(names_cols))
    # ---- 空值统计（必须在 z 变换和 fillna(0) 之前）----
    hae_stats = pd.DataFrame({
        'Column': names_cols,
        'NonNull_Count': [df_haemocytes[col].notna().sum() for col in names_cols],
        'Total_Count': [len(df_haemocytes)] * len(names_cols),
        'Null_Ratio': [df_haemocytes[col].isna().mean() for col in names_cols]
    })
    df_haemocytes.to_csv(data_path+"Haemocytes{}_Not_Fill_NA.csv".format(suffix), index=None)

    #生化
    df_biochem = pd.read_csv(path + "Cate_17518_filtered{}.csv".format(suffix), low_memory=False)
    df_codings = pd.read_excel(path + '多组学字典.xlsx', sheet_name="biochem")
    id_cols, names_cols = df_codings['FieldID'].tolist(), df_codings['FieldName'].tolist()
    id_cols = [str(code) + suffix for code in id_cols]
    df_biochem.rename(columns=dict(zip(id_cols, names_cols)), inplace=True)
    print("Biochem_cols: {}".format(names_cols))
    # ---- 空值统计----
    bio_stats = pd.DataFrame({
        'Column': names_cols,
        'NonNull_Count': [df_biochem[col].notna().sum() for col in names_cols],
        'Total_Count': [len(df_biochem)] * len(names_cols),
        'Null_Ratio': [df_biochem[col].isna().mean() for col in names_cols],
    })
    df_biochem.to_csv(data_path+"Biochem{}_Not_Fill_NA.csv".format(suffix), index=None)
    print("haemocytes: {}, biochem: {}".format(df_haemocytes.shape[0],df_biochem.shape[0]))

    # ========== 写出空值统计到 xlsx（两个 sheet）==========
    stats_file = data_path + 'Hae_Bio_Null_statistics.xlsx'
    with pd.ExcelWriter(stats_file, engine='openpyxl') as writer:
        hae_stats.to_excel(writer, sheet_name='Haemocytes', index=False)
        bio_stats.to_excel(writer, sheet_name='Biochem', index=False)


if __name__ == '__main__':
    format2Dataset("-0.0") # "Baseline"
