from SUtils import *


# 抽取特定后缀(suffix)的列
def getSubColumns(df, field_sheets, suffix):
    data_cols = df.columns.tolist()
    target_cols = []

    for sheet in field_sheets:
        cols = pd.read_excel(open(path + "fields_ID.xlsx", 'rb'), sheet_name=sheet)["Field ID"].tolist()
        cols = [str(col)+suffix for col in cols]
        target_cols = target_cols + cols
    rst_cols = ['eid']+list(set(data_cols).intersection(set(target_cols)))
    return rst_cols


def filter_dataset(filename, field_sheets, suffix):
    print(filename)
    df = pd.read_csv(root_path + filename + ".csv", low_memory=False)
    sub_cols = getSubColumns(df, field_sheets, suffix)
    df = df[sub_cols]
    df = df.dropna(axis=0, thresh=2)  # Keep those rows with at least 0.2 non-NA values.
    df.to_csv(path + filename + "_filtered{}.csv".format(suffix), index=None)


def not_filter_dataset(filename, field_sheets, suffix):
    print(filename)
    df = pd.read_csv(root_path + filename + ".csv", low_memory=False)
    sub_cols = getSubColumns(df, field_sheets, suffix)
    df = df[sub_cols]
    df.to_csv(path + filename + "_not_filtered{}.csv".format(suffix), index=None)


if __name__ == '__main__':
    # not_filter_dataset("Cate_2405", ["C2405"], "-0.0")  # only have 0.0 data
    # filter_dataset("Cate_17518", ["C17518"], "-0.0")
    # filter_dataset("Cate_100081", ["C100081"], "-0.0")



    col_6159 = ['6159-0.0', '6159-0.1', '6159-0.2', '6159-0.3', '6159-0.4', '6159-0.5', '6159-0.6']
    cols = [c + '-0.0' for c in ['3799', '4067', '3404', '3571', '3741', '3414', '3773', '2956']]  # 顺序不要变
    df = pd.read_csv(root_path + "Cate_100048.csv", low_memory=False)
    print(df[col_6159+cols].head(100).to_string())

    # '6159-0.0' 的值为 -7, 将指定的 7 列改为 0
    mask_neg7 = df['6159-0.0'] == -7    # -7 同 1-7 互斥出现
    df.loc[mask_neg7, cols] = 0

    # 值 1->3799, 2->4067, 3->3404, 4->3571, 5->3741, 6->3414, 7->3773
    vals = df[col_6159].to_numpy(dtype=float)
    vals_int = np.nan_to_num(vals, nan=0).astype(int)  # NaN 视作无效

    # 对每一个索引 i (1..8)：如果该行 col_6159 中没出现 i，则对应列置 0
    for i, col in enumerate(cols, start=1):
        active = (vals_int == i).any(axis=1)  # 该行是否出现 i
        has_any = (vals_int != 0).any(axis=1)  # 该行至少出现 1..7 或者 8 中的一个值
        zero_mask = (~mask_neg7) & has_any & (~active)
        df.loc[zero_mask, col] = 0

    df['pain_type_num'] = (df[cols] == 1).sum(axis=1).astype(int)
    df.to_csv(data_path + "Cate_100048_format.csv", index=None)

    for col in cols: # pain
        vc = df[col].value_counts(dropna=False)
        print(f"\n=== {col} (dtype={df[col].dtype}, nunique={df[col].nunique(dropna=True)}) ===")
        print(vc)

    print(df[col_6159+cols+['pain_type_num']].head(100).to_string())



