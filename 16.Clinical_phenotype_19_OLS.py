from SUtils import *
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.miscmodels.ordinal_model import OrderedModel


OUTPUT_File = result_path + 'Clinical_phenotypes_19_logit_or_ols.xlsx'

# key: 分析用列名；col: 原始 UKB 列名
VARS = [
    dict(key='insomnia', label='Insomnia', col='1200-0.0',
         family='ordered', mapping={1: 0, 2: 1, 3: 2}, measure='OR'),

    dict(key='daytime_dozing', label='Daytime dozing', col='1220-0.0',
         family='ordered', mapping={0: 0, 1: 1, 2: 2, 3: 2}, measure='OR'),

    dict(key='sleep_duration', label='Sleep duration', col='1160-0.0',
         family='ols', mapping=None, measure='β'),

    dict(key='depressed_mood', label='Depressed mood', col='2050-0.0',
         family='ordered', mapping=None, measure='OR'),

    dict(key='interest_decreased', label='Interest decreased', col='2060-0.0',
         family='ordered', mapping=None, measure='OR'),

    dict(key='tense_restless', label='Tense or restless', col='2070-0.0',
         family='ordered', mapping=None, measure='OR'),

    dict(key='fatigue', label='Fatigue or low energy', col='2080-0.0',
         family='ordered', mapping=None, measure='OR'),

    dict(key='self_rated_health', label='Self-rated health', col='2178-0.0',
         family='ordered', mapping={1: 0, 2: 1, 3: 2, 4: 3}, measure='OR'),

    dict(key='long_standing_illness',
         label='Long-standing illness or disability',
         col='2188-0.0', family='logit',
         mapping={0: 0, 1: 1}, measure='OR'),

    dict(key='neuroticism', label='Neuroticism score', col='20127-0.0',
         family='ols', mapping=None, measure='β'),

    dict(key='chronic_headache', label='Chronic headache', col='3799-0.0',
         family='logit', mapping=None, measure='OR'),

    dict(key='chronic_knee_pain', label='Chronic knee pain', col='3773-0.0',
         family='logit', mapping=None, measure='OR'),

    dict(key='chronic_facial_pain', label='Chronic facial pain', col='4067-0.0',
         family='logit', mapping=None, measure='OR'),

    dict(key='chronic_hip_pain', label='Chronic hip pain', col='3414-0.0',
         family='logit', mapping=None, measure='OR'),

    dict(key='chronic_back_pain', label='Chronic back pain', col='3571-0.0',
         family='logit', mapping=None, measure='OR'),

    dict(key='chronic_neck_shoulder_pain',
         label='Chronic neck/shoulder pain',
         col='3404-0.0', family='logit', mapping=None, measure='OR'),

    dict(key='chronic_abdominal_pain', label='Chronic abdominal pain',
         col='3741-0.0', family='logit', mapping=None, measure='OR'),

    dict(key='chronic_widespread_pain', label='Chronic widespread pain',
         col='2956-0.0', family='logit', mapping=None, measure='OR'),

    dict(key='pain_type_num', label='Number of chronic pain sites',
         col='pain_type_num', family='ols', mapping=None, measure='β'),
]


df_Y = load_final_cluster('Hae_Bio_0.0', 2)
df_Y['final_cluster'] = df_Y['final_cluster'].replace({1: 0, 2: 1})
df = pd.read_csv(data_path + 'Diag_MDD-0.0.csv')
df = pd.merge(df, df_Y, how='inner', on='eid')
print(df['final_cluster'].value_counts())


print(df[['eid', 'Age', 'Sex_cate']].head())
conti_cols = [ c+'-0.0' for c in ['1160', '2050', '2060', '2070', '2080', '20127']] + ['pain_type_num']
cate_cols = [ c+'-0.0' for c in ['1200', '1220', '3799', '3773', '4067', '3414', '3571', '3404', '3741', '2956', '2188','2178']]

for col in cate_cols+conti_cols:
    if col not in df.columns:
        print(f"[缺失列] {col}")
        continue
    print(f"\n===== {col} =====")
    print(df[col].value_counts(dropna=False).to_string())


# ============================================================
# 2. 变量编码处理
#    负值 -1/-3、NaN、Unknown 全部设为缺失
# ============================================================
for v in VARS:
    col = v['col']

    if col not in df.columns:
        print(f'[缺失列] {col} ({v["label"]})，该变量模型将缺失')
        df[v['key']] = np.nan
        continue

    # Unknown -> NaN；-1/-3 -> NaN；其他非数值 -> NaN
    s = df[col].replace('Unknown', np.nan)
    s = pd.to_numeric(s, errors='coerce')
    s = s.replace([-1, -3], np.nan)

    # 指定编码映射
    if v.get('mapping') is not None:
        s = s.map(v['mapping'])

    # 二分类变量若为 1/2 编码，则转成 1/0；0/1 保持不变
    if v['family'] == 'logit' and v.get('mapping') is None:
        vals = set(s.dropna().unique())
        if vals.issubset({1, 2}) and 2 in vals:
            s = s.map({1: 0, 2: 1})

    df[v['key']] = s


def build_design_matrix(dd, include_const=False):
    """
    构建数值设计矩阵：
      - final_cluster: 0/1 二元，作为数值列（等价于哑变量）
      - Age: 连续
      - Sex_cate: 字符串分类，展开为哑变量（drop_first，参考组 = 字母序第一个）
    列顺序保证：
      - include_const=False -> ['final_cluster', 'Age', 'Sex_cate_*']  (OrderedModel)
      - include_const=True  -> ['const', 'final_cluster', 'Age', 'Sex_cate_*']  (NegBin)
    """
    X = dd[['final_cluster', 'Age', 'Sex_cate']].copy()
    X['final_cluster'] = X['final_cluster'].astype(float)
    X['Age'] = X['Age'].astype(float)
    X = pd.get_dummies(X, columns=['Sex_cate'], drop_first=True, dtype=float)

    # 强制 final_cluster 在第一列（OrderedModel 的 fallback 依赖）
    cols = ['final_cluster'] + [c for c in X.columns if c != 'final_cluster']
    X = X[cols]

    if include_const:
        X = sm.add_constant(X, has_constant='add')
    return X


def extract_final_cluster(res, fallback_idx):
    """
    提取 final_cluster 的 beta、95%CI、P。
    子串匹配兼容：'final_cluster'、'C(final_cluster)[T.1]'、'final_cluster_1' 等。
    fallback_idx:
      - OLS/Logit/NegBin：1（const 在第 0 位，final_cluster 在第 1 位）
      - OrderedModel：阈值个数 len(categories) - 1
    """
    params = res.params
    pvalues = res.pvalues
    ci = res.conf_int()

    if isinstance(params, pd.Series):
        matches = [idx for idx in params.index if 'final_cluster' in str(idx)]
    else:
        matches = []

    if matches:
        name = matches[0]
        beta = float(params[name])
        p = float(pvalues[name])
        ci_sub = ci.loc[name]
        lo, hi = float(ci_sub.iloc[0]), float(ci_sub.iloc[1])
    else:
        beta = float(np.asarray(params)[fallback_idx])
        p = float(np.asarray(pvalues)[fallback_idx])
        ci_arr = np.asarray(ci)
        lo, hi = float(ci_arr[fallback_idx, 0]), float(ci_arr[fallback_idx, 1])

    return beta, lo, hi, p


def fit_one_model(dd, v):
    family = v['family']
    measure = v['measure']
    model_str = f'''Q("{v['key']}") ~ C(final_cluster) + Age + C(Sex_cate)'''
    try:
        if family == 'ols':
            res = smf.ols(model_str, data=dd).fit(cov_type="HC3")
            beta, lo, hi, p = extract_final_cluster(res, fallback_idx=1)
            est, ci_lo, ci_hi = beta, lo, hi
        elif family == 'logit':
            res = smf.logit(model_str, data=dd).fit(cov_type="HC3")
            beta, lo, hi, p = extract_final_cluster(res, fallback_idx=1)
            est, ci_lo, ci_hi = np.exp(beta), np.exp(lo), np.exp(hi)
        elif family == 'ordered':
            y = dd[v['key']]
            cats = sorted(y.dropna().unique())
            y_cat = pd.Categorical(y, categories=cats, ordered=True).codes
            n_thresholds = len(cats) - 1
            # 必须：数值设计矩阵，final_cluster 在第 0 列，无 const
            X = build_design_matrix(dd, include_const=False)
            res = OrderedModel(y_cat, X, distr='logit').fit(
                method='bfgs', disp=False, maxiter=300
            )
            # 参数序: [threshold_1..threshold_{K-1}, final_cluster, Age, Sex_cate_*]
            beta, lo, hi, p = extract_final_cluster(res, fallback_idx=n_thresholds)
            est, ci_lo, ci_hi = np.exp(beta), np.exp(lo), np.exp(hi)
        else:
            raise ValueError(f'未知模型类型: {family}')

        return dict(
            estimate=est,
            ci_lo=ci_lo,
            ci_hi=ci_hi,
            p_value=p,
            measure=measure,
        )

    except Exception as e:
        print(f'[模型失败] {v["label"]}: {e}')
        return None


def summarize_by_final_cluster(dd, ycol, family):
    """
    按亚型输出描述性统计：
    - 连续变量/计数变量：均值±标准差 (n=有效分母)
    - 分类/有序变量：各等级 n(%) (n=有效分母)
    """
    out = {}

    for st, label in [(0, 'SMD'), (1, 'ESD')]:
        sub = dd.loc[dd['final_cluster'] == st, ycol].dropna()
        n = len(sub)

        if n == 0:
            out[label] = 'NA (n=0)'
            continue

        if family in ['ols', 'negbin']:
            out[label] = f'{sub.mean():.2f}±{sub.std():.2f} (n={n})'
        else:
            vc = sub.value_counts().sort_index()
            parts = []
            for k, cnt in vc.items():
                parts.append(f'{k}:{int(cnt)} ({cnt / n * 100:.1f}%)')
            out[label] = '; '.join(parts) + f' (n={n})'

    return out


# ============================================================
# 4. 逐个变量建模
# ============================================================
results = []

for v in VARS:
    if v['key'] not in df.columns:
        results.append({
            'Clinical phenotype': v['label'],
            'SMD': 'NA',
            'ESD': 'NA',
            'Valid N': np.nan,
            'Effect measure': v['measure'],
            'Adjusted estimate': np.nan,
            '95% CI': 'NA',
            'P value': np.nan,
        })
        continue

    # 每个变量独立 complete-case：
    # y、final_cluster、Age、Sex_cate 任一缺失即在该变量分析中删除
    dd = df[[v['key'], 'final_cluster', 'Age', 'Sex_cate']].dropna().copy()

    if dd.empty or dd['final_cluster'].nunique() < 2:
        results.append({
            'Clinical phenotype': v['label'],
            'SMD': 'NA',
            'ESD': 'NA',
            'Valid N': len(dd),
            'Effect measure': v['measure'],
            'Adjusted estimate': np.nan,
            '95% CI': 'NA',
            'P value': np.nan,
        })
        continue

    summ = summarize_by_final_cluster(dd, v['key'], v['family'])
    fit = fit_one_model(dd, v)

    if fit is None:
        results.append({
            'Clinical phenotype': v['label'],
            'SMD': summ['SMD'],
            'ESD': summ['ESD'],
            'Valid N': len(dd),
            'Effect measure': v['measure'],
            'Adjusted estimate': np.nan,
            '95% CI': 'NA',
            'P value': np.nan,
        })
        continue

    results.append({
        'Clinical phenotype': v['label'],
        'SMD': summ['SMD'],
        'ESD': summ['ESD'],
        'Valid N': len(dd),
        'Effect measure': fit['measure'],
        'Adjusted estimate': fit['estimate'],
        '95% CI': f'{fit["ci_lo"]:.3f}-{fit["ci_hi"]:.3f}',
        'P value': fit['p_value'],
    })

out = pd.DataFrame(results)


# ============================================================
# 5. 多重比较校正：19 个模型统一 BH-FDR
# ============================================================
def bh_fdr(pvals):
    """Benjamini-Hochberg FDR，忽略 NA。"""
    pvals = np.asarray(pvals, dtype=float)
    q = np.full(pvals.shape, np.nan)
    mask = ~np.isnan(pvals)
    if mask.sum() == 0:
        return q

    p = pvals[mask]
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q_ranked = ranked * n / np.arange(1, n + 1)
    # 从大到小累积最小值，保证单调
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.clip(q_ranked, 0, 1)

    q_sub = np.empty_like(q_ranked)
    q_sub[order] = q_ranked
    q[mask] = q_sub
    return q


out['P value'] = pd.to_numeric(out['P value'], errors='coerce')
out['FDR q'] = bh_fdr(out['P value'].values)

final_cols = [
    'Clinical phenotype',
    'SMD',
    'ESD',
    'Valid N',
    'Effect measure',
    'Adjusted estimate',
    '95% CI',
    'P value',
    'FDR q',
]
out = out[final_cols]

# ============================================================
# 6. 输出
# ============================================================
with pd.ExcelWriter(OUTPUT_File, engine='openpyxl') as writer:
    out.to_excel(writer, sheet_name='Results', index=False)
print(f'\n已保存: {OUTPUT_File}')







