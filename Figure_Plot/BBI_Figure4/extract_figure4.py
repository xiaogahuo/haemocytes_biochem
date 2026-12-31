"""Linux | python3 extract_figure4_v2.py | Python >=3.9
默认两个 GWAS 共用 0_VS_1 下同一套 GRCh37 BIM。如存在多套映射，请用 --bim 指定匹配的文件。
"""
import argparse,glob,gzip,math,os
from pathlib import Path
import csv
from collections import defaultdict
P=argparse.ArgumentParser(description=__doc__)
BASE=Path('/data/UKBioBank/bed_Data/Hae_Biochem_Clusterings_NUM2')
P.add_argument('--base',type=Path,default=BASE)
P.add_argument('--bim',nargs='+',help='指定一个或多个 BIM 文件、目录或通配符')
P.add_argument('--out',type=Path)
args=P.parse_args()
args.smd=args.base/'0_VS_1/0_VS_1_gwas_summary.txt.gz'
args.esd=args.base/'0_VS_2/0_VS_2_gwas_summary.txt.gz'
for f in [args.smd,args.esd]:
    if not f.is_file(): P.error('找不到 GWAS 文件 '+str(f))
    print('GWAS:',f,flush=True)
out=args.out or args.base/'Figure4_regions'
out.mkdir(parents=True,exist_ok=True)
paths=set()
for item in args.bim or [str(args.base/'0_VS_1')]:
    if Path(item).is_dir():
        matches=[p for p in Path(item).rglob('*') if p.is_file() and p.name.lower().endswith(('.bim','.bim.gz'))]
    else:
        matches=[Path(p) for p in glob.glob(item) if Path(p).is_file()]
    if not matches:P.error('找不到 BIM 文件 '+item)
    paths.update(p.resolve() for p in matches)
print('BIM files:',len(paths),'Output:',out,flush=True)
regions=[('SMD',args.smd,'17',44861003,'rs199504',3.692e-8),('ESD',args.esd,'6',117785047,'rs6936540',2.259e-8)]
def op(path):
    return (gzip.open if str(path).lower().endswith('.gz') else open)(path,'rt',encoding='utf-8-sig')
def chrom(x):
    return x.lower().removeprefix('chr')
mapping={}
bim=defaultdict(set)
for path in sorted(paths):
        print('Reading',path,flush=True)
        with op(path) as f:
            for line in f:
                if not line.strip():continue
                r=line.split()
                if len(r)!=6:raise ValueError('BIM 应为无表头六列文件 '+str(path))
                ch=chrom(r[0])
                if ch not in ('17','6'):continue
                pos=int(r[3]);rs=r[1]
                if abs(pos-({'17':44861003,'6':117785047}[ch]))<=250000 and rs not in ('.','0','NA'):
                    bim[rs].add(tuple(sorted(x.upper() for x in r[4:6])))
                    if mapping.setdefault(rs,(ch,pos))!=(ch,pos):raise ValueError('同一 SNP 映射到多个位置 '+rs)
for name,_,ch,center,lead,_ in regions:
    count=sum(1 for c,b in mapping.values() if c==ch)
    print(name,'BIM window IDs:',count,lead,mapping.get(lead),flush=True)
    if mapping.get(lead)!=(ch,center):
        P.error(f'{name} 主位点 {lead} 坐标应为 chr{ch}:{center}，请检查 BIM 版本及覆盖范围')
def run(name,path,ch,center,lead,expected):
    rows=[];missing=0;hits=[];records=defaultdict(list)
    with op(path) as f:
        header=next(x for x in f if x.strip() and not x.startswith('##'))
        sep='\t' if '\t' in header else (',' if ',' in header else None)
        h=header.strip().lstrip('#').lower().split(sep)
        def col(*opts):return next((h.index(v) for v in opts if v in h),None)
        si=col('rsid','snp','id','markername');pi=col('p','pval','p_value','pvalue')
        ci=col('chr','chrom','chromosome');bi=col('bp','pos','position');ti=col('test')
        if None in (si,pi):raise ValueError('需要 SNP ID 及未取对数的 P 列')
        direct=None not in (ci,bi)
        if not direct and mapping.get(lead)!=(ch,center):raise ValueError('缺少坐标，请提供含 '+lead+' 的匹配 GRCh37 .bim 文件')
        ai,aj=col("a1","alt","ea"),col("a2","ref","nea")
        for number,line in enumerate(f,2):
            if not line.strip():continue
            r=line.rstrip('\r\n').split(sep)
            if ti is not None and r[ti].upper()!='ADD':continue
            rs=r[si]
            if direct:
                if chrom(r[ci])!=ch:continue
                pos=int(r[bi])
            else:
                if rs not in mapping or mapping[rs][0]!=ch:continue
                pos=mapping[rs][1]
            if abs(pos-center)>250000:continue
            if r[pi].upper() in ('NA','NAN','.',''):missing+=1;continue
            p=float(r[pi])
            if not 0<p<=1:raise ValueError('P 异常 '+rs)
            a,b=(r[ai].upper(),r[aj].upper()) if None not in (ai,aj) else ("","")
            records[rs].append((pos,a,b,r[pi],number,tuple(r)))
    report=target/(name+"_duplicates.tsv")
    dropped=review=duplicates=0
    with report.open("w",encoding="utf-8-sig",newline="") as fp:
        writer=csv.writer(fp,delimiter="\t")
        writer.writerow(["CHR","BP","rsID","record","action","BIM_pairs","check"]+h)
        for rs,group in records.items():
            seen=set()
            pairs=defaultdict(set)
            for pos,a,b,p,no,raw in group:
                pairs[pos,tuple(sorted((a,b)))].add(raw)
            if len(group)>1:duplicates+=1
            for pos,a,b,p,no,raw in group:
                pair=tuple(sorted((a,b)))
                flag=[]
                if len(pairs[pos,pair])>1:flag.append("different_records_same_pair")
                if not a or not b or pair not in bim[rs]:flag.append("verify_BIM_alleles")
                if raw in seen:
                    action="drop_exact_copy";dropped+=1
                else:
                    seen.add(raw)
                    action="keep"
                    if flag and len(group)>1: review+=1
                    if rs==lead:hits.append((pos,float(p)))
                    rows.append((pos,rs,p,a,b))
                if len(group)>1:
                    writer.writerow([ch,pos,rs,no,action,";".join("/".join(t) for t in sorted(bim[rs])),",".join(flag) or "OK",*raw])
    print(name,"duplicate IDs:",duplicates,"exact copies removed:",dropped,"retained rows to review:",review,report,flush=True)
    if review:print("请先核查报告 check 列，未自动选择某个 P 值。")
    if len(hits)!=1 or hits[0][0]!=center:raise ValueError('未找到唯一正确主位点 '+lead+'，检查是否使用了全量文件及正确版本')
    if not math.isclose(hits[0][1],expected,rel_tol=.001):raise ValueError(f'{lead} P={hits[0][1]} 与定稿 {expected} 不一致，请检查分析版本和分组')
    rows.sort()
    if not rows[0][0]<center<rows[-1][0]:raise ValueError('区域未覆盖主位点两侧')
    dest=out/(name+'.tsv.gz')
    with gzip.open(dest,'wt',encoding='utf-8') as f:
        f.write('CHR\tBP\tSNP\tP\tA1\tA2\n')
        for pos,rs,p,a,b in rows:f.write(f'{ch}\t{pos}\t{rs}\t{p}\t{a}\t{b}\n')
    print(name,len(rows),'variants',rows[0][0],rows[-1][0],lead,hits[0][1],'missing P',missing,flush=True)
# 先完成两组检查，再替换输出
from tempfile import TemporaryDirectory
target=out
with TemporaryDirectory(dir=target) as temp:
    out=Path(temp)
    for region in regions:run(*region)
    for name in ['SMD.tsv.gz','ESD.tsv.gz']:
        os.replace(out/name,target/name)
        print('Saved:',target/name)
print('请核对坐标文件覆盖全部质控后 SNP。程序无法判断未匹配 rsID 的位置。')
