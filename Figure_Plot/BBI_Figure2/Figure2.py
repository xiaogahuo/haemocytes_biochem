"""Figure 2 A–D. 只在下方设置两个输入路径。"""
from pathlib import Path
import argparse, io, base64, shutil, subprocess
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape
import numpy as np
import pandas as pd
from PIL import Image

BASE = Path(__file__).resolve().parent
EXCEL_PATH = BASE / "Figure2_data.xlsx"
CASE_DATA_PATH = Path("/data/UKBioBank/.../Hae_bio/dataset/Diag_MDD-0_Samples13139.csv")  # 改成你的全量标准化病例 CSV

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--book',type=Path,default=EXCEL_PATH)
parser.add_argument('--cases',type=Path,default=CASE_DATA_PATH)
parser.add_argument('--out',type=Path,default=BASE/'output')
parser.add_argument('--preview',action='store_true',help='仅用于显式指定的子样本')
args=parser.parse_args()
for path in [args.book,args.cases]:
    if not path.is_file():parser.error(f'请核对输入路径：{path}')
    print('输入',path.resolve())
xlsx=pd.ExcelFile(args.book,engine='openpyxl')
out=args.out
out.mkdir(parents=True,exist_ok=True)
def load_table(sheet):
    frame=pd.read_excel(xlsx,sheet_name=sheet)
    frame.to_csv(out/f'{sheet}_source.csv',index=False,encoding='utf-8-sig')
    return frame
red,blue,ink,grey='#b35540','#2f718f','#232f33','#516167'
svg=['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="1536" height="2048" viewBox="0 0 1536 2048" font-family="Arial,Liberation Sans,sans-serif">']
add=svg.append
def t(x,y,v,s=19,c=ink,a='middle',b=False):
    # 按文字层级调整字号，固定基线与栏目宽度。
    s={17:18,18:18.5,19:20,20:20.5,22:22.5,23:24,25:25.5,33:34}.get(s,s)
    style='italic' if v=='k' else 'normal'
    add(f'<text font-style="{style}" x="{x}" y="{y}" fill="{c}" text-anchor="{a}" font-size="{s}" font-weight="{700 if b else 400}">{escape(str(v))}</text>')
def rect(x,y,w,h,c):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
def line(x,y,u,v,c=grey,w=1,d='none'):
    add(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
def dot(x,y,r,c,stroke='none',opacity=1):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{stroke}" stroke-width="2" opacity="{opacity}"/>')
rect(0,0,1536,2048,'white')


def panel_A():
    add('<g id="A">')
    t(27,36,'A',33,b=True)
    grid=load_table('A')
    selected=grid.loc[grid.selected==1]
    if len(selected)!=1 or len(grid)!=480:raise ValueError('请检查参数网格与选定配置')
    if grid.groupby('k').size().to_dict()!={k:80 for k in range(2,8)}: raise ValueError('Invalid grid')
    rng=np.random.default_rng(42)
    for x,key,title,top,scale in zip([72,584,1093],['Silhouette','CH','DB'],['Silhouette score','Calinski–Harabasz index (×10³)','Davies–Bouldin index'],[1,120,2],[1,1000,1]):
        t(x+212,34,title,23)
        Y=lambda v:211-157*v/top
        line(x,54,x,211);line(x,211,x+424,211);t(x-15,239,'k')
        for v in np.linspace(0,top,5):
            line(x-5,Y(v),x,Y(v));t(x-11,Y(v)+6,f'{v:g}',19,grey,'end')
        for k,g in grid.groupby('k'):
            m=x+(k-1.5)*424/6
            v=g['Optimized '+key].to_numpy()/scale
            q,med,p=np.percentile(v,[25,50,75]);f=1.5*(p-q)
            lo,hi=Y(v[v>=q-f].min()),Y(v[v<=p+f].max())
            line(m,hi,m,lo,"#708590",1.25)
            for y in [hi,lo]:line(m-8,y,m+8,y,"#708590",1.25)
            rect(m-18,Y(p),36,Y(q)-Y(p),'#829fb2' if k==selected.k.iloc[0] else '#dce6eb')
            add(f'<rect x="{m-18}" y="{Y(p)}" width="36" height="{Y(q)-Y(p)}" fill="none" stroke="#728792" stroke-width="1.25"/>')
            for a in v:dot(m+rng.uniform(-17,17),Y(a),1.9,'#405967',opacity=.24)
            line(m-18,Y(med),m+18,Y(med),ink,2)
            t(m,239,k,20,'#365668' if k==selected.k.iloc[0] else grey,b=k==selected.k.iloc[0])
            if k==selected.k.iloc[0]:
                y=Y(selected['Optimized '+key].iloc[0]/scale)
                add(f'<path d="M{m} {y-8}l8 8 -8 8 -8 -8Z" fill="{ink}" stroke="white"/>')
    add('</g>')


def panel_B():
    add('<g id="B">')
    t(27,286,'B',33,b=True)
    source=load_table('B')
    groups=source.Domain.unique().tolist()
    rows=[source.loc[source.Domain==group,'CSV_key'].tolist() for group in groups]
    cols=sum(rows,[])
    if len(cols)!=61 or len(groups)!=11:raise ValueError('检查B表的指标数量与分类')
    aliases=dict(zip(source.CSV_key,source.Abbreviation))
    # 输入是一行一人的标准化矩阵，不能用汇总表代替。
    df=pd.read_csv(args.cases,sep=None,engine='python',encoding='utf-8-sig')
    def norm(v):
        return ''.join(c for c in str(v).casefold() if c.isalnum())
    matches={}
    for field in ['final_cluster']+cols:
        options={norm(field),norm(aliases.get(field,field))}
        hits=[v for v in df.columns if norm(v) in options]
        matches[field]=hits
    report=pd.DataFrame([dict(required=k,alternative=aliases.get(k,''),found='|'.join(map(str,v))) for k,v in matches.items()])
    report.to_csv(out/'B_columns.csv',index=False)
    errors={k:v for k,v in matches.items() if len(v)!=1}
    if errors:raise ValueError(f'缺失或重名列 {errors}。详见 B_columns.csv')
    df=df.rename(columns={v[0]:k for k,v in matches.items()})
    group=df.final_cluster.astype(str).str.strip().str.upper().replace({'SMD':'1','ESD':'2'})
    df['final_cluster']=pd.to_numeric(group,errors='coerce')
    if not df.final_cluster.isin([1,2]).all():
        raise ValueError('final_cluster 必须为1和2，或SMD和ESD。请勿混入HC。')
    x=df[cols].apply(pd.to_numeric,errors='coerce').astype(float)
    bad=(~np.isfinite(x)).sum()
    report['invalid_values']=[0]+bad.tolist()
    report.to_csv(out/'B_columns.csv',index=False)
    if bad.sum():raise ValueError(f'请使用填补并标准化后的矩阵。无效值列及数量 {bad[bad>0].to_dict()}')
    a,b=[x.loc[df.final_cluster==k] for k in (1,2)]
    n,m=len(a),len(b)
    if min(n,m)<2:raise ValueError('两组均需至少2人')
    # 以临床表中有效人数作下界；实际绘制的人数始终按病例文件计算。
    limits=pd.concat([pd.read_excel(xlsx,sheet_name=k,usecols=['group','valid_n']) for k in ('C','D')]).groupby('group').valid_n.max()
    if not args.preview and (n<limits['SMD'] or m<limits['ESD']):
        raise ValueError(f'CSV 人数低于临床表中的有效人数。SMD={n}, ESD={m}。子样本检查请显式加 --preview。')
    audit=source.set_index('CSV_key',verify_integrity=True).loc[cols]
    means=audit[['HC_z_S1','SMD_z_S1','ESD_z_S1','Cohen_d_S12']].copy()
    means.columns=['HC','SMD','ESD','d']
    if len(means)!=61 or not np.isfinite(means.to_numpy()).all():
        raise ValueError('缺少正式三组 z 值或效应量')
    check=means.copy()
    check['CSV_SMD']=a.mean()
    check['CSV_ESD']=b.mean()
    check['diff_SMD']=check.CSV_SMD-check.SMD
    check['diff_ESD']=check.CSV_ESD-check.ESD
    check.to_csv(out/'B_input_check.csv')
    if not args.preview and check[['diff_SMD','diff_ESD']].abs().max().max()>0.001:
        print('警告：病例均值与S1有差异，请核对B_input_check.csv中的分组和标准化。')
    print(f'B: SMD={n}, ESD={m}, HC z=61/61')
    d=means['d']
    means.to_csv(out/'B_summary.csv')
    matrix=pd.concat([a,b]).T
    # 不额外导出个体矩阵。
    def colors(values):
        palette=np.array([list(bytes.fromhex(c)) for c in '08366a 2166ac 4393c3 92c5de d1e5f0 f7f7f7 fddbc7 f4a582 d6604d b2182b 67001f'.split()])
        return np.stack([np.interp(values,np.linspace(-1,1,11),p) for p in palette.T],axis=-1).round().astype('uint8')
    # 另存无文字的热图，用来检查 SVG 软件是否正确渲染。
    heat=Image.new('RGB',(3104,4552),'white')
    py=0
    for block in rows:
        for key in block:
            cut=round(3104*n/(n+m))
            for part,x0,w in [(a,0,cut),(b,cut,3104-cut)]:
                im=Image.fromarray(colors(part[key].to_numpy()[None,:]/3))
                im=im.resize((w,1),Image.Resampling.BOX if im.width>w else Image.Resampling.NEAREST)
                heat.paste(im.resize((w,72),Image.Resampling.NEAREST),(x0,py))
            py+=72
        py+=16
    heat.save(out/'B_individual.png')
    def raster(x,y,w,h,arr):
        # 每个个体均保留一个原始像素，固定画幅。
        # 每个亚型独立处理，组间不混色。完整数值保存在 B_z.csv。
        img=Image.fromarray(colors(arr))
        # 防止部分 SVG 阅读器忽略仅 1 px 高的嵌入图像。
        img=img.resize((img.width,int(h)),Image.Resampling.NEAREST)

        buf=io.BytesIO()
        img.save(buf,'PNG')
        add(f'<image x="{x}" y="{y}" width="{w}" height="{h}" preserveAspectRatio="none" xlink:href="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}"/>')
    if args.preview:
        t(283,274,'Preview: individual subset · full cohort summaries',17,grey,'start')
    split=283+776*n/(n+m)
    for l,r,name,num,c in [(283,split,'SMD',n,red),(split,1059,'ESD',m,blue)]:
        rect(l,316,r-l-1,11,c);t((l+r)/2,306,f'{name} (n = {num:,})',23,c,b=True)
    t(1162,279,'Mean z score',22);t(1390,279,'Cohen’s d',22)
    for i,(label,c) in enumerate(zip(['HC','SMD','ESD'],[grey,red,blue])):
        t(1108+54*i,308,label,19,c,b=True);rect(1082+54*i,316,52,7,c)
    for x,label,c in [(1321,'Higher in ESD',blue),(1460,'Higher in SMD',red)]:t(x,308,label,17,c,b=True)
    lim=max(1.2,np.ceil(d.abs().max()*10)/10)
    line(1390,321,1390,1470)
    y=331
    for group,keys,c in zip(groups,rows,'b58b5e a4a558 b38d81 68948e ac7585 849aa9 93839c 508987 b57262 ad965f 728aa1'.split()):
        h=18*len(keys)
        rect(166,y,11,h,'#'+c)
        for j,label in enumerate(group.split('|')):t(154,y+h/2+7+j*21-10*group.count('|'),label,20,ink,'end')
        for j,key in enumerate(keys):
            zrow=matrix.loc[[key]].to_numpy()/3
            raster(283,y+18*j,split-283,18,zrow[:,:n])
            raster(split,y+18*j,1059-split,18,zrow[:,n:])
        line(split,y,split,y+h,'white',1.5)
        for key in keys:
            label=aliases[key]
            t(274,y+15,label,18,ink,'end',bool(audit.loc[key,'Bold']))
            for i,v in enumerate(means.loc[key].iloc[:3]):
                rect(1082+i*54,y,53,18,'#'+colors(v/.75).tobytes().hex())
            w=d[key]*125/lim
            if np.isfinite(w):rect(1390+min(0,w),y+1,abs(w),15,red if w>0 else blue)
            y+=18
        y+=4
    t(283,1499,'Individual z score',19,ink,'start')
    for x,w,v in [(470,370,3),(1082,162,.75),(1265,250,lim)]:
        if x<1265:raster(x,1484,w,13,np.linspace(-1,1,512)[None,:])
        else:
            line(x,1484,x+w,1484,'#8b9396')
            for tick in (x,x+w/2,x+w):line(tick,1484,tick,1490,'#8b9396')
        for j,val in enumerate([-v,0,v]):t(x+w*j/2,1518,f'{val:g}',18,grey,['start','middle','end'][j])
    add('</g>')


def panel_CD(panel):
    data=load_table(panel)
    forest='#344f56'
    left,start,title=(15,605,'Symptoms and general health') if panel=='C' else (786,1361,'Chronic pain')
    subset=data[data.panel==panel]
    names=subset.phenotype.unique()
    if len(names)!=8:raise ValueError('Unexpected number of phenotypes')
    add(f'<g id="{panel}">')
    t(left,1569,panel,33,ink,'start',True);t(left+39,1569,title,25,ink,'start',True)
    X=lambda v:start+(v-.35)*145/.7
    t(start+72,1615,'Adjusted OR',20,b=True)
    for v in [.4,.7,1]:
        line(X(v),1638,X(v),1964,'#969da0' if v==1 else '#e6eaeb',1,'5 5' if v==1 else 'none')
        t(X(v),1989,f'{v:g}',18,grey)
    if panel=='D':
        t(1137,1615,'Unadjusted prevalence (%)',20,b=True)
        for v in range(0,41,10):
            line(979+v*7.9,1638,979+v*7.9,1964,'#e6eaeb');t(979+v*7.9,1989,v,18,grey)

    for j,label in enumerate(names):
        rows=subset[subset.phenotype==label]
        if rows[['OR_ESD_vs_SMD','CI_low','CI_high','q']].nunique(dropna=False).max()!=1:
            raise ValueError(f'{panel} {label}: 同一表型的OR、CI或q不一致')
        r=rows.iloc[0]
        est,lo,hi=r.OR_ESD_vs_SMD,r.CI_low,r.CI_high
        if not .35<=lo<=est<=hi<=1.05:raise ValueError(label)
        y=[1653,1693,1733,1773,1821,1861,1908,1948][j]
        t(left,y+7,label,19,ink,'start')
        line(X(lo),y,X(hi),y,forest,3.2)
        dot(X(est),y,6.2,forest if r.q<.05 else 'white',forest)
        for name,c,pal in [('SMD',red,['#f1e7e3','#e4b8ab','#ce8b79',red]),('ESD',blue,['#e2edef','#aecdd7','#72a3b5',blue])]:
            g=int(name=='ESD')
            sub=rows[rows.group==name]
            counts=sub['count'].to_numpy()
            size=len(counts)
            if not 2<=size<=4 or sum(counts)!=sub.valid_n.iloc[0]:raise ValueError(label)
            pct=sub['percent'].to_numpy(float)
            if not np.isfinite(pct).all() or np.any(pct<0) or abs(pct.sum()-100)>0.1:
                raise ValueError(f'{panel} {label} {name} 百分比合计异常')
            if panel=='D':
                rect(979,y-13+15*g,pct[1]*7.9,13,('#b55e49' if g==0 else '#3a7591'))
                if not j:rect(1307+122*g,1552,24,16,c);t(1340+122*g,1567,name,20,c,'start',True)
            else:
                x=241+178*g
                if not j:
                    t(x+77,1615,name,21,c,b=True);line(x,1964,x+155,1964)
                    for k,val in enumerate(['0','50','100%']):t(x+77.5*k,1989,val,18,grey,['start','middle','end'][k])
                for p,color in zip(pct,[pal[0]]+pal[1:size-1]+[c]):
                    rect(x,y-13,max(0,1.55*p-.8),25,color);x+=1.55*p
                if not j:
                    for k,color in enumerate(pal):rect(74+20*k,1972+g*10,19,9,color)

    add('</g>')


def finish():
    forest="#344f56"
    t(15,1988,'Lower',17,grey,'start');t(162,1988,'Higher',17,grey,'start')
    t(15,2031,'C–D',20,ink,'start',True)
    t(69,2031,'ORs (95% CIs) were adjusted for age and sex, with SMD as the reference group.',19,grey,'start')
    for x,op in [(1069,'<'),(1340,'≥')]:
        dot(x,2024,5,forest if op=='<' else 'white',forest);t(x+17,2031,'FDR q '+op+' 0.05',19,grey,'start')
    add('</svg>')
    root=ET.fromstring(''.join(svg))
    assert all(root.find(f".//*[@id='{k}']") is not None for k in 'ABCD')
    if any('N/A' in ''.join(el.itertext()) for el in root.iter() if el.tag.endswith('}text')): raise ValueError('绘图文字含 N/A，请核查数据')
    stem='Figure2_preview' if args.preview else 'Figure2'
    dest=out/(stem+'.svg')
    dest.write_text('\n'.join(svg),encoding='utf8')
    print('A–D SVG:',dest)
    # 独立输出 B 面板，保留文字、分组色条、均值和效应量。
    bfile=out/(stem+'_B.svg')
    start=svg.index('<g id="B">')
    end=svg.index('<g id="C">')
    bfile.write_text(svg[0].replace('height="2048"','height="1280"').replace('0 0 1536 2048','0 252 1536 1280')+
        '<rect x="0" y="252" width="1536" height="1280" fill="white"/>'+''.join(svg[start:end])+'</svg>',encoding='utf8')
    ET.parse(bfile)
    print('B SVG:',bfile)
    for path in [dest,bfile]:
        exe=shutil.which('inkscape')
        if exe:
            status=subprocess.run([exe,str(path),'-w','3072','-o',str(path.with_suffix('.png'))])
            if status.returncode==0:continue
        try:
            import cairosvg
            cairosvg.svg2png(url=str(path),write_to=str(path.with_suffix('.png')),scale=2)
        except Exception as error:
            print('SVG 已成功保存。整图转 PNG 可安装 Inkscape 或 CairoSVG。',error)

if __name__=='__main__':
    print('输出目录',out.resolve())
    panel_A()
    panel_B()
    panel_CD('C')
    panel_CD('D')
    finish()
