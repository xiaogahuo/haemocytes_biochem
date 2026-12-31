"""Figure S5. Run python FigureS5.py from any directory. No participant-level data needed."""
from pathlib import Path
import argparse, csv, hashlib, json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from openpyxl import load_workbook
from scipy.stats import pearsonr, spearmanr

ROOT=Path(__file__).resolve().parent
# 风格配置。标签位置单独保存在 data/layout.csv。
INK,AXIS,TEAL,OCHRE='#203138','#53636a','#277987','#c27a34'
WIDTH_MM=180
LIMIT=1.30

def read_data(book):
    with (ROOT/'data/layout.csv').open(encoding='utf-8-sig') as f:
        layout={r['marker']:r for r in csv.DictReader(f)}
    wb=load_workbook(book,read_only=True,data_only=True)
    rows=wb['S12'].iter_rows(min_row=3,values_only=True)
    head=[str(c).replace('’',"'").strip() for c in next(rows)]
    i,j,k=[head.index(h) for h in ['Biomarker',"Original: Cohen's d","Adjusted: Cohen's d"]]
    points={}
    for rownum,row in enumerate(rows,4):
        name=str(row[i]).strip()
        if name not in layout and row[j] is None and row[k] is None: continue
        if name not in layout or name in points: raise ValueError(f'S12 第{rownum}行指标重复或未知: {name}')
        if not all(isinstance(row[t],(float,int)) and np.isfinite(row[t]) for t in (j,k)):
            raise ValueError(f'{name}: 缺失或非数值效应量')
        points[name]=(row[j],row[k],rownum)
    wb.close()
    if set(points)!=set(layout) or len(points)!=61: raise ValueError(f'请核对指标: {set(layout)-set(points)}')
    return layout,points

def draw(book,out):
    layout,points=read_data(book)
    out.mkdir(exist_ok=True,parents=True)
    x,y=np.array([v[:2] for v in points.values()]).T
    if np.ptp(x)==0 or np.ptp(y)==0: raise ValueError('无法计算常数序列的相关系数')
    if np.abs([x,y]).max()>=LIMIT: raise ValueError('数据超出坐标范围，请增大 LIMIT 并复核标签')
    r=float(pearsonr(x,y)[0]);rho=float(spearmanr(x,y)[0])
    agree=int((x*y>0).sum());n=len(x)
    stats=dict(source=book.name,sha256=hashlib.sha256(book.read_bytes()).hexdigest(),
               sheet='S12',n=n,pearson_r=r,spearman_rho=rho,same_direction=agree,percentage=100*agree/n)
    (out/'statistics.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
    with (out/'points.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['S12_row','marker','group','original_d','adjusted_d','same_direction'])
        for name,(a,b,row) in points.items():w.writerow([row,name,layout[name]['group'],a,b,int(a*b>0)])
    print(f'Pearson r = {r:.6f}, Spearman rho = {rho:.6f}, same direction = {agree}/{n} ({agree/n:.1%})')
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
        'svg.fonttype':'none','pdf.fonttype':42,'text.color':INK,'axes.labelcolor':INK,
        'mathtext.fontset':'dejavusans','axes.unicode_minus':True,'svg.hashsalt':'FigureS5'})
    fig=plt.figure(figsize=(WIDTH_MM/25.4,WIDTH_MM/25.4*2019/2048))
    ax=fig.add_axes([210/2048,199/2019,1766/2048,1766/2019])
    ax.set(xlim=(-LIMIT,LIMIT),ylim=(-LIMIT,LIMIT),aspect='equal')
    for side,sp in ax.spines.items():
        sp.set_visible(side in ('left','bottom'));sp.set_color(AXIS);sp.set_linewidth(.82)
    ticks=np.arange(-1,1.01,.5)
    for setter in [ax.set_xticks,ax.set_yticks]:
        setter(ticks,[f'{v:.1f}'.replace('-','−') if v else '0' for v in ticks])
    ax.tick_params(length=4,width=.7,color=AXIS,labelcolor=INK,labelsize=10.2,pad=4)
    ax.set_xlabel('Cohen’s $d$ (original clustering)',fontsize=12,labelpad=10)
    ax.set_ylabel('Cohen’s $d$ (reclustering after adjustment for age and sex)',fontsize=12,labelpad=5)
    ax.axhline(0,color='#becac8',lw=.56,zorder=0);ax.axvline(0,color='#becac8',lw=.56,zorder=0)
    ax.plot([-LIMIT,LIMIT],[-LIMIT,LIMIT],color='#778184',lw=.9,ls=(0,(4.6,3.8)),zorder=1)
    for h,t in enumerate([f'Pearson $r$ = {r:.3f}',f'Spearman $ρ$ = {rho:.3f}',f'Same direction: {agree}/{n} ({agree/n:.1%})']):
        ax.text(.037,.94-h*.038,t,transform=ax.transAxes,fontsize=11,va='baseline')
    for name,(a,b,_) in points.items():
        spec=layout[name];is_hema=spec['group']=='Hematology';bold=bool(spec['dx_pt'])
        if bold:
            ax.annotate(name,(a,b),xytext=(float(spec['dx_pt']),float(spec['dy_pt'])),
                textcoords='offset points',ha='center',va='center',fontsize=9.7,fontweight='bold',
                arrowprops=dict(arrowstyle='-',lw=.62,color='#617078',shrinkA=0,shrinkB=4.7),zorder=5)
        ax.plot(a,b,ls='none',marker='o' if is_hema else 's',ms=(7.8 if is_hema else 6.9) if bold else (6.5 if is_hema else 5.8),
            mec='white',mew=.6,mfc=TEAL if is_hema else OCHRE,alpha=1 if bold else .82,zorder=4 if bold else 3,
            gid='marker-'+str(points[name][2]))
    for idx,(group,count,color,mark,label) in enumerate([('Hematology',31,TEAL,'o','Hematological'),('Biochemistry',30,OCHRE,'s','Biochemical')]):
        if sum(v['group']==group for v in layout.values())!=count:raise ValueError(group)
        y0=.162-idx*.0425
        ax.plot(.626,y0,marker=mark,ms=7.7 if idx==0 else 6.8,mec='white',mfc=color,transform=ax.transAxes)
        ax.text(.65,y0,f'{label} measures ({count})',fontsize=9.9,va='center',transform=ax.transAxes)
    ax.plot([.609,.644],[.077]*2,color='#778184',lw=.9,ls=(0,(4.6,3.8)),transform=ax.transAxes)
    ax.text(.65,.077,'Line of equality ($y=x$)',fontsize=9.9,va='center',transform=ax.transAxes)
    for ext,dpi,kw in [('svg',300,{}),('pdf',300,{}),('png',300,{}),('tiff',600,{'pil_kwargs':{'compression':'tiff_lzw'}})]:
        fig.savefig(out/('FigureS5.'+ext),dpi=dpi,facecolor='white',**kw)
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=ROOT/'data/BBI_Supplementary_Tables_1229.xlsx')
    p.add_argument('--out',type=Path,default=ROOT/'output')
    args=p.parse_args()
    draw(args.input,args.out)
