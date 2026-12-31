"""Linux Figure 3. python Figure3_linux.py
ESD auto-selects its own 22 BIM files when available. --map overrides both, --esd-map overrides ESD.
Pass --smd, --esd, --table or --out to override individual paths.
"""
import argparse, base64, io, sqlite3, tempfile, gzip, math, shutil, subprocess
from pathlib import Path
from xml.sax.saxutils import escape
from decimal import Decimal, ROUND_HALF_UP
import pandas as pd
import numpy as np
from PIL import Image, ImageDraw

base=Path(__file__).resolve().parent
data=base/'data'
parser=argparse.ArgumentParser(description=__doc__)
for name in ['smd','esd','map','out']:
    parser.add_argument('--'+name,type=Path)
parser.add_argument('--table',type=Path,default=data/'S21_22.xlsx')
parser.add_argument('--allow-partial',action='store_true',help='diagnostic plots only')
parser.add_argument('--esd-map',type=Path)
args=parser.parse_args()
explicit_map=args.map
root=Path('/data/UKBioBank/bed_Data/Hae_Biochem_Clusterings_NUM2')
args.smd=args.smd or root/'0_VS_1/0_VS_1_gwas_summary.txt.gz'
args.esd=args.esd or root/'0_VS_2/0_VS_2_gwas_summary.txt.gz'
args.map=args.map or root/'0_VS_1'
for path in (args.smd,args.esd,args.table):
    if not path.is_file(): parser.error('File not found: '+str(path))
    print('Input:',path,flush=True)
if args.smd and args.esd and args.smd.resolve()==args.esd.resolve():
    parser.error('Please choose different GWAS files')
def maps():
    if not args.map: return []
    if args.map.is_file(): return [args.map]
    paths=[args.map/f'step2_chr{i}.bim' for i in range(1,23)]
    missing=[p.name for p in paths if not p.is_file()]
    if missing: parser.error('Missing BIM files: '+', '.join(missing))
    return paths
if not args.map: parser.error('V4 requires --map pointing to the BIM directory or merged file.')
map1=maps()
map2=map1
if args.esd_map:
    args.map=args.esd_map
    map2=maps()
elif not explicit_map:
    candidates=[args.esd.parent/f'step2_chr{i}.bim' for i in range(1,23)]
    if all(p.is_file() for p in candidates): map2=candidates
    else: print('ESD does not have a complete separate BIM set. Using SMD map.',flush=True)
def map_chunks():
    for i,path in enumerate(mapfiles,1):
        print('Indexing',path.name,flush=True)
        for df in chunks(path):
            if len(mapfiles)==22 and not coords(df)[0].eq(i).all():
                raise ValueError('Chromosome mismatch in '+str(path))
            yield df
if bool(args.smd)!=bool(args.esd): parser.error('Supply both --smd and --esd')
sample=False
from datetime import datetime
out=args.out or base/'output'/datetime.now().strftime('%Y%m%d_%H%M%S')
print('Output:',out,flush=True)
out.mkdir(exist_ok=True,parents=True)
files=[args.smd,args.esd]
B,C=[pd.read_excel(args.table,i,header=2,nrows=count) for i,count in [(0,3),(1,53)]]
if B.iloc[:,0].tolist()!=['rs199504','rs6936540','rs442282'] or len(C)!=53 or C.columns[20]!='Δrg':
    raise ValueError('Check S21/S22 headers and order')
B.to_csv(out/'B.csv',index=False,encoding='utf-8-sig')
bands=['17q21.31','6q22.1','12q15']
# GRCh37 primary autosomes, 1-based BP. Shared physical scale across both tracks.
length=np.array([249250621,243199373,198022430,191154276,180915260,171115067,159138663,146364022,141213431,135534747,135006516,133851895,115169878,107349540,102531392,90354753,81195210,78077248,59128983,63025520,48129895,51304566])
edges=np.r_[0,length.cumsum()]
X=90+1422*edges/edges[-1]
def chunks(path):
    lower=path.name.lower().removesuffix('.gz')
    if lower.endswith(('.bim','.map')):
        yield from pd.read_csv(path,sep=r'\s+',header=None,usecols=[0,1,3],names=['chr','snp','skip','bp','a1','a2'] if lower.endswith('.bim') else ['chr','snp','skip','bp'],chunksize=120000,dtype=str)
        return
    kw=dict(sep=',' if lower.endswith('.csv') else r'\s+',dtype=str)
    fields={}
    for k in pd.read_csv(path,nrows=0,**kw).columns:
        name=k.lower().lstrip('#')
        for key,aliases in dict(snp=['snp','rsid','id','markername'],chr=['chr','chrom','chromosome'],bp=['bp','pos','position','base_pair_location'],p=['p','pval','p_value','pvalue']).items():
            if name in aliases: fields.setdefault(key,k)
    if 'snp' not in fields: raise ValueError(f'Missing SNP ID in {path}')
    for df in pd.read_csv(path,usecols=list(fields.values()),chunksize=120000,**kw):
        yield df.rename(columns={v:k for k,v in fields.items()}).reset_index(drop=True)
def coords(df):
    ch=pd.to_numeric(df.chr.str.replace('(?i)^chr','',regex=True),errors='coerce')
    bp=pd.to_numeric(df.bp,errors='coerce')
    return ch,bp
def valid(ch,bp):
    return (ch.isin(range(1,23)) & bp.ge(1) & (bp%1==0) & bp.le(ch.map(dict(enumerate(length,1)))))
def index_map(db):
    # Disk-backed index keeps a multi-million-variant map outside RAM.
    db.executescript('PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; CREATE TABLE m(id TEXT PRIMARY KEY,c INT,b INT) WITHOUT ROWID;')
    for df in map_chunks():
        ch,bp=coords(df)
        ok=valid(ch,bp)&df.snp.notna()&~df.snp.isin(['.','0'])
        db.executemany('INSERT INTO m VALUES(?,?,?) ON CONFLICT(id) DO UPDATE SET c=0 WHERE c!=excluded.c OR b!=excluded.b',zip(df.snp[ok],ch[ok].astype(int),bp[ok].astype(int)))
    db.commit()
def scores(s):
    p=pd.to_numeric(s,errors='coerce')
    z=-np.log10(p.where((p>0)&(p<=1)))
    def small(v):
        try:
            x=Decimal(v)
            return -float(x.log10()) if 0<x<=1 else np.nan
        except Exception: return np.nan
    if (p==0).any(): z.loc[p==0]=s[p==0].map(small).astype(float)
    return z
audit=[]; reports=[]; peaks=[]; maximum=8
with tempfile.TemporaryDirectory() as tmp:
    (out/'inputs.txt').write_text('\n'.join(map(str,files+['SMD:']+map1+['ESD:']+map2)),encoding='utf8')
    checks=[]
    for j,(path,group) in enumerate(zip(files,['SMD','ESD'])):
        mapfiles=[map1,map2][j]
        if j==0 or map1!=map2:
            if j: db.close()
            db=sqlite3.connect(str(Path(tmp)/f'map{j}.db'))
            index_map(db)
        name,c,b=B.iloc[j,:3]
        row=db.execute('SELECT c,b FROM m WHERE id=?',(name,)).fetchone()
        checks.append(dict(group=group,lead=name,expected=f'{c}:{b}',observed=str(row),passed=row==(c,b)))
        pd.DataFrame(checks).to_csv(out/'BIM_check.csv',index=False)
        if row!=(c,b):raise SystemExit(f'Conflicting or missing BIM mapping for {name}: {row}')
        print(group,'indexed lead verified:',name,row,flush=True)
        excluded=out/f'A_{group}_excluded.tsv'
        excluded.write_text('snp\tp\tchr\tbp\treason\n',encoding='utf8')
        counts=np.zeros(22,int)
        total=bad=unknown=0
        peak=None
        raw_hits=draw_hits=0
        lead=B.iloc[j,0]
        lead_p=[]
        with gzip.open(out/f'A_{group}.tsv.gz','wt',compresslevel=3) as stream:
            stream.write('snp\tchr\tbp\tp\tlogp\n')
            for df in chunks(path):
                first=(total==0)
                total+=len(df)
                z=scores(df.p)
                bad+=int(z.isna().sum())
                ids=df.snp.fillna('')
                parts=ids.str.extract(r'(?i)^(?:chr)?(\d+):(\d+)(?:[:_]|$)')
                ch,bp=parts.apply(pd.to_numeric,errors='coerce').values.T
                ch,bp=pd.Series(ch.copy()),pd.Series(bp.copy())
                if 'chr' in df and 'bp' in df:
                    c,b=coords(df)
                    ch,bp=c.fillna(ch),b.fillna(bp)
                if args.map:
                    missing=ids[ch.isna()|bp.isna()].unique()
                    found={}
                    for k in range(0,len(missing),800):
                        batch=missing[k:k+800].tolist()
                        for name,c,b in db.execute('SELECT * FROM m WHERE id IN ('+','.join('?'*len(batch))+')',batch):
                            if c: found[name]=(c,b)
                    if found:
                        ch=ch.fillna(ids.map({i:v[0] for i,v in found.items()}))
                        bp=bp.fillna(ids.map({i:v[1] for i,v in found.items()}))
                ok=valid(ch,bp)&z.notna()
                if (~ok).any():
                    why=np.select([z.isna(),ch.isna()|bp.isna()],['invalid_P','unmapped_or_ambiguous'],default='non_autosomal_or_invalid_position')
                    pd.DataFrame(dict(snp=ids,p=df.p,chr=ch,bp=bp,reason=why)).loc[~ok].to_csv(excluded,sep='\t',mode='a',header=False,index=False)
                if first:
                    rs=ids.str.startswith('rs')
                    print(group,'first chunk: rsIDs mapped',int((ok&rs).sum()),'of',int(rs.sum()),flush=True)
                    if rs.sum()>100 and not (ok&rs).any():raise SystemExit('No rsIDs mapped. Check input ID format.')
                hit=z.ge(-math.log10(5e-8))
                raw_hits+=int(hit.sum())
                draw_hits+=int((hit&ok).sum())
                lead_p.extend(df.p[ids.eq(lead)].tolist())
                unknown+=int((~ok&z.notna()).sum())
                if not ok.any():continue
                sub=pd.DataFrame(dict(snp=ids[ok],chr=ch[ok].astype(int),bp=bp[ok].astype(int),p=df.p[ok],logp=z[ok]))
                counts+=np.bincount(sub.chr,minlength=23)[1:]
                maximum=max(maximum,float(sub.logp.max()))
                sub.to_csv(stream,index=False,header=False,sep='\t')
                for r in sub[sub.snp==B.iloc[j,0]].itertuples():
                    if (r.chr,r.bp)!=(B.iloc[j,1],B.iloc[j,2]): raise ValueError('Lead position differs from S21; check genome build')
                    if r.logp>=-math.log10(5e-8): peak=r
        reports.append(dict(group=group,total=total,plotted=int(counts.sum()),invalid_p=bad,unmapped_or_non_autosomal=unknown,**{f'chr{i}':v for i,v in enumerate(counts,1)}))
        peaks.append(peak)
        audit.append(dict(group=group,lead=lead,S21_P=B.iloc[j,20+8*j],input_P='|'.join(lead_p),lead_significant_plotted=peak is not None,raw_significant=raw_hits,plotted_significant=draw_hits,lost_significant=raw_hits-draw_hits,coverage_percent=round(100*counts.sum()/max(1,total),6)))
    db.close()
report=pd.DataFrame(reports)
report.to_csv(out/'A_QC.csv',index=False)
print(report.to_string(index=False))
audit=pd.DataFrame(audit)
audit.to_csv(out/'A_leads.csv',index=False)
print(audit.to_string(index=False))
partial=sample or bool((report.iloc[:,5:]==0).any().any() or (report.invalid_p>0).any() or audit.lost_significant.any() or None in peaks)
if partial and not sample and not args.allow_partial:
    raise SystemExit('Check A_QC.csv and A_leads.csv. No final plot: incomplete coverage or absent expected signal.')
if (report.total!=report.plotted).any():
    warning='Review excluded variants before publication. Only mapped variants are plotted.\n'+report.iloc[:,:5].to_string(index=False)
    print(warning)
    (out/'REVIEW_EXCLUSIONS.txt').write_text(warning,encoding='utf8')
red,blue,ink,grey='#b45742','#32738b','#232f33','#516167'
svg=['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="1536" height="2048" viewBox="0 0 1536 2048" font-family="Arial,Liberation Sans,sans-serif">']
add=svg.append
def t(x,y,v,s=19,c=ink,a='middle',b=False):
    style='italic' if v=='Not tested' else 'normal'
    add(f'<text font-style="{style}" x="{x}" y="{y}" fill="{c}" text-anchor="{a}" font-size="{s}" font-weight="{700 if b else 400}">{escape(str(v))}</text>')
def rect(x,y,w,h,c):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
def line(x,y,u,v,c=grey,w=1,d='none'):
    add(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
def dot(x,y,r,c,stroke='none',opacity=1):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{stroke}" stroke-width="2" opacity="{opacity}"/>')
rect(0,0,1536,2048,'white')
red,blue='#b35540','#2f718f'
add('<g id="A">')
t(15,42,'A',34,ink,'start',True)
top=8 if maximum<=8 else math.ceil(maximum*1.06/2)*2
zoom=sample and not args.map and report.chr1.eq(report.plotted).all()
for j,(group,y,sign,color,palette) in enumerate([('SMD',298,-1,red,['#bc7161','#dca493']),('ESD',337,1,blue,['#50859b','#91b6c3'])]):
    yy=lambda z:y+sign*244*z/top
    title=39 if j==0 else 617
    t(90,title,group+' vs. HC',25,color,'start',True)
    t(259,title,f'{B.iloc[0,13+8*j]:,} cases',22,grey,'start')
    layer=Image.new('RGBA',(1422*4,244*4))
    pen=ImageDraw.Draw(layer)
    if zoom:
        zy=lambda z:yy(z+.85)
        rect(480,min(zy(-.35),zy(6.1)),935,244*6.45/top,"#f4f7f8")
        line(522,zy(0),1366,zy(0),'#82999f')
        for tick in [0,2,4]: t(510,zy(tick)+5,tick,15,grey,'end')
    for frame in pd.read_csv(out/f'A_{group}.tsv.gz',sep='\t',chunksize=120000):
        c=frame.chr.to_numpy(int)-1
        bp=frame.bp.to_numpy()
        xs=np.rint((edges[c]+bp)*1422*4/edges[-1]).astype(int)
        ys=np.rint((yy(frame.logp.to_numpy())-min(y,yy(top)))*4).astype(int)
        # One marker per occupied high-resolution pixel. All input rows remain in A_*.tsv.gz.
        for parity,col in enumerate(palette):
            mask=c%2==parity
            for key in np.unique(ys[mask]*6000+xs[mask]):
                v,u=divmod(int(key),6000)
                pen.ellipse((u-4,v-4,u+4,v+4),fill=col)
        if zoom:
            for pos,z in zip(bp,frame.logp):
                dot(522+pos/13e6*844,zy(z),1.8,color,opacity=.76)
    buf=io.BytesIO();layer.resize((4266,732),Image.Resampling.LANCZOS).save(buf,'PNG')
    add(f'<image x="90" y="{min(y,yy(top))}" width="1422" height="244" xlink:href="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}"/>')
    line(90,y,1512,y,grey,1.5);line(90,y,90,yy(top),grey,1.5)
    for x in X[1:-1]:line(x,y,x,y-sign*4)
    for v in np.linspace(0,top,5):
        line(83,yy(v),90,yy(v));t(75,yy(v)+7,f'{v:g}',20,grey,'end')
    add(f'<g transform="translate(37 {y+sign*122}) rotate(-90)">')
    add(f'<text text-anchor="middle" font-size="22" fill="{ink}">−log<tspan dy="5" font-size="15">10</tspan><tspan dy="-5">(P)</tspan></text>');add('</g>')
    h=yy(-math.log10(5e-8))
    line(90,h,1512,h,grey,1.5,'8 6')
    if zoom:
        t(944,zy(5.6)+6,f'Chr. 1 detail  ·  0–13 Mb  ·  {reports[j]["plotted"]:,} mapped variants',21,grey)
        for pos in [0,3,6,9,12]:
            x=522+pos/13*844
            line(x,zy(0),x,zy(4.9),'#8d999a',.8,'3 6')
            t(x,zy(4.9)+5,str(pos),16,grey)
    peak=peaks[j]
    if peak is not None:
        x=90+1422*(edges[peak.chr-1]+peak.bp)/edges[-1]
        v=yy(peak.logp)
        dot(x,v,10,'none',ink)
        side=1 if j else -1
        line(x+side*7,v+sign*7,x+side*33,title-8,ink,1.6)
        t(x+side*40,title,f'{peak.snp} ({bands[j]})',23,ink,'start' if j else 'end',True)
for i in range(22):t((X[i]+X[i+1])/2,325,i+1,19,grey)
t(78,325,'Chr.',20,grey,'end')
line(605,30,648,30,grey,2,'8 6');add(f'<text x="662" y="38" fill="{grey}" font-size="22">P = 5 × 10<tspan dy="-9" font-size="16">−8</tspan></text>')
t(1512,616,f'{B.iloc[0,14]:,} shared controls',22,grey,'end')
if partial and peaks[0] is not None:t(300,120,'Incomplete coverage',18,red,b=True)
if partial and peaks[0] is None:t(1512,37,'GWAS preview · incomplete coverage',20,red,'end',True)
add('</g><g id="B">')
t(15,678,'B',34,ink,'start',True);t(54,675,'Lead variant associations',27,ink,'start',True)
t(1512,673,'OR (95% CI) per effect allele',22,grey,'end')
t(15,718,'Variant',22,ink,'start',True);t(1424,718,'Bonferroni P',22,ink,b=True)
line(1018,699,1018,970,'#b6bfbf')
for i,y in enumerate([752,830,912]):
    r=B.iloc[i]
    t(15,y-2,r.iloc[0],23,ink if i<2 else grey,'start',True)
    t(15,y+25,f'{bands[i]} · {r.iloc[3]} allele',20,grey,'start')
    p=r.iloc[38]
    if pd.notna(p):
        t(1424,y+8,f'{p*1e4:.2f} × 10⁻⁴' if p<.001 else f'{p:.3f}',22,ink,b=p<.05)
        t(1424,y+35,f'n = {int(r.iloc[31]):,}',20,grey)
    else:t(1424,y+8,'—',22,grey)
for left,col,name,color in zip([214,485,756,1054],[10,18,26,34],['All cases vs. HC','SMD vs. HC','ESD vs. HC','SMD vs. ESD'],['#536f83',red,blue,ink]):
    xx=lambda v:left+230*math.log(v/.85)/math.log(1.3/.85)
    t(left+115,718,name,22,color,b=True)
    for low,high in ([(732,954)] if col!=34 else [(732,765),(795,844)]):
        line(xx(1),low,xx(1),high,'#879494',1.35,'6 6')
    line(left,954,left+230,954)
    for v in [.9,1.,1.1,1.2,1.3]:
        line(xx(v),954,xx(v),961);t(xx(v),983,f'{v:.1f}',19,grey)
    for i,y in enumerate([752,830,912]):
        val,ci=B.iloc[i,[col,col+1]]
        if pd.isna(val):
            t(left+115,y+8,'Not tested',20,grey);continue
        lo,hi=map(float,ci.split('–'))
        if not .85<=lo<=val<=hi<=1.3:raise ValueError('Check OR axis')
        x=xx(val)
        mark={10:'#6c8ba0',18:'#c07460',26:'#5589a0'}.get(col,color) if i==2 else color
        line(xx(lo),y,xx(hi),y,mark,3.8)
        for u in [lo,hi]:line(xx(u),y-6,xx(u),y+6,mark,2)
        if col==34:
            add(f'<path d="M{x} {y-12}l12 12 -12 12 -12 -12Z" fill="{ink}" stroke="white"/>')
            t(left+115,y+35,f'{val:.3f} ({ci})',20,ink,b=B.iloc[i,38]<.05)
        else:dot(x,y,9,mark,'white')
add('</g><g id="C">')
t(15,1040,'C',34,ink,'start',True)
t(54,1037,'Genetic correlations with 53 traits',27,ink,'start',True)
def rg(x,y,delta=False):
    add(f'<text x="{x}" y="{y}" font-size="22" font-style="italic" fill="{ink}">{"Δ" if delta else ""}r<tspan dy="5" font-style="normal" font-size="17">g</tspan></text>')
def heat(v):
    pal=np.array([list(bytes.fromhex(h)) for h in '583888 7957a0 9e7bb7 bfa9d0 d6cbe1 e7e2eb f7f7f4 d6eae4 add9cd 80c1af 4aa394 26827b 08625d'.split()])
    return '#'+bytes(int(np.interp(v,np.linspace(-1,1,len(pal)),chan)) for chan in pal.T).hex()
rg(518,1035)
for k in range(172):rect(551+k,1020,1.1,17,heat(k/85.5-1))
for x,v in [(551,'−1'),(637,'0'),(723,'1')]:t(x,1059,v,18,grey)
dot(768,1028,5,ink);rg(783,1035);t(813,1035,'FDR q < 0.05',20,ink,'start')
rect(982,1019,16,18,blue);rect(998,1019,16,18,red);rg(1026,1035,True)
t(1068,1035,'FDR q < 0.05',20,ink,'start')
muted='#b8c6c6'
rect(1271,1019,27,18,muted);rg(1309,1035,True)
t(1350,1035,'FDR q ≥ 0.05',20,ink,'start')
labels="""Depression|Bipolar disorder|Anxiety (F40–F42)|Schizophrenia|Anorexia nervosa|Autism spectrum disorder|Thoughts of death|Tiredness|Subjective well-being|Neuroticism|Risk tolerance|Sleep duration|Insomnia|Morning preference|Daytime napping|Drinks per week|Cigarettes per day|Cannabis use disorder|BMI|Type 2 diabetes|CRP|Visceral fat volume|Diabetes medication use|Coronary artery disease|HDL cholesterol|LDL cholesterol|Cholesterol|Vitamin D|White blood cell count|Red blood cell count|Reticulocyte count|Basophil percentage|Eosinophil percentage|Monocyte percentage|Platelet distribution width|Red cell distribution width|Stomach or abdominal pain|Back pain|Facial pain|Headache|Hip pain|Knee pain|Neck or shoulder pain|Widespread pain|Alzheimer’s disease|Stroke|Parkinson’s disease|Gastrointestinal disease|Inflammatory bowel disease|Rheumatoid arthritis|Years of education|Intelligence|Physical activity""".split('|')
# Exact supplied trait names guard against silent relabelling after spreadsheet sorting.
expected=['Depression', 'Bipolar disorder (all cases)', 'ICD10 F40 F41 F42: any anxiety disorder', 'Schizophrenia', 'Anorexia nervosa', 'Autism Spectrum Disorder', 'Thoughts of death during worst depression', 'Feelings of tiredness during worst episode of depression', 'Subjective well-being', 'Neuroticism', 'General Risk Tolerance', 'Sleep Duration', 'Insomnia', 'Morning Person', 'Daytime napping', 'Drinks Per Week', 'Cigarettes Per Day', 'Cannabis use disorder', 'BMI', 'Type 2 Diabetes', 'CRP', 'Visceral Adipose Tissue Volume', 'Medication use (drugs used in diabetes)', 'Coronary Artery Disease (Aragam)', 'HDL', 'LDL', 'Cholesterol', 'Vitamin D', 'White blood cell count', 'Red blood cell count', 'Reticulocyte Count', 'Basophil Percentage', 'Eosinophil Percentage', 'Monocyte Percentage', 'Platelet Distribution Width', 'Red blood cell distribution width', 'Stomach or abdominal pain', 'Back pain', 'Facial pain', 'Headache', 'Hip pain', 'Knee pain', 'Neck or shoulder pain', 'Pain all over body', 'Alzheimer’s disease', 'Stroke', 'Parkinson Disease', 'Gastrointestinal Disease', 'Inflammatory Bowel Disease', 'Rheumatoid Arthritis (Saevarsdottir)', 'Years of education', 'Intelligence', 'Physical Activity']
if C.iloc[:,1].tolist()!=expected: raise ValueError('Unexpected S22 trait order')
C['plot_label']=labels
C.to_csv(out/'C.csv',index=False,encoding='utf-8-sig')
groups=[[(21,6,'Metabolic &|inflammatory','ac7c63'),(27,4,'Lipids &|vitamin D','bb9656'),(31,8,'Blood cells','529084'),(39,8,'Pain','799e96')],
        [(3,6,'Psychiatric|disorders','897fa0'),(9,2,'Depressive|symptoms','a9778b'),(11,3,'Personality','a49177'),(14,4,'Sleep','72959c'),(18,3,'Substance|use','ac9065'),(53,3,'Cognition &|behavior','8781a3'),(47,6,'Other|diseases','8c9da1')]]
for side,(hx,zero,stripe,step,gap) in enumerate([(406,669,136,30.5,19),(1180,1443,910,28.8,12)]):
    rg(hx+72,1090);t(zero-28,1090,'Paired',20,ink,b=True);rg(zero+10,1090,True)
    for k,(name,col) in enumerate(zip(['All','SMD','ESD'],['#536f83',red,blue])):t(hx+27+54*k,1118,name,20,col,b=True)
    t(zero,1118,'SMD − ESD',19,grey)
    y=1132
    for start,count,domain,c in groups[side]:
        rect(stripe,y,9,count*step,'#'+c)
        for k,part in enumerate(domain.split('|')):t(stripe-10,y+count*step/2+7+22*k-11*domain.count('|'),part,19,grey,'end')
        line(zero,y,zero,y+count*step,'#879797',1.3)
        for idx in range(start-3,start-3+count):
            r=C.iloc[idx]
            mid=y+step/2
            delta=r.iloc[20];sig=r.iloc[25]<.05
            if not np.isclose(r.iloc[18]-r.iloc[19],delta,atol=.00011):raise ValueError('Check paired delta')
            t(hx-9,mid+7,labels[idx],20,ink,'end',sig)
            for k,col in enumerate([3,8,13]):
                v=r.iloc[col];q=r.iloc[col+4]
                rect(hx+k*54,y,53,step-1,heat(v))
                # Contrast cutoff calibrated to the supplied reference. Only q determines significance.
                if q<.05:dot(hx+k*54+27,mid,3.8,'white' if abs(v)>.545 else ink)
            width=delta*120
            rect(zero+min(width,0),mid-9.5,abs(width),19,(red if delta>0 else blue) if sig else muted)
            if sig:
                num=Decimal(str(delta)).quantize(Decimal('.001'),rounding=ROUND_HALF_UP)
                t(zero+(-7 if delta>0 else 7),mid+7,f'{num:+.3f}'.replace('-','−'),19,ink,'end' if delta>0 else 'start',True)
            y+=step
        y+=gap
    line(zero-78,1991,zero+78,1991,'#879797')
    for k,v in enumerate(['−0.5','0','0.5']):
        x=zero+60*(k-1)
        line(x,1991,x,1998);t(x,2022,v,19,grey)
add('</g></svg>')
dest=out/('Figure3_preview.svg' if partial else 'Figure3.svg')
dest.write_text('\n'.join(svg),encoding='utf8')
print(dest)
exe=shutil.which('inkscape') or next((str(p) for p in [Path(r'C:\Program Files\Inkscape\bin\inkscape.exe'),Path('/Applications/Inkscape.app/Contents/MacOS/inkscape')] if p.exists()),None)
if exe:
    subprocess.run([exe,str(dest),'-w','3072','-o',str(dest.with_suffix('.png'))],check=True)
else: print('SVG saved. Install Inkscape for optional PNG export.')
