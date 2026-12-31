"""python3 verify.py /path/to/Figure4_regions /path/to/Figure4_export /path/to/Figure4_linux.py"""
import sys,csv,ast,hashlib,gzip,math,io,xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter
root=Path(__file__).resolve().parent
src=root/'data';fig=root/'export'
out=root/'QC'
def check(x,msg):
 if not x: raise ValueError(msg)
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def rows(f):
 with (gzip.open if f.suffix=='.gz' else open)(f,'rt',encoding='utf-8-sig') as h:return list(csv.DictReader(h,delimiter='\t'))
svg=fig/'BBI_Figure4_V5_GWAS.svg'
doc=ET.parse(svg)
for name,ch,left,x in [('SMD',17,44611003,25),('ESD',6,117535047,274)]:
 raw=rows(src/(name+'.tsv.gz'))
 plotted=rows(fig/(name+'_plotted.tsv'));exc=rows(fig/(name+'_excluded.tsv'))
 def count(data):return Counter(tuple(sorted(v.items())) for v in data)
 check(count(raw)==count(plotted+exc),name+' records differ')
 print(name,len(raw),len(plotted),len(exc),Counter(r['SNP'] for r in exc))
 pts=[v for v in doc.find(".//*[@id='A-"+name+"']").iter() if v.tag.endswith('}circle') and v.get('r')=='0.76']
 check(len(pts)==len(plotted),'wrong point count')
 with (out/(name+'_audit.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(['SNP','A1','A2','CHR','BP','P','expected_x','SVG_x','expected_y','SVG_y','status'])
  for r,v in zip(plotted,pts):
   bp=int(r['BP']);p=float(r['P'])
   xx=x+(bp-left)*225/500000; yy=94+math.log10(p)*(94-21.15)/8
   vx,vy=float(v.get('cx')),float(v.get('cy'))
   check(int(r['CHR'])==ch and left<=bp<=left+500000 and max(abs(xx-vx),abs(yy-vy))<.0000051,r['SNP'])
   w.writerow([r[k] for k in ['SNP','A1','A2','CHR','BP']]+[xx,vx,yy,vy,'PASS'])
  for r in exc:w.writerow([r[k] for k in ['SNP','A1','A2','CHR','BP']]+['']*4+['EXCLUDED'])
 print(name,'SVG PASS',len(pts))

for line in (out/'reference.sha256').read_text().splitlines():
 h,f=line.split('  ',1)
 check(digest(root/f)==h, f+' differs from original delivery')
 print('PASS',f)
