from common import *
# D. Tissue-specific GTEx NES values.
group('D')
tx(266,450.8,'D',11.45,ink,True)
tx(279.35,450.8,'ESD:',8.85,blue,True)
tx(303.3,450.8,'rs6936540 and <tspan font-style="italic">DCBLD1</tspan> expression',8.65,ink,True,raw=True)
drows=table('D_eqtl')
check(len(drows)==10 and all(r['rsID']=='rs6936540' and r['gene']=='DCBLD1' for r in drows),'D input')
zero=418
scale=139.6
ct(zero,464.4,'GTEx allelic effect (NES)',6.95,mid)
for t in [-.5,-.25,0,.25,.5]:
    x=zero+scale*t
    line(x,472.1,x,567,gray if not t else '#EDF1F2',.52 if not t else .35)
    line(x,567,x,569.1,gray,.5)
    ct(x,573.3,f'{t:g}'.replace('-','−'),6.3,mid)
line(zero-scale/2,567,zero+scale/2,567,gray,.49)
nes_color={-.44:'#825da5',-.2:'#d0c1dc',.17:'#b6dcd2',.18:'#b1dacf',.2:'#a8d5c9',.23:'#9acec0',.25:'#90c9ba',.27:'#87c5b4',.44:'#2e8c84'}
for j,r in enumerate(drows):
    y=475.5+9.565*j
    v=float(r['NES'])
    tip=zero+scale*v
    rt(338.2,y,r['label'],6.85,ink,abs(v)==.44)
    rect(min(tip,zero),y-3.38,abs(tip-zero),6.76,nes_color.get(v,col(12*v)))
    if abs(v)==.44:
        tx(tip-3*(1 if v>0 else -1),y,f'{v:+.2f}'.replace('-','−'),6.35,white,True,'end' if v>0 else 'start')
end()

if __name__=='__main__': save('D')
