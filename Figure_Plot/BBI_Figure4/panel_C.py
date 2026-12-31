from common import *
# C. Three primary enrichment results, with genes in the approved order.
group('C')
tx(5,450.8,'C',11.45,ink,True)
tx(18,450.8,'SMD:',8.85,red,True)
tx(43,450.8,'Selected enriched gene sets',8.8,ink,True)
sets=table('C_sets')
cols=list(sets[0])[8:]
check(len(cols)==12 and len(sets)==3,'C data shape')
for l,r,label in [(65,134,'Both IFN responses'),(140.5,162.3,'IFN-γ only'),(168.5,214.2,'Pyruvate')]:
    ct((l+r)*.5,465.8,label,6.38,mid,True)
    line(l,469.9,r,469.9,'#93A6AC',.48)
    for x in [l,r]:line(x,469.9,x,472.1,'#93A6AC',.48)
xs=[70.5,82.2,93.84,105.48,117.18,128.88,145.56,157.2,173.88,185.52,197.16,208.86]
for g,x in zip(cols,xs):
    tx(x-1.4,509.95,g,6.7,ink,False,'start',-66,True)
ct(238,506.3,'Adjusted <tspan font-style="italic">P</tspan>',6.82,mid,True,raw=True)
cc=[teal,'#735A99','#AD6B2B']
for k,row in enumerate(sets):
    y=519.8+17*k
    if k<2:rt(59.7,y,row['label'],6.97,ink,True)
    else:
        rt(59.7,y-3.55,'Pyruvate',6.97,ink,True)
        rt(59.7,y+3.8,'metabolism',6.97,ink,True)
    check(sum(int(row[g]) for g in cols)==int(row['n_overlap']),'C overlap count')
    for g,x in zip(cols,xs):
        rect(x-5.23,y-5.23,10.46,10.46,cc[k] if int(row[g]) else '#E8EDEE')
    q=float(row['adjusted_P'])
    txt=power10(f'{q*1e4:.2f} × 10',4) if q<.001 else f'{q:.4f}'
    ct(238,y,txt,6.85,raw=True)
for j,c in enumerate(cc):rect(34.8+7.35*j,568.25,6.65,6.65,c)
tx(60.6,571.55,'In gene set',6.74)
rect(129.8,568.25,6.65,6.65,'#E8EDEE')
tx(140.75,571.55,'Not in gene set',6.74)
end()

if __name__=='__main__': save('C')
