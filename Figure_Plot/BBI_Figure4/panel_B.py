from common import *
leads=table('A_leads')
# B. Gene map and the three independent, tissue-aligned matrices.
group('B')
tx(5,128.45,'B',11.45,ink,True)
tx(18,128.45,'SMD:',8.85,red,True)
tx(43,128.45,'Mapped genes and cross-tissue associations near 17q21.31',8.85,ink,True)
rt(503,128.45,'Chromosome 17 (Mb, GRCh37)',6.9,mid)
loc=table('B_locus')[0]
genes=table('B_genes')
order=[r['gene'] for r in genes]
check(order=='FMNL1 PLEKHM1 CRHR1 SPPL2C MAPT LRRC37A LRRC37A2 ARL17A'.split(),'B gene order')
def gx(pos):return 18+(float(pos)-43200000)/1800000*476
xl,xr,lead=[gx(loc[k]) for k in ('start','end','pos')]
check(xl<lead<xr and loc['rsID']==leads[0]['rsID'],'Check B locus')
rect(xl,141.2,xr-xl,31.1,'#F9EDE8')
line(xl,141.2,xr,141.2,'#DBA292',.62)
line(lead,140.5,lead,172.4,red,.65,'1.75 1.25')
diamond(lead,140.5,2.65,red)
rt(lead-5,137.8,loc['rsID'],7.0,red,True)
ct((xl+xr)/2,137.8,'FUMA risk locus',7.0,red,True)
for r in genes:
    a,b=gx(r['start']),gx(r['end'])
    g=r['gene']
    y=166.94 if g in ['PLEKHM1','SPPL2C','LRRC37A2'] else 152.95
    ct((a+b)/2,y-5.63,g,6.85,ink,italic=True)
    x,h=(a,b) if int(r['strand'])==1 else (b,a)
    tip=(h-x)*min(.52,2.4/(b-a))
    fc='#526F86' if g in ['FMNL1','PLEKHM1'] else '#445F70'
    add(f'<polygon points="{x},{y-1.3} {h-tip},{y-1.3} {h},{y} {h-tip},{y+1.3} {x},{y+1.3}" fill="{fc}"/>')
line(18,172.4,494,172.4,gray,.47)
for i in range(7):
    v=43.2+.3*i
    x=gx(v*1e6)
    line(x,172.4,x,174.35,gray,.5)
    ct(x,178.25,f'{v:.1f}',6.5,mid)
tx(6,193.3,'TWAS: tissue q < 0.05',6.55,mid)
tx(6,202.3,'SMR: panel q < 0.05',6.55,mid)
modes=[('TWAS','TWAS and colocalization',111,294.2,121.4,23.2,ink),('eQTL-SMR','eQTL-SMR',312.25,400.9,317.48,11.16,ev),('sQTL-SMR','sQTL-SMR',411.48,500.16,416.74,11.16,orange)]
matrix=table('B_matrix')
index={(r['method'],r['tissue'],r['gene']):r for r in matrix}
tissues=list(dict.fromkeys(r['tissue'] for r in matrix))
check(len(tissues)==14 and len(matrix)==len(index)==336,'B must contain 3 x 14 x 8 records')
ys=[240.9,252.72,264.48,278.64,290.40,302.22,316.32,328.2,339.96,351.78,365.88,377.70,391.80,405.90]
for label,i,k,c in [('Cortex',0,2,'#8D7DA0'),('Striatum',3,5,'#6886A5'),('Other|brain',6,9,'#649791'),('Cerebellar',10,11,'#B78963'),('Cord',12,12,'#AC9869'),('Blood',13,13,'#B96969')]:
    rect(38.0,ys[i]-5.9,2.7,ys[k]-ys[i]+11.8,c)
    for j,t in enumerate(label.split('|')):
        rt(35.15,(ys[i]+ys[k])/2+(j-label.count('|')*.5)*7.0,t,6.45,mid)
for i,t in enumerate(tissues):
    rt(107.2,ys[i],{'Frontal cortex, BA9':'Frontal cortex, BA9','Anterior cingulate, BA24':'ACC, BA24'}.get(t,t),6.25 if t=='Cerebellar hemisphere' else 6.62,ink)
for m,head,l,r,xstart,dx,c in modes:
    group('B-'+m)
    is_tw=m=='TWAS'
    ct((l+r)/2,192.4,head,7.66,c,True)
    for j,g in enumerate(order):
        tx(xstart+dx*j,231.95,g,6.64 if is_tw else 6.3,ink,is_tw,'start',-55 if is_tw else -67,True)
    count=Counter()
    for i,t in enumerate(tissues):
        y=ys[i]
        if i%2==0:rect(l,y-5.9,r-l,11.8,groupgray)
        for j,g in enumerate(order):
            x=xstart+dx*j
            v=index[m,t,g]
            q,pp,hp=[fl(v[k]) for k in ('q','PP4','HEIDI_P')]
            mark='dash' if q is None else ('color' if q<.05 else 'gray')
            check(mark==v['ref_mark'], f'B: check {m} {t} {g} vs. frozen V5')
            count[mark]+=1
            if mark=='dash':
                line(x-1.56,y,x+1.56,y,dash,.66)
            elif mark=='gray':
                if is_tw:dot(x,y,1.34,'#A7B3B8')
                else:rect(x-1.8,y-1.8,3.6,3.6,'#BDC9CE')
            elif is_tw:
                rad=2.21*math.sqrt(-math.log10(q))
                dot(x,y,rad,col(float(v['Z'])))
                if pp is not None and pp>=.80:
                    dot(x,y,rad+.88,'none',ink,.61)
                    count['ring']+=1
            else:
                rect(x-3.71,y-3.71,7.42,7.42,c)
                if hp is not None and hp>.05:
                    dot(x,y,1.3,white)
                    count['HEIDI']+=1
    print(m,dict(count))
    end()
ky=426.65
tx(6,ky,'TWAS Z',6.45,ink,True)
zbar(37,ky,47.5)
tx(96,ky,'−log₁₀ q',6.55)
for n,u in enumerate([1,2,4]):
    x=[129.45,147.5,165.5][n]
    dot(x,ky,2.21*math.sqrt(u),'#72838B')
    tx(x+7.25,ky,u,6.4)
dot(186,ky,4.38,'none',ink,.68)
tx(194,ky,'PP4 ≥ 0.80',6.45)
dot(242,ky,1.52,'#A7B3B8')
rect(246,ky-1.94,4,3.88,'#BDC9CE')
tx(254,ky,'q ≥ 0.05',6.45)
line(288.6,ky,291.5,ky,dash,.63)
tx(295,ky,'No record',6.45)
rect(336,ky-3.42,6.88,6.84,ev)
rect(344.3,ky-3.42,6.88,6.84,orange)
tx(355,ky,'SMR q < 0.05',6.45)
rect(411,ky-3.56,7.2,7.12,mid)
dot(414.6,ky,1.33,white)
tx(422.35,ky,'HEIDI P > 0.05',6.55)
end()

if __name__=='__main__': save('B')
