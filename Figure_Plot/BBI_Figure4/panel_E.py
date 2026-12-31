from common import *
# E. Two selected protein–subtype pairs in the two reference panels.
group('E')
title(5,595.85,'E','Prefrontal cortex PWAS and colocalization')
other='#D8E0E2'
for x,color,label in [(239,teal,'PP4: shared'),(330,orange,'PP3: distinct'),(422,other,'PP0–2: other')]:
    rect(x,592.9,9,5.9,color)
    tx(x+13,595.85,label,6.75)
for x,label in [(18,'Subtype'),(56.8,'Protein'),(105,'Panel'),(144,'PWAS Z'),(180,'Panel q'),(220,'Across-panel q'),(378,'Posterior probability')]:
    ct(x,612,label,6.65,mid,True)
erows=table('E_pwas')
check(len(erows)==4,'E panel combinations')
for j,r in enumerate(erows):
    y=[625.7,643.7,666,683.98][j]
    check((r['subtype'],r['protein'],r['panel'])==(['SMD','ESD'][j//2],['CTNND1','GOPC'][j//2],['Banner','ROSMAP'][j%2]),'E row order')
    if j%2==0:
        ct(18,y+9,r['subtype'],7.12,red if not j else blue,True)
        ct(56.8,y+9,r['protein'],7.08,ink,True)
    ct(105,y,r['panel'],6.7)
    z=float(r['Z'])
    dot(144,y,4.75*math.sqrt(-math.log10(float(r['panel_q']))),col(z))
    for x,k in [(180,'panel_q'),(220,'across_panel_q')]:
        q=float(r[k])
        ct(x,y,f'{q:.3f}',6.75,ink if q<.05 else mid,q<.05)
    probs=[float(r[f'PP{k}']) for k in range(5)]
    check(all(0<=pp<=1 for pp in probs) and abs(sum(probs)-1)<.0016,'E posterior rounding')
    pp4,pp3=probs[4],probs[3]
    # Keep published PP4 and PP3 exact. Assign the rounding residual to other.
    left=257
    for k,mass,c in [('PP4',pp4,teal),('PP3',pp3,orange),('',1-pp4-pp3,other)]:
        width=242*mass
        rect(left,y-5.68,width,11.36,c)
        if k and mass>=.20:
            ct(left+.5*width,y,f'{k} {100*mass:.1f}%',6.9,white,True)
        left+=width
line(257,694.85,499,694.85,gray,.48)
for k,label in enumerate(['0','0.25','0.50','0.75','1']):
    pos=257+60.5*k
    line(pos,694.85,pos,696.95,gray,.45)
    ct(pos,701.65,label,6.25,mid)
tx(6.25,699.6,'Bold: q < 0.05',6.45,ink,True)
tx(81,699.6,'PWAS Z',6.4,ink,True)
zbar(110,699.6,48)
tx(169,699.6,'Area: −log₁₀(panel q)',6.38,mid)
end()

if __name__=='__main__': save('E')
