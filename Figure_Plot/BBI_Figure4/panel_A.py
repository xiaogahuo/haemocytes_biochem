from common import *
"""Read the two GRCh37 GWAS regions in Figure 4A. Python >= 3.9, standard library.

read_region(path, "SMD" or "ESD") returns [(BP, raw_P), ...] in file order.
The function never imputes, transforms or generates observations.
"""
import csv
import gzip
import math
from pathlib import Path
import warnings


# S34: individual subtype versus the same 152,421 healthy controls.
# (rsID, chromosome, GRCh37 bp, published P)
LEADS = {
    "SMD": ("rs199504", 17, 44_861_003, 3.692e-8),
    "ESD": ("rs6936540", 6, 117_785_047, 2.259e-8),
}
HALF_WIDTH = 250_000
Y_MAX = 8
TOLERANCE = 0.005
NA = {"", ".", "NA", "N/A", "NAN", "-9", "-9.0"}
COLUMNS = {
    "CHR": ("CHR", "CHROM", "CHROMOSOME"),
    "BP": ("BP", "POS", "POSITION", "BASE_PAIR_LOCATION", "BASE_PAIR_POSITION", "GENPOS"),
    "SNP": ("RSID", "RS_ID", "SNP", "ID", "MARKERNAME", "MARKER_ID", "VARIANT_ID"),
    "P": ("P", "PVAL", "P_VALUE", "PVAL_RAW", "PVALUE"),
    "TEST": ("TEST",),
}


def _open_text(path):
    with path.open("rb") as raw:
        compressed = raw.read(2) == b"\x1f\x8b"
    return (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig", newline="")


def _columns(header, name):
    head = [word.strip().lstrip("#").upper().replace("-", "_") for word in header]
    indices = {}
    for field, aliases in COLUMNS.items():
        matches = [i for i, label in enumerate(head) if label in aliases]
        if not matches:
            if field == "TEST":
                continue
            raise ValueError(f"{name}: missing {field}. Accepted labels: {', '.join(aliases)}.")
        if field == "SNP":
            # Many TSVs include both a generic internal ID and a dedicated rsID.
            for key in aliases:
                if key in head:
                    matches = [i for i, label in enumerate(head) if label == key]
                    break
        if len(matches) != 1:
            raise ValueError(f"{name}: ambiguous {field} columns. Keep one target field.")
        indices[field] = matches[0]
    return indices


def _records(f, path):
    """Stream delimited summaries without loading a genome-wide file into memory."""
    for n, line in enumerate(f, 1):
        if line.strip() and not line.lstrip().startswith("##"):
            break
    else:
        raise ValueError(f"{path.name}: file is empty or has no GWAS header.")
    delimiter = "\t" if "\t" in line else "," if "," in line else None
    if delimiter:
        head = next(csv.reader([line], delimiter=delimiter, skipinitialspace=True, strict=True))
        reader = csv.reader(f, delimiter=delimiter, skipinitialspace=True, strict=True)
    else:
        head = line.split()
        reader = (text.split() for text in f)
    idx = _columns(head, path.name)
    if "TEST" not in idx:
        warnings.warn(f"{path.name}: no TEST column. Confirm this file contains only the additive model.")
    yield idx
    for number, row in enumerate(reader, n + 1):
        if not row or (len(row) == 1 and not row[0].strip()) or row[0].lstrip().startswith("##"):
            continue
        if len(row) != len(head):
            raise ValueError(f"{path.name}, line {number}: expected {len(head)} fields, got {len(row)}.")
        yield number, row


def read_region(path, subtype):
    """Select every valid additive association in the inclusive +/-250 kb region.

    Only the lead marker must carry an rsID. Other variants are not deduplicated.
    The GRCh37 coordinates and S34 P value of the exact lead are verified.
    """
    label = str(subtype).strip().upper()
    if label not in LEADS:
        raise ValueError("subtype must be 'SMD' or 'ESD'.")
    path = Path(path)
    leader, chrom, bp0, p0 = LEADS[label]
    lo, hi = bp0 - HALF_WIDTH, bp0 + HALF_WIDTH
    chrom_labels = {str(chrom), str(chrom).zfill(2)}
    points = []
    lead_p = None
    missing = 0
    non_add = 0
    with _open_text(path) as f:
        rows = _records(f, path)
        idx = next(rows)
        ci, bi, si, pi = (idx[k] for k in ("CHR", "BP", "SNP", "P"))
        ti = idx.get("TEST")
        for number, row in rows:
            if ti is not None and row[ti].strip().upper() != "ADD":
                non_add += 1
                continue
            is_lead = row[si].strip().lower() == leader
            if row[ci].strip().upper().removeprefix("CHR") not in chrom_labels:
                if is_lead:
                    raise ValueError(f"{path.name}, line {number}: {leader} must be on chr{chrom}.")
                continue
            try:
                bp = int(row[bi])
            except ValueError as exc:
                raise ValueError(f"{path.name}, line {number}: expected integer BP in GRCh37.") from exc
            if bp <= 0:
                raise ValueError(f"{path.name}, line {number}: non-positive base-pair coordinate.")
            if is_lead and bp != bp0:
                raise ValueError(f"{path.name}, line {number}: {leader} must be at {chrom}:{bp0} (GRCh37).")
            if not lo <= bp <= hi:
                continue
            text = row[pi].strip()
            if text.upper() in NA:
                if is_lead:
                    raise ValueError(f"{path.name}, line {number}: missing P for {leader}.")
                missing += 1
                continue
            try:
                p = float(text)
            except ValueError as exc:
                raise ValueError(f"{path.name}, line {number}: expected a numeric raw P.") from exc
            if not math.isfinite(p) or not 0 < p <= 1:
                raise ValueError(f"{path.name}, line {number}: require raw 0 < P <= 1.")
            if p < 10 ** (-Y_MAX):
                raise ValueError(f"{path.name}, line {number}: -log10(P) exceeds {Y_MAX}. "
                                 "Check the GWAS version and both y axes. No clipping was applied.")
            if is_lead:
                if lead_p is not None:
                    raise ValueError(f"{path.name}: duplicate additive records for {leader}.")
                if p >= 5e-8 or not math.isclose(p, p0, rel_tol=TOLERANCE):
                    raise ValueError(f"{path.name}: {leader} P={p:g} conflicts with S34 "
                                     f"({label} vs HC, {p0:g}). Check model, sample and subtype.")
                lead_p = p
            points.append((bp, p))
    if not points:
        raise ValueError(f"{path.name}: no valid additive records at chr{chrom}:{lo}-{hi}.")
    if lead_p is None:
        raise ValueError(f"{path.name}: missing {leader} for {label}. Check rsID, build and TEST.")
    if len(points) < 2:
        raise ValueError(f"{path.name}: only a lead variant. Provide all regional GWAS results, not S34.")
    if min(p for _, p in points) < lead_p * (1 - TOLERANCE):
        warnings.warn(f"{path.name}: a point is stronger than {leader}. Check GWAS version and QC.")
    if len(points) < 20 or max(p for _, p in points) <= 1e-5:
        warnings.warn(f"{path.name}: few variants or only small P values. Confirm an unfiltered region.")
    print(f"{label} vs HC | {path.name} | GRCh37 chr{chrom}:{lo}-{hi} | "
          f"{len(points)} valid rows | {missing} missing regional P | "
          f"{non_add} non-ADD rows in file | {leader} P={lead_p:g} (S34 checked)")
    return points



# 仅隔离这次检查发现的冲突，修正后若记录唯一则自动恢复。
def validated(name):
    path=args.regions/(name+'.tsv.gz')
    with gzip.open(path,'rt',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f,delimiter='\t')
        fields=reader.fieldnames
        rows=list(reader)
    counts=Counter(r['SNP'] for r in rows)
    bad={s for s,n in counts.items() if n>1}
    if bad-({'rs146064640'} if name=='SMD' else set()):
        raise ValueError('Review unexpected duplicate IDs: '+str(bad))
    if bad:
        with (args.regions/(name+'_duplicates.tsv')).open(encoding='utf-8-sig') as f:
            audit=list(csv.DictReader(f,delimiter='\t'))
        if Counter((r['rsID'],r['BP'],r['a1'],r['a2'],r['p']) for r in audit if r['action']=='keep' and r['rsID'] in bad)!=Counter((r['SNP'],r['BP'],r['A1'],r['A2'],r['P']) for r in rows if r['SNP'] in bad):
            raise ValueError('Duplicate report mismatch')
    kept=[r for r in rows if r['SNP'] not in bad]
    if any(r['A1']==r['A2'] for r in kept):raise ValueError('Check identical alleles')
    print(name,'input',len(rows),'excluded IDs',sorted(bad),'retained',len(kept))
    for suffix,subset in [('excluded',[r for r in rows if r['SNP'] in bad]),('plotted',kept)]:
        dest=out/(name+'_'+suffix+'.tsv')
        with TemporaryDirectory(dir=out) as td, (Path(td)/dest.name).open('w',newline='') as f:
            w=csv.DictWriter(f,fields,delimiter='\t')
            w.writeheader();w.writerows(subset)
            f.flush();os.replace(f.name,dest)
    return read_region(dest,name)
# A. Coordinates follow GRCh37. Both plots have an independent 500 kb window.
group('A')
tx(5,9.3,'A',11.45,ink,True)
line(135,9.2,147,9.2,mid,.6,'1.3 .7')
tx(150,9.2,power10('P = 5 × 10',8),6.65,mid,raw=True)
line(201,9.2,213,9.2,mid,.52,'.45 .7')
tx(216,9.2,power10('P = 10',5),6.65,mid,raw=True)
rt(503,9.2,'±250 kb  ·  GRCh37',6.75,mid)
leads=table('A_leads')
check([r['subtype'] for r in leads]==['SMD','ESD'],'A_leads order')
for j,r in enumerate(leads):
    name=r['subtype']
    x0=[25,274][j]
    x1=x0+225
    ch=int(r['chr'])
    a,b=int(r['window_start']),int(r['window_end'])
    bp=int(r['bp'])
    check((bp,int(r['chr']),r['rsID'])==[(44861003,17,'rs199504'),(117785047,6,'rs6936540')][j] and (a,b)==(bp-250000,bp+250000),'Check lead variant window or assembly')
    color=[red,blue][j]
    group('A-'+name)
    tx([19,274][j],9.25,name+' vs. HC',8.95,color,True)
    tx([73,326][j],9.25,['17q21.31','6q22.1'][j],8.95,ink,True)
    origin=94.0
    base=96.25
    top=21.15
    unit=(origin-top)/8
    def xx(v):return x0+(v-a)*225/(b-a)
    def yy(logp):return origin-logp*unit
    for i in range(5):
        pos=(44700000 if not j else 117600000)+100000*i
        x=xx(pos)
        line(x,top,x,base,'#F2F5F5',.33)
        line(x,base,x,base+2.04,gray,.48)
        ct(x,103.0,f'{pos/1e6:.1f}',6.55,mid)
    for z in range(0,9,2):
        if z not in (0,8):
            line(x0,yy(z),x1,yy(z),'#F5F7F8',.29)
        line(x0-2,yy(z),x0,yy(z),gray,.46)
        rt(x0-3.45,yy(z),z,6.5,mid)
    if not j:
        tx(10,58.0,'−log₁₀(P)',7.0,ink,False,'middle',-90)
    ct((x0+x1)/2,112.7,f'Chromosome {ch} position (Mb)',6.95,mid)
    line(x0,yy(5),x1,yy(5),['#DAB3A9','#A9C1CD'][j],.43,'.4 .75')
    line(x0,yy(-math.log10(5e-8)),x1,yy(-math.log10(5e-8)),['#D3A395','#91B1C2'][j],.51,'1.2 .63')
    leadp=float(r['P'])
    rr=validated(name)
    leadp=min((p for pos,p in rr if pos==bp),key=lambda p:abs(p-float(r['P'])))
    add(f'<clipPath id="win{j}"><rect x="{x0}" y="{top-.9}" width="225" height="{base-top+.9}"/></clipPath>')
    add(f'<g clip-path="url(#win{j})" fill="{["#A94B37","#266783"][j]}" fill-opacity="0.88">')
    for pos,p in rr:
        add(f'<circle cx="{xx(pos):.5f}" cy="{yy(-math.log10(p)):.5f}" r="0.76"/>')
    end()
    line(x0,top,x0,base,'#8CA0A6',.55)
    line(x0,base,x1,base,'#8CA0A6',.55)
    px=xx(bp)
    py=yy(-math.log10(leadp))
    dot(px,py,1.95,'none',ink,.62)
    line(px+1.85,py-.5,px+13.7,py-3.3,color,.5)
    tx(px+15.1,py-3.55,r['rsID'],7.25,ink,True)
    end()
end()

if __name__=='__main__': save('A')
