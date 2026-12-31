#!/usr/bin/env python3
"""BBI Figure 5, version 7. Reproduce all panels using the adjacent CSV files.

Python 3.9+ standard library. Inkscape 1.x is needed for PNG and PDF only.
Run: python figure5.py [--svg-only] [--inkscape PATH]
"""

import argparse
import csv
import itertools
import os
from pathlib import Path
import shutil
import subprocess
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parent
OUT = Path(ROOT / "BBI_Figure5")

# Fixed V7 order. Task codes 12, 1 and 2 denote all cases, SMD and ESD.
tasks=['All cases vs. HC','SMD vs. HC','ESD vs. HC']
pops=['ALL','Female','Male','BMI','BMI_Female','BMI_Male','Chronic','Chronic_Female','Chronic_Male']
keys=['12','1','2']
models=[('covr10','10 covariates'),('Hae_Bio','61 biomarkers'),('Top19','19 biomarkers'),('Top19_covr3','19 biomarkers + age, sex and BMI'),('Hae_Bio_covr10','61 biomarkers + 10 covariates'),('Top19_covr10','19 biomarkers + 10 covariates')]
covs=[('Age','Age'),('Sex_cate','Sex'),('BMI_cate','BMI category'),('chronic_num','Chronic disease burden'),('family_history','Family history of depression'),('Townsend_index_cate','Townsend deprivation index'),('Qualifications_cate','Education'),('Smoking_status_cate','Smoking status'),('Alcohol_status_cate','Alcohol use'),('IPAQ_cate','Physical activity')]
prsk='PRS_Score_5e-02'
blood='HDL TRIG CRP WBC NEcnt HLRc RETcnt RBC HGB UA UREA CYSC VITD GLU GGT TBIL TEST SHBG OEST'.split()

# These containers are populated exclusively from the three CSV files.
dt, counts = {}, {}
full = [{}, {}, {}]
shr = [{}, {}, {}]
topsets = [set(), set(), set()]


def key_of(pop, task, model, with_prs):
    experiment = pops[pop] + "_cluster" + keys[task] + "_vs_0"
    return experiment, models[model][0] + ("_PRS" if with_prs else "")


def rows(filename):
    with (ROOT / filename).open("r", encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def check(condition, context):
    if not condition:
        raise ValueError(f"Unexpected or inconsistent input: {context}")


def load_performance(filename, indices):
    # The full-sample, 19-marker + covariate results occur in both panels.
    expected = {key_of(*v): v for v in indices}
    for row in rows(filename):
        key = row["exp_Name"], row["model_name"]
        check(key in expected, (filename, key))
        p, j, _, q = expected.pop(key)
        check(row["task"] == tasks[j] and row["PRS"] == ("No", "Yes")[q], key)
        v, lo, hi = values = tuple(float(row[k]) for k in ("AUC", "AUC_CI_low", "AUC_CI_high"))
        check(0 <= lo <= v <= hi <= 1 and .65 <= v <= .95, (key, values))
        check(dt.setdefault(key, values) == values, (key, "A/B disagreement"))
        ns = int(row["test_cases"]), int(row["test_controls"])
        check(min(ns) > 0 and counts.setdefault((p, j), ns) == ns, (key, ns))
    check(not expected, (filename, "missing rows", list(expected)))


def load_data():
    load_performance("A_performance.csv", itertools.product([0], range(3), range(6), range(2)))
    load_performance("B_subgroups.csv", itertools.product(range(9), range(3), [5], range(2)))
    for p in range(9):
        check(counts[p, 0][0] == counts[p, 1][0] + counts[p, 2][0], (p, "case counts"))
        check(len({counts[p, j][1] for j in range(3)}) == 1, (p, "shared controls"))

    labels = dict(covs + [(prsk, "PRS")] + [(k, k) for k in blood])
    for row in rows("C_shap.csv"):
        j = tasks.index(row["task"])
        k = row["feature"]
        check(k in labels and row["label"] == labels[k] and k not in full[j], (j, k))
        rank, value = int(row["full_rank"]), float(row["full_mean_abs_shap"])
        check(1 <= rank <= 72 and 0 <= value <= .4, (j, k, rank, value))
        full[j][k] = rank, value
        circle = int(row["show_circle"])
        if k in blood:
            r = int(row["biomarker_only_rank"])
            v = float(row["biomarker_only_mean_abs_shap"])
            check(1 <= r <= 61 and 0 <= v <= .4 and circle == int(r <= 10), (j, k, r, v))
            shr[j][k] = r, v
            if circle:
                topsets[j].add(k)
        else:
            check(circle == 0 and not row["biomarker_only_rank"]
                  and not row["biomarker_only_mean_abs_shap"], (j, k))
    for j in range(3):
        check(set(full[j]) == set(labels) and set(shr[j]) == set(blood), tasks[j])
        check({shr[j][k][0] for k in topsets[j]} == set(range(1, 11)), tasks[j])
        for data in (full[j], shr[j]):
            check(len({r for r, _ in data.values()}) == len(data), (j, "duplicate ranks"))
    check(set.union(*topsets) == set(blood), "top-10 union")


# Vector drawing primitives. Units are points. All text remains editable in SVG.
d = []
add = d.append
ink='#1D282E';mid='#465D66';gray='#86989E';light='#CED7DA'
red='#B45540';blue='#2F708C';white='#FFFFFF';slate='#526F86'


def group(name): add(f'<g id="{name}">')


def end():add('</g>')


def tx(x,y,txt,sz=6.8,c=ink,b=False,align='start',rotate=0,italic=False,raw=False):
    tr=f' transform="rotate({rotate} {x:.3f} {y:.3f})"' if rotate else ''
    it=' font-style="italic"' if italic else ''
    text=str(txt) if raw else escape(str(txt))
    add(f'<text x="{x:.3f}" y="{y+sz*.335:.3f}" font-size="{sz}" fill="{c}" font-weight="{700 if b else 400}" text-anchor="{align}"{tr}{it}>{text}</text>')


def ct(x,y,txt,sz=6.8,c=ink,b=False,**kwargs):tx(x,y,txt,sz,c,b,'middle',**kwargs)


def rt(x,y,txt,sz=6.8,c=ink,b=False,**kwargs):tx(x,y,txt,sz,c,b,'end',**kwargs)


def rect(x,y,w,h,c):
    add(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" fill="{c}"/>')


def line(x,y,u,v,c=gray,w=.45,dash=''):
    dd=f' stroke-dasharray="{dash}"' if dash else ''
    add(f'<path d="M{x:.3f} {y:.3f}L{u:.3f} {v:.3f}" fill="none" stroke="{c}" stroke-width="{w}"{dd}/>')


def dot(x,y,r,c,edge='none',lw=.45):
    add(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r:.3f}" fill="{c}" stroke="{edge}" stroke-width="{lw}"/>')


def title(x,y,s,title):
    tx(x,y,s,11.6,ink,True);tx(x+13,y,title,8.9,ink,True)


def mix(a,b,t):
    t=max(0,min(1,t))
    return '#'+''.join('%02x'%round(int(a[i:i+2],16)*(1-t)+int(b[i:i+2],16)*t) for i in (1,3,5))


def interp(v,stops):
    for i,(x,c) in enumerate(stops[:-1]):
        xx,cc=stops[i+1]
        if v<=xx:return mix(c,cc,(v-x)/(xx-x))
    return stops[-1][1]
tcols=[slate,red,blue]
muted='#BAC8CC'
width=510.24


def setup(H):
    add(f'<svg width="{width}pt" height="{H}pt" viewBox="0 0 {width} {H}" xmlns="http://www.w3.org/2000/svg" font-family="Arial, Liberation Sans, sans-serif">')
    add('<title>Biomarker selection and discrimination of current depression and its subtypes from controls</title>')
    rect(0,0,width,H,white)


# A/B use one continuous scale and the same three task midpoints as C.
stops=[(.65,'#F2F5EE'),(.70,'#D4EAE0'),(.75,'#90C9BA'),(.785,'#63A99F'),(.813,'#27787B'),(.86,'#185D6D'),(.90,'#13455F'),(.95,'#0D2F49')]
left=128; ww=119; step=128.5
midcol=[left+step*j+ww*.5 for j in range(3)]


def headers(y):
    for xc,name,c in zip(midcol,tasks,tcols):
        ct(xc,y,name,8.05,c,True)


def grida(x,y,w,h,steps,labels):
    for k in range(steps+1):
        x1=x+k*w/steps
        line(x1,y,x1,y+h,('#9EB0B2' if k==0 else '#DAE3E4'),.48 if not k else .4)
        line(x1,y+h,x1,y+h+2.1,gray,.5)
        ct(x1,y+h+7.8,labels[k],6.55,mid)
    line(x,y+h,x+w,y+h,gray,.5)


def scale(y):
    x=363; w=130
    add('<defs><linearGradient id="auc">'+''.join(f'<stop offset="{(k-.65)/.30*100:.5f}%" stop-color="{v}"/>' for k,v in stops)+'</linearGradient></defs>')
    rt(x-12,y,'Mean AUC (A–B)',6.95,ink,True)
    rect(x,y-3.9,w,5.5,'url(#auc)')
    for v in (.65,.75,.85,.95):
        a=x+(v-.65)*w/.3
        line(a,y+1.7,a,y+3.4,gray,.44)
        ct(a,y+7.3,f'{v:.2f}',6.35,mid)


def prsheads(y):
    for j in range(3):
        for q,label in enumerate(('Without PRS','With PRS')):
            ct(left+step*j+(q+.5)*ww*.5,y,label,7.05,mid)



def cell(x,y,w,h,pop,j,m,q,ci=False):
    name,model=key_of(pop,j,m,q)
    val,lo,hi=dt[name,model]
    assert .65<=val<=.95
    base=interp(val,stops)
    tc=white if val>=.80 else '#0E1E26'
    add(f'<g data-pop="{name}" data-model="{model}">')
    rect(x+.36,y+.4,w-.72,h-.80,base)
    if ci:
        ct(x+w/2,y+h*.33,f'{val:.3f}',7.85,tc,True)
        ct(x+w/2,y+h*.728,f'{lo:.3f}–{hi:.3f}',6.0,tc)
    else:
        ct(x+w/2,y+h*.5,f'{val:.3f}',7.9,tc,True)
    end()
# Panel A: six predictor sets, two PRS settings, three tasks.


def fulltest(y):
    group('A-test')
    title(5,y,'A','Test AUC by predictor set in the full sample')
    scale(y)
    headers(y+17.5)
    for i in range(3):ct(midcol[i],y+27.8,format(counts[0, i][0],',')+' cases',6.8,mid)
    rt(left-6,y+27.8,format(counts[0, 0][1],',')+' shared controls',6.8,mid)
    prsheads(y+38.5)
    rt(left-6,y+38.5,'Predictors',7.35,ink,True)
    yy=y+44.8
    h=14.8
    for ii,(key,name) in enumerate(models):
        if ii==3:yy+=3.6
        rt(left-6,yy+h/2,name,7.05,ink,ii==5)
        for j,q in itertools.product(range(3),range(2)):
            cell(left+step*j+q*ww*.5,yy,ww/2,h,0,j,ii,q)
        yy+=h
    end()
    return yy+19.5
# Panel B: three sample definitions crossed with sex, PRS setting and task.


def subgroups(y):
    group('B-subgroups')
    title(5,y,'B','Test AUC by sex and sample restriction')
    rt(504,y,'19 biomarkers + covariates',7.4,mid,True)
    headers(y+15.5)
    tx(5,y+26.8,'Sample',7.15,ink,True)
    ct(109,y+26.8,'PRS',7.15,ink,True)
    for j in range(3):
        for sx,txt in enumerate(['Overall','Women','Men']):
            ct(left+j*step+(sx+.5)*ww/3,y+26.8,txt,7.05,mid)
    h=20.2
    labels=[['Full sample'],['18.5 ≤ BMI < 30 kg/m²'],['No recorded hypertension,','ischemic heart disease','or diabetes']]
    yy=y+33.5
    for s in range(3):
        labs=labels[s]
        for i,t in enumerate(labs):
            tx(5,yy+h+(i-(len(labs)-1)*.5)*8.5,t,6.75,ink,True)
        for q in range(2):
            ct(109,yy+h*.5,['No','Yes'][q],7.35,mid,False)
            for j,sx in itertools.product(range(3),range(3)):
                cell(left+step*j+sx*ww/3,yy,ww/3,h,s*3+sx,j,5,q,True)
            yy+=h
        if s<2:
            line(5,yy+1.8,left-6,yy+1.8,light,.45)
            yy+=3.6
    end()
    tx(5,yy+9.7,'Ranges are 95% CIs from 1,000 stratified bootstrap resamples. Models omitted the variables used to define each subgroup.',6.65,mid)
    return yy+27


def legend(y):
    for j,c in enumerate(tcols):rect(5+5.75*j,y-2.6,5.2,5.2,c)
    tx(26,y,'Full models (61 biomarkers + 10 covariates + PRS)',7,ink)
    dot(248,y,2.1,white,ink,.85)
    tx(255,y,'Biomarker-only models (top 10 of 61 per task)',7,ink)
# Panel C: 30 bars per task from the full model. Each task has ten circles.


def importance(y):
    group('C-importance')
    title(5,y,'C','Feature importance in the development set')
    rt(504,y,'Mean absolute SHAP value across five validation folds',6.9,mid)
    legend(y+15)
    headers(y+30)
    rt(left-6,y+30,'Predictor',7.35,ink,True)
    top=y+37.3
    rh=9.55
    gp=3.15
    grps=[('Covariates',covs),('PRS',[(prsk,'PRS')]),('19 selected biomarkers',[(k,k) for k in blood])]
    bot=top+rh*30+gp*2
    yy=top
    for label,grp in grps:
        H=len(grp)*rh
        if len(grp)>1:
            ct(10,yy+H/2,label,6.85,mid,True,rotate=-90)
            rect(19,yy+.4,2.35,H-.8,'#99AFB2')
        for i,(k,lab) in enumerate(grp):
            cy=yy+rh/2
            if i%2==0:rect(25,yy,479,rh,'#F2F5F4' if k!=prsk else '#E6EEEF')
            rt(left-6,cy,lab,6.9,ink,k in [prsk])
            yy+=rh
        yy+=gp
    for j,c in enumerate(tcols):
        x=left+j*step
        grida(x,top,ww,bot-top,4,['0','0.1','0.2','0.3','0.4'])
        yy=top
        for label,grp in grps:
            for i,(k,lab) in enumerate(grp):
                cy=yy+rh/2
                n,val=full[j][k]
                bw=ww*val/.4
                add(f'<g data-task="{j}" data-name="{k}">')
                rect(x,cy-rh*.31,bw,rh*.62,c)
                if k in topsets[j]:
                    xx=x+ww*shr[j][k][1]/.40
                    dot(xx,cy,2,white,ink,.81)
                if n<=3:
                    if bw>=ww-22 or k in topsets[j]:
                        offset=min(bw-2.0,ww*shr[j][k][1]/.4-4.8) if k in topsets[j] else bw-2.
                        rt(x+offset,cy,f'{val:.3f}',6.45,white,True)
                    else:tx(x+max(bw,ww*shr[j][k][1]/.4+1.2 if k in topsets[j] else 0)+2.3,cy,f'{val:.3f}',6.5,c,True)
                if k==prsk:tx(x+bw+2.4,cy,f'{val:.3f}',6.6,c,True)
                end()
                yy+=rh
            yy+=gp
    end()
    tx(5,bot+20,'Circles mark the 10 highest mean absolute SHAP values in each biomarker-only model. The three lists yielded 19 distinct biomarkers.',6.55,mid)
    return bot+28


def inkscape_path(custom):
    if custom:
        found = shutil.which(str(Path(custom).expanduser()))
        if found:
            return found
        raise FileNotFoundError(f"Cannot run the requested Inkscape executable: {custom}")
    for name in ("inkscape.com", "inkscape.exe", "inkscape") if os.name == "nt" else ("inkscape",):
        found = shutil.which(name)
        if found:
            return found
    candidates = [Path("/Applications/Inkscape.app/Contents/MacOS/inkscape"),
                  Path.home() / "Applications/Inkscape.app/Contents/MacOS/inkscape",
                  Path("/opt/homebrew/bin/inkscape"), Path("/snap/bin/inkscape")]
    if os.name == "nt":
        for env in ("ProgramW6432", "ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"):
            if os.environ.get(env):
                root = Path(os.environ[env])
                for folder in (root / "Inkscape", root / "Programs" / "Inkscape"):
                    for exe in ("bin/inkscape.com", "bin/inkscape.exe", "inkscape.exe"):
                        candidates.append(folder / exe)
    for path in candidates:
        if path.is_file() and os.access(path, os.X_OK):
            return str(path)
    raise FileNotFoundError("Install Inkscape 1.x, use --inkscape PATH, or run --svg-only.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--svg-only", action="store_true", help="Skip the PNG and PDF exports.")
    parser.add_argument("--inkscape", metavar="PATH", help="Path to the Inkscape executable.")
    args = parser.parse_args()
    try:
        load_data()
        setup(850)
        height = round(importance(subgroups(fulltest(10))), 3)
        d[0] = d[0].replace("850", str(height))
        d[2] = d[2].replace("850.000", str(height))
        add("</svg>")
        OUT.parent.mkdir(parents=True, exist_ok=True)
        svg = OUT.with_suffix(".svg")
        svg.write_bytes(chr(10).join(d).encode("utf-8"))
        print("Saved", svg)
        if args.svg_only:
            return
        tool = inkscape_path(args.inkscape)
        for ext in ("png", "pdf"):
            target = OUT.with_suffix("." + ext)
            options = ["--export-dpi=600"] if ext == "png" else []
            subprocess.run([tool, str(svg), *options, "--export-type=" + ext,
                            "--export-filename=" + str(target)], check=True)
            if not target.exists() or not target.stat().st_size:
                raise OSError(f"Export failed: {target}")
            print("Saved", target)
    except (ValueError, KeyError, OSError, csv.Error, subprocess.CalledProcessError) as exc:
        parser.exit(1, str(exc) + chr(10))


if __name__ == "__main__":
    main()
