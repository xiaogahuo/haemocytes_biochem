from pathlib import Path
import csv, math, argparse, base64, os, subprocess, shutil, sys
from collections import Counter
from xml.sax.saxutils import escape
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--regions',type=Path,default=root/'data')
parser.add_argument('--out',type=Path)
parser.add_argument('--svg-only',action='store_true')
args=parser.parse_args()
out=args.out or root/'export'
out.mkdir(parents=True,exist_ok=True)

def table(stem):
    path=root/'data'/(stem+'.csv')
    print('Read',path)
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def check(condition, msg):
    if not condition:
        raise ValueError(msg)
def fl(s):
    return None if s in ('','NA') else float(s)
def col(v):
    index=max(0,min(12,v+6))
    i=min(11,int(index))
    t=index-i
    return '#'+''.join(f'{round((1-t)*int(pal[i][j:j+2],16)+t*int(pal[i+1][j:j+2],16)):02x}' for j in (1,3,5))
pal=['#593688','#79549f','#9a7bb6','#bda7ce','#d3c6df','#e6e0eb','#f5f6f3','#d4e9e2','#acd7cb','#7fc0af','#4ba094','#22807a','#04635f']
W=510.24
H=714.96
d=[]
add=d.append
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
def diamond(x,y,r,c):
 add(f'<path d="M{x-r:.3f} {y:.3f}l{r} {-r} {r} {r} {-r} {r}Z" fill="{c}"/>')
def title(x,y,s,title):
 tx(x,y,s,11.6,ink,True);tx(x+13,y,title,8.9,ink,True)
teal='#167F77'
orange='#BB7834'
ev='#33698B'
groupgray='#F4F7F7'
dash='#B5BFC2'
add(f'<svg width="{W}pt" height="{H}pt" viewBox="0 0 {W} {H}" xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" font-family="Arial, Liberation Sans, sans-serif">')
add('<title>Regional genetic associations and molecular evidence for two depression subtypes</title>')
add('<desc>Panel A from regional GWAS. B-E from Figure 4 V5 source tables.</desc>')

add('<defs><linearGradient id="zbar">'+''.join(f'<stop offset="{i/12:.8f}" stop-color="{c}"/>' for i,c in enumerate(pal))+'</linearGradient></defs>')
rect(0,0,W,H,white)

def power10(base, exponent):
    return base+'<tspan dy="-2.5" font-size="74%">−'+str(exponent)+'</tspan>'
def zbar(x,y,span):
    rect(x,y-2.35,span,4.7,'url(#zbar)')
    for z in [-6,0,6]:
        ct(x+span*(z+6)/12,y+7.25,str(z).replace('-','−'),5.8,mid)

def save(panel=''):
    if panel:
        x,y,w,h={'A':(0,0,W,120),'B':(0,119,W,322),'C':(0,441,264,143),'D':(263,441,W-263,143),'E':(0,585,W,H-585)}[panel]
        d[0]=d[0].replace(f'width="{W}pt" height="{H}pt" viewBox="0 0 {W} {H}"',f'width="{w}pt" height="{h}pt" viewBox="{x} {y} {w} {h}"')
    name='Figure4_'+panel if panel else 'BBI_Figure4_V5_GWAS'
    add('</svg>')
    out.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=out) as temp:
        job=Path(temp)
        svg=job/(name+'.svg')
        svg.write_text('\n'.join(d),encoding='utf-8')
        inkscape=shutil.which('inkscape')
        files=[svg]
        if inkscape and not args.svg_only:
            for ext in ['pdf','png']:
                dest=job/(name+'.'+ext)
                subprocess.run([inkscape,str(svg),'--export-dpi=600','--export-filename='+str(dest)],check=True)
                files.append(dest)
        else:print('SVG only. Enable the Inkscape command to export PDF and PNG.')
        for f in files:
            os.replace(f,out/f.name)
            print('Saved',out/f.name)
