"""Tie the independent runs to the exact source files and check the target rectangle."""
from pathlib import Path
import json
from fractions import Fraction as Q
from hashlib import sha256
from collections import defaultdict
RED=Path(__file__).resolve().parent
ROOT=RED.parent
J=ROOT/'high'/'joint'
def need(p,*x):
    if not p:raise ArithmeticError(*x)
def read(p):return json.loads(p.read_bytes())
def digest(p):return sha256(p.read_bytes()).hexdigest()
def lines(name):
    return [s.split() for s in (RED/name).read_text(encoding='utf-8-sig').splitlines() if s.startswith('PASS ')]
def indexed(rows,key):
    z={r[key]:r for r in rows}
    need(len(z)==len(rows))
    return z
stats=defaultdict(list)
def add(mode,f,s,upper,threshold,leaves):
    need(digest(f)==s,f)
    t=read(f)
    need(t['ml']==0 and t['mh']==6000)
    need(threshold-upper==Q(1,10000 if mode=='sky' else 1000))
    need(t['hi']>t['lo'] and 0<=t['wl']<t['wh']<=5200 and int(leaves)>0)
    c=min(t['left'][32],t['right'][32])
    need(c>0)
    stats[mode].append((t['lo'],t['hi'],t['wl'],t['wh'],c,int(leaves)))
for name,expected in [('manifest4400.json','eebfc54526becff87c594dcadd20594c388f3797d7dbb5a38a5c89bf0c2e156d'),
                      ('manifest5200.json','6b471d329cb89df57f41b49e8d2584a9de37fa9975a1e7cb5b94424104577fb6')]:
    need(digest(J/name)==expected,name)
m44=read(J/'manifest4400.json')
m52=read(J/'manifest5200.json')
p=indexed([r for r in lines('AdjacentPSD.log') if r[1].endswith('.json')],1)
z=indexed([r for r in lines('AdjacentSpatial.log') if r[1].endswith('.json')],1)
need(len(p)==len(z)==len(m44['tables'])==15)
for r in m44['tables']:
    n=r['file']
    need(p[n][2]=='target' and Q(p[n][3])==Q(r['upper']))
    add('4400',J/'tables4400'/n,r['sha256'],Q(r['upper']),Q(r['threshold']),z[n][2])
batch=lines('AdjacentFull.log')
need(any(r[1]=='batch' for r in batch))
r52=indexed([r for r in batch if r[1]=='5200'],2)
sky=indexed([r for r in batch if r[1]=='sky'],2)
need(len(r52)==len(m52['tables'])==38 and len(sky)==14)
for r in m52['tables']:
    n=r['file']
    a=r52[n]
    need(a[3]==r['sha256'] and Q(a[4])==Q(r['upper']) and Q(a[5])==Q(r['threshold']))
    add('5200',J/'tables5200'/n,a[3],Q(a[4]),Q(a[5]),a[7])
for n,r in sorted(sky.items()):
    add('sky',ROOT/'lead'/'skytables'/n,r[3],Q(r[4]),Q(r[5]),r[7])
def coverage(rows,a,b,w,W):
    xs=sorted({a,b,*[x for row in rows for x in row[:2] if a<x<b]})
    ys=sorted({w,W,*[x for row in rows for x in row[2:4] if w<x<W]})
    for i,j in zip(xs,xs[1:]):
        for l,h in zip(ys,ys[1:]):
            need(any(T<=i<j<=U and L<=l<h<=H for T,U,L,H,*_ in rows),i,j,l,h)
    print('rectangle',a,b,w,W,'closed cells',(len(xs)-1)*(len(ys)-1))
for name,rows in stats.items():
    print(name,'tables',len(rows),'leaves',sum(row[-1] for row in rows),'min lambda32 x10^9',min(row[-2] for row in rows))
coverage(stats['sky'],4250,7050,0,5200)
coverage(stats['4400'],6800,9450,0,4400)
coverage(stats['5200'],6800,9450,4400,5200)
coverage(sum(stats.values(),[]),4250,9450,0,5200)
need(Q('.28')**2/100>Q(1,10000) and (1-Q('.99')**2)/20>Q(1,10000))
need(Q('.722')**2>Q('.52') and Q('.139')/102400>Q(1,750000))
print('PASS all inputs and middle coverage')
