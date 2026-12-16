from math import gcd
from pathlib import Path
from runpy import run_path
import json,sys
from time import process_time
from flint import fmpz_mod_poly_ctx

ROOT=Path(__file__).resolve().parent
BASE=run_path(str(ROOT/'cubic-rank-cayley.py'))
WIDTH=1024


def word(n,e1,e2,e3,shift):
    ctx=fmpz_mod_poly_ctx(n);x=ctx.gen()
    char=x**3-e1*x*x+e2*x-e3
    if shift:
        v=pow(x,shift,char)
        h=[]
        for _ in range(3):
            h.append(int(v[2]))
            v=v*x%char
    else:
        h=[0,0,1]
    points=[]
    for j in range(1,WIDTH+1):
        h.append((e1*h[-1]-e2*h[-2]+e3*h[-3])%n)
        points.append((j,h[-1],h[-2]))
    return points


def chart(n,points):
    mixed=False;guards=[];finite=[];pref=[1]
    for j,y,x in points:
        g=gcd(n,x)
        if g==1:
            pref.append(pref[-1]*x%n);finite.append((j,y,x))
        elif g!=n or gcd(n,y)!=1:
            mixed=True;guards.extend(v for v in (g,gcd(n,y)) if 1<v<n)
    u=pow(pref[-1],-1,n);reps={}
    for a in range(len(finite)-1,-1,-1):
        j,y,x=finite[a]
        reps[y*u*pref[a]%n]=j
        u=u*x%n
    return mixed,guards,reps


def compare(n,e1,e2,e3,rank):
    start=process_time()
    ab=word(n,e1,e2,e3,0);cd=word(n,e1,e2,e3,n)
    lm,lg,left=chart(n,ab);rm,rg,right=chart(n,cd)
    def done(hit):
        return dict(hit=hit,mixed=lm or rm,h_guard=str(min(lg+rg)) if lg or rg else None,rank_g=str(rank),
                    unique_left=len(left),unique_right=len(right),global_overlap=len(set(left).intersection(right)),
                    pair_count=WIDTH**2,cpu_s=process_time()-start)
    def result(i,j,g):
        return done(dict(i=i,j=j,factor=str(g),raw_g=str(gcd(n,g*rank))))
    if lm or rm:
        for i,y,x in ab:
            for j,v,w in cd:
                g=gcd(n,y*w-v*x)
                if 1<g<n:return result(i,j,g)
        return done(None)
    if not right or not left:
        return done(None)
    ctx=fmpz_mod_poly_ctx(n)
    fs=[ctx([-s,1]) for s in right]
    while len(fs)>1:
        fs=[fs[i]*fs[i+1] if i+1<len(fs) else fs[i] for i in range(0,len(fs),2)]
    for common in (False,True):
        vals=[s for s in left if (s in right)==common]
        f=fs[0].derivative() if common else fs[0]
        if not vals:continue
        for s,residue in zip(vals,f.multipoint_evaluate(vals)):
            if gcd(int(residue),n)==1:continue
            for t,j in right.items():
                if s==t:continue
                g=gcd(s-t,n)
                if 1<g<n:return result(left[s],j,g)
            raise AssertionError('missing right-hand leaf')
    return done(None)


def run(n):
    b=BASE['run'](n)
    ans=dict(n=str(n),cub=None,quadratic=None,base_cpu=b['cpu_s'])
    if b['cub']:
        row=b['cub'][0];z,y,x=map(int,row['z']);a=b['a']
        norm=BASE['norm3']
        e2=(norm((z+1,y,x),a)-norm((z-1,y,x),a)-2)//2%n
        ans['cub']=compare(n,(3*z+6*x)%n,e2,norm((z,y,x),a)%n,int(row['rank2']))
    if b['quadratic']:
        tr=int(b['quadratic'][0]['trace'])
        ans['quadratic']=compare(n,(tr+1)%n,(tr+1)%n,1,gcd(n,(tr-2)**2*(tr*tr-4)))
    return ans
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1])),separators=(',',':')))
