"""Modulus-only finite two-torsion sign-product tests and a one-origin control."""
import hashlib
import json
import sys
import time
from math import gcd,lcm
from pathlib import Path
from flint import fmpz,fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"pooled-affine-torus"))
from run import MANIFEST,choose_trace,prime_at_or_after,seeded_integer

SMOOTH=lcm(*range(1,4097))


def sample_mod(n,slot,attempt,coefficient):
    length=(n.bit_length()+7)//8
    mask=(1<<n.bit_length())-1
    j=0
    while True:
        name=f"signed-torsion-native-v1/{n}/{slot}/{attempt}/{coefficient}/{j}".encode('ascii')
        k=int.from_bytes(hashlib.shake_256(name).digest(length),'big')&mask
        if k<n:
            return k
        j+=1


def mult(a,b,D,n):
    x,y=a; c,d=b
    return (x*c+D*y*d)%n,(x*d+y*c)%n


def norm_check(x,D,n):
    return (x[0]*x[0]-D*x[1]*x[1])%n==1


def partial(n,T,parts,pos,g,group):
    if 1<g<n:
        assert n%g==0
        group.append(dict(channel=T,slot=pos,factor=int(g),other=n//g))
    elif g==n:
        parts.append([T,pos])


def raw_origin(n,D,i,gates,whole):
    attempt=0
    while True:
        a=sample_mod(n,i,attempt,0)
        b=sample_mod(n,i,attempt,1)
        norm=(a*a-D*b*b)%n
        g=gcd(norm,n)
        partial(n,'Cayley denominator',whole,i,g,gates)
        if g==1:
            inv=pow(norm,-1,n)
            w=((a*a+D*b*b)*inv%n,2*a*b*inv%n)
            assert norm_check(w,D,n)
            return w,attempt+1
        attempt+=1


def singular(w,n,pos,records,whole):
    g=gcd(int(w[1]),n)
    partial(n,'original singular curve',whole,pos,g,records)
    if g!=1:
        for s in (1,-1):
            partial(n,f'original scalar {s}',whole,pos,gcd(n,int(w[0])-s),records)


def signed_halves(z,D,n):
    seq=[z[0]]
    for w in z[1:]:
        wi=(w[0],-w[1])
        seq=[mult(x,w,D,n) for x in seq]+[mult(x,wi,D,n) for x in seq]
    return seq


def grouped(points):
    by_x={}
    for idx,(x,y) in enumerate(points):
        by_x.setdefault(int(x),{}).setdefault(int(y),idx)
    return by_x


def poly(n,roots):
    ring=fmpz_mod_poly_ctx(n)
    X=ring.gen()
    pl=[X-x for x in roots]
    while len(pl)>1:
        pl=[pl[i]*pl[i+1] for i in range(0,len(pl)-1,2)]+(pl[-1:] if len(pl)%2 else [])
    return pl[0]


def sign_word(half,mask):
    return [1]+[-1 if (mask>>i)&1 else 1 for i in range(half-1)]


def search(n,D,z):
    start=time.process_time()
    h=len(z); m=h//2
    half_L=grouped(signed_halves(z[:m],D,n));half_R=grouped(signed_halves(z[m:],D,n))
    polynomial=poly(n,half_L)
    right=list(half_R)
    vals=polynomial.multipoint_evaluate(right)
    accum=fmpz(1)
    for v in vals:
        accum=accum*int(v)%n
    g=gcd(int(accum),n)
    out=dict(left_unique=len(half_L),right_unique=len(half_R),product_gcd=g,
             product_hex=hex(int(accum)),hit=None,global_x_encountered=0,
             aligned_global_encountered=0,elementary_assertions=0)
    if g!=1:
        for xr,pv in zip(right,vals):
            if gcd(n,int(pv))==1: continue
            for xl,left in half_L.items():
                gx=gcd(n,xl-xr)
                if gx==1: continue
                for yl,ml in left.items():
                    for yr,mr in half_R[xr].items():
                        gs={s:gcd(gx,yl+s*yr) for s in [-1,1]}
                        assert gcd(n,gs[1]*gs[-1])==gx
                        out['global_x_encountered']+=gx==n
                        out['aligned_global_encountered']+=gx==n and n in gs.values()
                        for s,gg in gs.items():
                            if 1<gg<n:
                                signs=sign_word(m,ml)+[s*e for e in sign_word(m,mr)]
                                value=(1,0)
                                for zz,e in zip(z,signs):
                                    w=(zz[0],zz[1]*e)
                                    value=mult(value,w,D,n)
                                assert gcd(n,int(value[0])-1,int(value[1]))==gg and n%gg==0
                                out['hit']=dict(factor=gg,cofactor=n//gg,maskL=ml,maskR=mr,
                                           signs=''.join('+' if e==1 else '-' for e in signs),
                                           x_gcd=gx,orientation=s,xprod=hex(int(value[0])),
                                           yprod=hex(int(value[1])))
                                out['elementary_assertions']+=1
                                break
                        if out['hit']: break
                    if out['hit']: break
                if out['hit']: break
            if out['hit']:break
    return dict(out,cpu=time.process_time()-start)


def measure(n,label,h):
    now=time.process_time();wall=time.monotonic()
    n=int(n);t,div=choose_trace(n)
    out=dict(label=label,n=str(n),h=h,t=t,initial=div)
    if t is None or div:
        return dict(out,cpu=time.process_time()-now,wall=time.monotonic()-wall)
    D=t*t-4
    cv=fmpz_mod_poly_ctx(n)
    F=cv([-D,0,1])
    E=(n*n-1)*SMOOTH<<(n.bit_length()+1)
    start=time.process_time()
    attempts=[];raw=[];ret=[];setup=[];whole=[];sing1=[];sing2=[];unit1=[];unit2=[]
    power0=None
    for i in range(h):
        w,count=raw_origin(n,D,i,setup,whole)
        attempts.append(count)
        raw.append(w)
        singular(w,n,i,sing1,whole)
        pt=time.process_time()
        x=cv(list(w)).pow_mod(fmpz(E),F)
        if i==0:
            power0=time.process_time()-pt
        v=(fmpz(int(x[0])),fmpz(int(x[1])))
        assert norm_check(v,D,n)
        ret.append(v)
        partial(n,'one retained identity',whole,i,gcd(n,int(v[0])-1,int(v[1])),unit1)
    prepare_ind=time.process_time()-start
    start=time.process_time()
    m0=raw[0];m1=ret[0]
    keep=[]
    for i in range(h):
        singular(m0,n,i,sing2,whole)
        keep.append(m1)
        partial(n,'one retained identity',whole,i,gcd(n,int(m1[0])-1,int(m1[1])),unit2)
        m0=mult(m0,m0,D,n);m1=mult(m1,m1,D,n)
    prepare_shared=time.process_time()-start
    independent=search(n,D,ret)
    shared=search(n,D,keep)
    return dict(out,D=D,attempts=attempts,setup=setup,exp_bits=E.bit_length(),
              singleton=[unit1,unit2],singular=[sing1,sing2],whole=whole,
              prep_independent=prepare_ind,prep_shared_added=prepare_shared,first_power_cpu=power0,
              retained_sha256=hashlib.sha256(';'.join(f'{hex(int(x))},{hex(int(y))}' for x,y in ret).encode()).hexdigest(),
              first_retained=[hex(int(x)) for x in ret[0]],
              independent=independent,one_origin=shared,cpu=time.process_time()-now,wall=time.monotonic()-wall)


def ordinary(j,i):
    return prime_at_or_after(seeded_integer(f'signed-torsion-ordinary-v1/{j}/{i}',1<<43,(1<<44)-10000))


def main():
    assert hashlib.sha256(MANIFEST.read_bytes()).hexdigest()=='a06827471b05a414542162855a16d21643173a3cbf3862dff3d6af6869596489'
    known=[('near',1000003,1000033),('ratio',1000003,7000003)]
    cases=[('hard',k,int(n),26) for k,n in (line.split() for line in MANIFEST.read_text().splitlines())]
    cases+=[('controls',f'ordinary-{j}',ordinary(j,0)*ordinary(j,1),16) for j in range(16)]
    cases+=[('controls',s,p*q,16) for s,p,q in known]
    with (HERE/'hard.jsonl').open('w') as hoff, (HERE/'controls.jsonl').open('w') as coff:
        for kind,k,n,h in cases:
            if (kind=='controls' and k.startswith('ordinary') and
                    ordinary(int(k.split('-')[1]),0)==ordinary(int(k.split('-')[1]),1)):
                row=dict(label=k,n=str(n),square=True)
            else:
                row=measure(n,k,h)
            print(json.dumps(row,separators=(',',':')),file=hoff if kind=='hard' else coff,flush=True)

if __name__=='__main__':
    main()
