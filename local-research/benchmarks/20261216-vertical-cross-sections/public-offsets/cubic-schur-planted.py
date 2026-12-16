"""Frozen planted diagnostic, plus a separate decimal-only search mode."""
from hashlib import sha256,shake_256
from math import gcd,prod
from pathlib import Path
import json,shutil,subprocess,sys,tempfile
from time import process_time
from flint import fmpz
from sympy import nextprime,primerange

ROOT=Path(__file__).resolve().parent
STEM='cubic-schur-planted'
CHART=(-1,8,4)
DELTA=-135


def multiply(a,b):
    p=[0]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):p[i+j]+=x*y
    for i in (4,3):
        p[i-2]+=3*p[i];p[i-3]-=3*p[i]
    return tuple(p[:3])


def build():
    tab=[(1,0,0)]
    for _ in range(128):tab.append(multiply(CHART,tab[-1]))
    return tab


def index(a):
    _,b,c=a
    return b**3-3*b*c*c+3*c**3


def norm(z):
    a,b,c=z;u=a+3*c
    return a*(u*u-b*(3*b-3*c))+3*c*(b*u-c*(3*b-3*c))-3*b*(b*b-c*u)


def det(x,y):
    return x[1]*y[2]-x[2]*y[1]


def strip(x,d):
    while (g:=gcd(x,d))>1:x//=g
    return x


def valid_ends(p,i,j,tab):
    if p in (2,3,5,139):return False
    tr=-262*pow(139,-1,p)%p
    seq=[2,tr]
    for k in range(2,j+1):seq.append((tr*seq[-1]-seq[-2])%p)
    for k in (1,i,j,j-i):
        a,b,c=tab[k]
        if any(norm((a-s*5**k,b,c))%p==0 for s in (-1,1)):return False
        if seq[k] in (p-2,2):return False
    return True


def search(n):
    from flint import fmpz_mod_poly_ctx
    start=process_time();ctx=fmpz_mod_poly_ctx(n);x=ctx.gen();mod=x**3-3*x+3
    base=ctx(list(CHART))*pow(5,-1,n)%mod
    powers=[ctx.one()]
    for _ in range(128):powers.append(powers[-1]*base%mod)
    count=0;hits=[]
    for j in range(2,129):
        for i in range(1,j):
            val=det(tuple(map(int,powers[i].coeffs()))+(0,0,0),
                    tuple(map(int,powers[j].coeffs()))+(0,0,0))
            g=gcd(n,val); count+=1
            if 1<g<n:hits.append(dict(i=i,j=j,g=str(g),probe=count))
    return dict(n=str(n),count=count,hits=hits,cpu_s=process_time()-start)


def generate():
    start=process_time();sm=prod(primerange(2,100001));tab=build()
    indices=list(map(index,tab));count=0
    for j in range(2,129):
        for i in range(1,j):
            count+=1;raw=abs(det(tab[i],tab[j]))
            if not raw:continue
            p=strip(strip(raw,sm),abs(indices[1]*indices[i]*indices[j]*indices[j-i]))
            if not 464<=p.bit_length()<=1536 or not fmpz(p).is_probable_prime():continue
            if not valid_ends(p,i,j,tab):continue
            print('qualified',i,j,p.bit_length(),flush=True)
            for counter in range(10000):
                bits=p.bit_length();seed=f'cubic-schur-witness/{p}/{i}/{j}/{counter}'.encode()
                ent=int.from_bytes(shake_256(seed).digest((bits+7)//8),'big')% (1<<(bits-1))
                q=int(nextprime((1<<(bits-1))+ent))
                if q.bit_length()!=bits or q==p or fmpz(DELTA).jacobi(q)==fmpz(DELTA).jacobi(p):continue
                if raw%q==0:continue
                break
            else:raise RuntimeError('no cofactor')
            n=p*q
            proof=subprocess.run(['gp','-q','-f'],input=f'print([isprime({p}),isprime({q})])\n',
                                 text=True,capture_output=True,check=True).stdout.strip()
            assert proof=='[1, 1]'
            with tempfile.TemporaryDirectory(prefix='planted-cubic-schur-') as tmp:
                src=Path(tmp)/'run.py';shutil.copyfile(Path(__file__),src)
                profile='(version 1)(allow default)(deny network*)(deny file-read* (subpath "/Users/sasha/rumor"))(deny file-write*)'
                child=subprocess.run(['/usr/bin/sandbox-exec','-p',profile,sys.executable,'-IB',str(src),str(n)],cwd=tmp,
                                    env={'PATH':'/usr/bin:/bin','LC_ALL':'C'},text=True,capture_output=True,check=True)
                blind=json.loads(child.stdout)
            assert any(h['i']==i and h['j']==j and int(h['g'])==p for h in blind['hits'])
            assert gcd(n,raw)==p
            return dict(n=str(n),p=str(p),q=str(q),i=i,j=j,ordinal=count,p_bits=p.bit_length(),n_bits=n.bit_length(),
                        raw=str(raw),target_gcd=str(gcd(n,raw)),gp=proof,q_counter=counter,blind=blind,
                        indices_mod_p={str(k):str(indices[k]%p) for k in (1,i,j,j-i)},comparison_ends_clear=True,
                        protocol_sha256=sha256((ROOT/(STEM+'-protocol.md')).read_bytes()).hexdigest(),cpu_s=process_time()-start)
    return dict(n=None,probes=count,cpu_s=process_time()-start)


if __name__=='__main__':
    if len(sys.argv)>1:print(json.dumps(search(int(sys.argv[1]))));raise SystemExit
    result=generate()
    (ROOT/(STEM+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k in ('i','j','ordinal','p_bits','n_bits','cpu_s','probes')})
