"""Factor-blind complement acquisition and full signed class comparison for one fixture."""
import collections
import functools
import itertools
import json
import math
from pathlib import Path
import sys
from sympy import factorint, isprime, sqrt_mod


def main_symbol(n,p):
    return pow(n % p,(p-1)//2,p)


@functools.lru_cache(None)
def small_root(M,p):
    r=int(sqrt_mod(-M,p))
    return min(r,p-r)


@functools.lru_cache(None)
def lift(M,p,e):
    r=small_root(M,p)
    h=1
    while h<e:
        h=min(2*h,e)
        modulus=p**h
        r=(r-(r*r+M)*pow(2*r,-1,modulus))%modulus
    assert (r*r+M)%p**e==0
    return r


def label_banks(N,M):
    u=1
    while (3*u)**2<=N:
        u*=3
    e=0
    while 3**e<u:
        e+=1
    ru=lift(M,3,e)
    r=min(ru,u-ru)
    t0=next(r+i*u for i in range(6) if math.gcd(((r+i*u)**2+M)//u,6)==1)
    bank=[]; rows=[]; events=[]
    stop='j_cap'
    for j in range(256):
        t=t0+6*u*j
        v,rem=divmod(t*t+M,u)
        assert rem==0 and math.gcd(v,6)==1
        if v>=N:
            stop='v_at_least_N'
            rows.append({'j':j,'t':t,'v':v,'skipped':stop})
            break
        factors={int(p):a for p,a in sorted(factorint(v).items())}
        assert all(isprime(p) for p in factors) and math.prod(p**a for p,a in factors.items())==v
        accepted=[]; overflow=[]
        for p in factors:
            g=math.gcd(p,N)
            if 1<g<N:
                events.append({'j':j,'prime':p,'gcd':g})
            if p==2 or M%p==0:
                continue
            assert main_symbol(-M,p)==1
            if p not in bank:
                if len(bank)<32:
                    bank.append(p);accepted.append(p)
                else:
                    overflow.append(p)
        rows.append({'j':j,'t':t,'v':v,'factors':list(factors.items()),'new_labels':accepted,'overflow':overflow})
        if len(bank)==32:
            stop='label_quota'
            break
    baseline=[]; tries=0; prime_candidates=0; aux_events=[]
    if bank:
        for p in range(3,200003,2):
            tries+=1
            if isprime(p):
                prime_candidates+=1;g=math.gcd(p,N)
                if 1<g<N:
                    aux_events.append({'candidate':p,'gcd':g})
                if M%p and main_symbol(-M,p)==1:
                    baseline.append(p)
            if len(baseline)==len(bank):
                break
    assert len(baseline)==len(bank)
    return {'u':u,'r':r,'t0':t0,'rows':rows,'stop':stop,'labels':bank,'native_gcd_events':events}, {
        'labels':baseline,'odd_candidates':tries,'prime_candidates':prime_candidates,'native_gcd_events':aux_events}


def form_key(a,b,c):
    """Proper positive form reduction with canonical boundary conventions."""
    while True:
        nb=(b+a-1)%(2*a)-a+1
        t=(nb-b)//(2*a)
        c+=t*(b+a*t)
        b=nb
        if a>c:
            a,b,c=c,-b,a
        else:
            return (a,abs(b) if a==c else b,c)


def word_key(M,p,k):
    if not k:
        return (1,0,M)
    a=p**abs(k)
    r=lift(M,p,abs(k))
    r=(r if k>0 else -r)%a
    return form_key(a,-2*r,(r*r+M)//a)


def graph_generator(M,modulus,r):
    """Shortest vector of the graph lattice, normalized to nonnegative real part."""
    def dot(v,w):
        return v[0]*w[0]+M*v[1]*w[1]
    u,w=(modulus,0),(-r,1)
    while True:
        if dot(w,w)<dot(u,u):
            u,w=w,u
        a,b=dot(u,u),dot(u,w)
        if 2*abs(b)<=a:
            break
        k=(2*b+a)//(2*a)
        w=(w[0]-k*u[0],w[1]-k*u[1])
    assert dot(u,u)==modulus
    if u[0]<0 or (u[0]==0 and u[1]<0):
        u=(-u[0],-u[1])
    assert (u[0]+r*u[1])%modulus==0
    return u


def quotient_record(N,M,words,i,j):
    l,k=words[i]['label'],words[i]['exponent']
    p,h=words[j]['label'],words[j]['exponent']
    exps=collections.Counter()
    exps[l]+=k
    exps[p]-=h
    r=0; mod=1; norm=1
    for ell,exp in sorted(exps.items()):
        if not exp:
            continue
        n=ell**abs(exp); q=n*n
        z=lift(M,ell,2*abs(exp))
        if exp<0:
            z=-z
        r+=mod*((z-r)*pow(mod,-1,q)%q)
        norm*=n;mod*=q
    x,y=graph_generator(M,mod,r)
    z=x*pow(norm,-1,N)%N
    cuts=[math.gcd(z-1,N),math.gcd(z+1,N)]
    zm=x*pow(norm,-1,M)%M
    twist_cuts=[math.gcd(zm-1,M),math.gcd(zm+1,M)]
    assert z*z%N==1 and zm*zm%M==1
    mixed=any(1<g<N for g in cuts)
    equal=words[i]['class']==words[j]['class']
    assert not equal or not mixed
    return {'indices':[i,j],'quotient_norm':norm,'generator':[x,y],'root':z,'native_gcds':cuts,'twist_gcds':twist_cuts,
            'twist_only_return':any(1<g<M and math.gcd(g,N)==1 for g in twist_cuts),
            'category':'mixed' if mixed else ('equal_class' if equal else 'synchronized_nonprincipal'),
            'pair_kind':'identity' if not k or not h else ('same_label' if l==p else 'distinct_labels')}


def arm(N,M,labels):
    wk=[(1,0)]+[(p,k) for p in labels for k in range(-16,17) if k]
    words=[{'label':p,'exponent':k,'class':word_key(M,p,k),'sqclass':word_key(M,p,2*k)} for p,k in wk]
    groups=collections.defaultdict(list)
    for i,word in enumerate(words):
        groups[word['sqclass']].append(i)
    pairs=[quotient_record(N,M,words,i,j) for ids in groups.values() for i,j in itertools.combinations(ids,2)]
    return {'words':words,'pairs':pairs,'squared_key_count':len(groups)}


def search(fixture):
    N=fixture['N'];s=1 if N%3==2 else 2;M=N*s
    shear,baseline=label_banks(N,M)
    return {**fixture,'s':s,'M':M,'shear_acquisition':shear,'baseline_acquisition':baseline,
            'shear':arm(N,M,shear['labels']),'baseline':arm(N,M,baseline['labels'])}


if __name__=='__main__':
    fixture=json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps(search(fixture),separators=(',',':')))
