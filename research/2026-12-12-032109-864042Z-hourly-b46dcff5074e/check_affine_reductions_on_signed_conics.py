"""Prescribed signed and ordinary conic reductions. Requires sympy and PARI/GP."""
from itertools import combinations
from functools import reduce
from math import gcd, prod
from subprocess import run
import json
import sympy as S

def crc(pairs):
    n=1;x=0
    for a,m in pairs:
        if m>1:
            x+=n*(((a-x)*pow(n,-1,m))%m)
            n*=m
    return x


def fixtures(N,T,tau,root):
    atom=[int(p) for p in S.primerange(3,4501) if p%8==3 and gcd(N*T,p)==1
          and pow(int(tau*N*T)%p,(p-1)//2,p)==1]
    history={}
    for a,b in combinations(atom,2):
        ab=a*b;key=ab%(N*T)
        sought=crc([(ab*root*root,N),(ab,T)])
        for c,d in history.get(sought,[]):
            cd=c*d
            if gcd(ab,cd)==1 and all(pow(cd%l,(l-1)//2,l)==l-1 for l in (a,b)) and all(pow(ab%l,(l-1)//2,l)==1 for l in (c,d)):
                return (a,b),(c,d)
        history.setdefault(key,[]).append((a,b))
    raise ValueError('no fixture found')


def make_chart(fa,fb,C,root):
    A,B=prod(fa),prod(fb)
    m=abs(C); x=root%m
    assert (A*x*x-B)%m==0
    def roots(val,ps):return crc([(int(S.sqrt_mod(val(p)%p,p)),p) for p in ps])
    a=roots(lambda p:-C*pow(B,-1,p),fa)
    b=roots(lambda p:C*pow(A,-1,p),fb)
    j1=(b-x*a)*pow(m,-1,B)%B;j2=-x*A*pow(m,-1,B)%B
    M=S.Matrix([[m*B,x*A+m*j2,x*a+m*j1],[0,A,a],[0,0,1]])
    J=A*B*m
    assert M.det()==J
    G=M.T*S.diag(A,-B,-C)*M/J
    assert all(z.is_Integer for z in G) and abs(G.det())==1
    vals=';'.join(','.join(str(G[i,j]) for j in range(3)) for i in range(3))
    result=run(['gp','-q','-f'],input='z=qfsolve(['+vals+']);print(Vec(z/content(z)))\n',capture_output=True,check=True,text=True)
    u=S.Matrix(json.loads(result.stdout.strip()))
    coeff=G*u
    def egcd(a,b):
        if not b:return (abs(a),1 if a>=0 else -1,0)
        g,y,x=egcd(b,a%b)
        return g,x,y-(a//b)*x
    gg,v0,v1=egcd(int(coeff[0]),int(coeff[1]));g,k,v2=egcd(gg,int(coeff[2]))
    assert g==1
    v=S.Matrix([k*v0,k*v1,v2])
    v-=int((v.T*G*v)[0]//2)*u
    e=int((v.T*G*v)[0])
    t=(G*u).cross(G*v)
    t=t/reduce(gcd,map(int,t))
    eta=int((t.T*G*t)[0])
    H=S.Matrix.hstack(u,v,t)
    assert e in (0,1) and eta in (-1,1) and H.T*G*H==S.Matrix([[0,1,0],[1,e,0],[0,0,eta]])
    return M*H,e,eta


def physical_lift(N,fa,fb,T,tau,ordinary,target,chart):
    A,B=prod(fa),prod(fb);C=1 if ordinary else tau*N*T
    M,e,eta=chart
    U,V,W=target
    Q=lambda u,v,w:A*u*u-B*v*v-C*w*w
    if ordinary:
        assert Q(U,V,W)%N==0
        M_inv=M.inv()
        raw=M_inv*S.Matrix(target)
        h=[int(S.numer(z))*pow(int(S.denom(z)),-1,N)%N for z in raw]
    else:
        L=A*B*T
        u,v,w=[x*pow(L,-1,N)%N for x in target]
        assert Q(u,v,w)%N==0
        k=-(Q(u,v,w)//N)*pow(2*A*u,-1,N)%N
        point=L*S.Matrix([u+N*k,v,w])
        raw=M.inv()*point
        assert all(z.is_Integer for z in raw) and Q(*map(int,point))%(N*N)==0
        h=[int(z)%N for z in raw]
    i,j,z=h;I=(i+e*j*pow(2,-1,N))%N
    assert (2*I*j+eta*z*z)%N==0
    Vinf=gcd(N,pow(gcd(j,N),N.bit_length(),N));Vzero=N//Vinf
    ps=[];qs=[]
    def add(s,t,m):
        ps.append((s,m));qs.append((t,m))
    if Vzero>1:add(z*pow(j,-1,Vzero),1,Vzero)
    if Vinf>1:add(1,-eta*z*pow(2*I,-1,Vinf),Vinf)
    def par(s,t):return S.Matrix([-e*t*t-eta*s*s,2*t*t,2*s*t])
    for l in list(fa)+list(fb)+([T] if T>1 and not ordinary else []):
        for s in (0,1):
            if any(v%l for v in M*par(s,1)):
                add(s,1,l);break
        else:raise ValueError('bad projective chart')
    s,t=crc(ps),crc(qs);g=gcd(s,t);s//=g;t//=g
    q=par(s,t);d=reduce(gcd,map(int,q));assert d in (1,2)
    p=list(map(int,M*(q/d)))
    assert gcd(*p)==1 and Q(*p)==0
    unit_index=next(idx for idx,val in enumerate(target) if gcd(val,N)==1)
    scale=p[unit_index]*pow(target[unit_index],-1,N)%N
    assert gcd(scale,N)==1 and all((val-scale*target[idx])%N==0 for idx,val in enumerate(p))
    return scale,Vinf,(j%Vinf!=0 or z%Vinf!=0),p


def census():
    rows=[]
    for N,T,tau,X in [(45,1,1,1),(77,1,-1,1),(225,1,1,1),(45,17,1,1),(77,17,-1,1),(45,17,1,2),(77,1,-1,2),(225,1,1,19)]:
        fa,fb=fixtures(N,T,tau,X)
        for ordinary in (False,True):
            C=1 if ordinary else tau*N*T
            chart=make_chart(fa,fb,C,crc([(X,N),(1,T)]))
            cases=[(X,1,0)] if ordinary else [(X*v%N,v,w) for v in range(1,min(N,18)) for w in range(1,min(N,18)) if gcd(v*w,N)==1]
            inf={};triples=[];nilpotent=0
            for target in cases:
                scale,block,has_nilpotent,p=physical_lift(N,fa,fb,T,tau,ordinary,target,chart)
                inf[str(block)]=inf.get(str(block),0)+1
                nilpotent+=has_nilpotent
                triples.append(p)
            rows.append(dict(N=N,T=T,tau=tau,prescribed_root=X,ordinary=ordinary,A_factors=fa,B_factors=fb,
                 prescribed_triples=len(triples),infinity_blocks=inf,nonzero_nilpotents_on_infinity_block=nilpotent,first_target=cases[0],first_witness=triples[0],
                 maximum_component_bits=max(abs(x).bit_length() for p in triples for x in p)))
    return dict(implementation='Exact HNF basis and two full-power parameter charts. PARI qfsolve used only on computed integral Gram of determinant ±1.',rows=rows)

if __name__=='__main__':
    print(json.dumps(census(),indent=2))
