"""Blind degree-seven sections and four elliptic controls in the original coefficient rings."""
import argparse,csv,itertools,json,time
from math import comb,gcd
from pathlib import Path
from hashlib import sha256,shake_256
from flint import nmod_poly

HERE=Path(__file__).resolve().parent
TPOW=((1,), (0,1), (0,0,1),(1,2,-1),(-1,-1,3))


class Algebra:
    def __init__(self,n,D,cubic,quad):
        self.n=n; self.D=D; self.cubic=cubic; self.quad=quad; self.t=3 if cubic else 1; self.s=2 if quad else 1
        self.dim=self.t*self.s
        self.monomials=[]
        for i,j in itertools.product(range(self.dim),repeat=2):
            s,tp=divmod(i,self.t); ss,tt=divmod(j,self.t)
            sc=D if s+ss==2 else 1
            self.monomials.append([(self.t*((s+ss)%2)+k,sc*r) for k,r in enumerate(TPOW[tp+tt]) if r])
    def elem(self,v=0):
        return [v]+[0]*(self.dim-1)
    def plus(self,a,b):
        return [(x+y)%self.n for x,y in zip(a,b)]
    def renorm(self,v):
        return [x%self.n for x in v]
    def scale(self,v,k):
        return self.renorm([k*z for z in v])
    def mult(self,a,b,limit=None):
        z=[None]*self.dim
        for pair,(aa,bb) in enumerate(itertools.product(a,b)):
            if not aa or not bb:continue
            h=aa*bb if limit is None else aa.mul_low(bb,limit)
            for k,c in self.monomials[pair]:
                v=h if c==1 else c*h
                z[k]=v if z[k] is None else z[k]+v
        if limit is None:return [0 if x is None else x%self.n for x in z]
        return [nmod_poly([],self.n) if x is None else x for x in z]
    def solve(self,q,g,c0,c1):
        width=2*g+2; c=self.elem(-c0)
        if self.quad:c[self.t]=-c1
        powers=[self.elem(1)]
        for j in range(width):powers.append(self.mult(powers[-1],c))
        shifted=[self.elem() for _ in range(width+1)]
        for j,w in enumerate(q):
            for k in range(width-j+1):
                shifted[k+j]=self.plus(shifted[k+j],self.scale(self.mult(w,powers[k]),comb(width-j,k)))
        n=self.n;P=[nmod_poly([w[i] for w in shifted],n) for i in range(self.dim)]
        F=[nmod_poly([x],n) for x in self.elem(1)]
        h=1; half=pow(2,-1,n)
        while h<g*n:
            h=min(2*h,g*n)
            z=self.mult(P,self.mult(F,F,h),h); corr=[3-z[0]]+[-v for v in z[1:]]
            F=[e*half for e in self.mult(F,corr,h)]
        return [[int(f[i*n-j]) for f in F] for i,j in itertools.product(range(1,g+1),repeat=2)]
    def conjugate(self,a,i):
        table=[[[1,0,0],[0,1,0],[0,0,1]],[[1,0,0],[-2,0,1],[3,-1,-1]],[[1,0,0],[1,-1,-1],[2,1,0]]][i]
        z=[]
        for u in range(self.s):
            z.extend(sum(a[3*u+k]*table[k][v] for k in range(3))%self.n for v in range(3))
        return z


def minors(A,m):
    all_by_order={}
    for k in (1,2,3):
        values=[]
        for ri,ci in itertools.product(itertools.combinations(range(3),k),repeat=2):
            v=A.elem()
            for perm in itertools.permutations(range(k)):
                sg=(-1)**sum(perm[s]>perm[t] for s in range(k) for t in range(s+1,k))
                term=A.elem(sg)
                for j in range(k):term=A.mult(term,m[3*ri[j]+ci[perm[j]]])
                v=A.plus(v,term)
            values.append(gcd(A.n,*v))
        all_by_order[str(k)]=dict(ideal=gcd(A.n,*values),single=values)
    return all_by_order


def arcs(n):
    def draw(tag):
        bits=n.bit_length()
        for j in range(10000):
            raw=shake_256(f'bielliptic-prescribed-row/v1/{n}/{tag}/{j}'.encode()).digest((bits+7)//8)
            val=int.from_bytes(raw,'big')%(1<<bits)
            if val<n:return val
    return [(0,0,0),(0,1,0)]+[tuple(draw(f'formal/arcs/{j}/{s}') for s in ('D','c0','c1')) for j in range(2)]


def row(n,D,c0,c1):
    A=Algebra(n,D,False,bool(c1)); B=Algebra(n,D,True,bool(c1))
    start=time.process_time()
    q=[A.elem(z) for z in (1,0,0,0,0,0,0,-1)]
    m=A.solve(q,3,c0,c1); out=dict(matrix=m,minor_orders=minors(A,m),row_ideals=[gcd(n,*sum(m[i:i+3],[])) for i in (0,3,6)])
    out['cpu']=time.process_time()-start
    start=time.process_time()
    v=A.solve([A.elem(z) for z in (1,-6,11,-6)],1,c0,c1)[0]
    fourth=dict(coefficient=v,gcd=gcd(n,*v),cpu=time.process_time()-start)
    start=time.process_time()
    # (1-5x+6x²)(1-tx+x²).
    q=[]
    for h,j in [(1,0),(-5,-1),(7,5),(-5,-6),(6,0)]:
        e=B.elem(h);e[1]=j;q.append(e)
    v=B.solve(q,1,c0,c1)[0]
    conjugates=[B.conjugate(v,j) for j in range(3)]
    norm=B.mult(B.mult(conjugates[0],conjugates[1]),conjugates[2])
    assert all(x==0 for i,x in enumerate(norm) if i%3)
    conjugate=dict(coefficients=conjugates,ideals=[gcd(n,*w) for w in conjugates],norm=norm[::3],norm_gcd=gcd(n,*norm),cpu=time.process_time()-start)
    return dict(D=D,c0=c0,c1=c1,diagonal=out,rational_source=fourth,conjugate_sources=conjugate)


if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--count',type=int,default=40);ap.add_argument('--out',default='tensor-four-cyclotomic-repeat.jsonl')
    args=ap.parse_args(); panel=HERE/'tensor-diagonal-cartier-repeat.tsv'; protocol=HERE/'tensor-four-cyclotomic-protocol.md'
    with (HERE/args.out).open('w') as dst:
        for name,nn in list(csv.reader(panel.open(),delimiter='\t'))[:args.count]:
            n=int(nn); tic=time.monotonic()
            data=[row(n,*t) for t in arcs(n)]
            lines=dict(name=name,n=n,setup_gcd=gcd(n,2*3*7*127*1093),arcs=data,wall=time.monotonic()-tic,protocol=sha256(protocol.read_bytes()).hexdigest(),panel=sha256(panel.read_bytes()).hexdigest())
            print(json.dumps(lines,separators=(',',':')),file=dst,flush=True)
