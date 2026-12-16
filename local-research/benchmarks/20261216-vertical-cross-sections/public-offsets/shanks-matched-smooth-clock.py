"""Matched only. Six registered origins; one common smooth exponent, two input-derived clocks."""
from hashlib import sha256,shake_256
from pathlib import Path
from math import lcm,gcd
from time import process_time,time
import json,sys
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
TAG="shanks-matched-smooth-clock"
M=HERE/"cm-five-vertical-manifest.json"
L=lcm(*range(1,257))
def draw(n,key):
    b=f"paired-shanks-cayley-v1/{n}/{key}".encode()
    return int.from_bytes(shake_256(b).digest((n.bit_length()+7)//8+16),"big")%n
def norm(poly,x,f,n):
    col=[poly,poly*x%f,poly*x*x%f]
    a,b,c=([int(y[k]) for k in range(3)] for y in col)
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]))%n
def solve(n):
    tic=process_time();ring=fmpz_mod_poly_ctx(n);x=ring.gen();t=draw(n,"curve");f=x**3-t*x*x-(t+3)*x-1
    guards=[gcd(t*t+3*t+9,n),gcd(t*t+3*t+1,n)];records=[]
    def val(z):return ((z-t)*z*z-(t+3)*z-1)%n
    def inv(z):return ((x*x+(z-t)*x+z*z-t*z-(t+3))*pow(val(z),-1,n))%f
    def clocks(w):
        # Power exponents differ by 2L-2; both stay positive.
        base=pow(w,(n-1)*L+1,f)
        return base,base*pow(w,2*L-2,f)%f
    if guards==[1,1]:
        for i in range(6):
            c=draw(n,f"origin-{i}")
            gate=[gcd(z,n) for z in (c,val(c),val(-c),norm(c*c+x*x,x,f,n))]
            guards+=gate
            if gate!=[1]*4:continue
            u=(c+x)*inv(c)%f; ui=(x-c)*inv(-c)%f;v=(u+ui)*pow(2,-1,n)%f
            assert (u*u+1-2*u*v)%f==ring.zero()
            for j,(a,b) in enumerate(zip(clocks(u),clocks(v))):
                A=2*a*b%f;B=(a*a+1)%f
                det=(int(B[1])*int(A[2])-int(B[2])*int(A[1]))%n
                g=gcd(n,det);assert n%g==0
                records.append([i,j,str(det),str(g)])
    return dict(n=str(n),guards=list(map(str,guards)),records=records,cpu_s=process_time()-tic)
def main():
    frozen=HERE/f"{TAG}-freeze.json"
    if sys.argv[1]=="freeze":
        rows=[(l,n) for k,l,n in json.loads(M.read_bytes())["rows"] if k=="matched"]
        assert len(rows)==28 and len({n for l,n in rows})==28
        with frozen.open("x") as out:
            json.dump(dict(source=sha256(Path(__file__).read_bytes()).hexdigest(),origins=6,L=256,
                           clocks=["(n-1)L+1","(n+1)L-1"],rows=rows),out,indent=2);out.write("\n")
        return
    z=json.loads(frozen.read_bytes());assert z["source"]==sha256(Path(__file__).read_bytes()).hexdigest()
    tic=time()
    with (HERE/f"{TAG}-rows.jsonl").open("x") as out:
        for name,nn in z["rows"]:
            r=solve(int(nn));print(json.dumps(dict(label=name,**r),separators=(",",":")),file=out,flush=True)
            for g in list(map(int,r["guards"]))+[int(v[3]) for v in r["records"]]:
                if 1<g<int(nn): print("proper divisor",name,nn,g,flush=True)
    print("seconds",time()-tic,flush=True)
if __name__=="__main__":main()

