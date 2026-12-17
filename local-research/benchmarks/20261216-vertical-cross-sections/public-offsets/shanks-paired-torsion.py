"""Input-only test of a powered graph on linked elliptic two-torsion fibres."""
from hashlib import sha256, shake_256
from math import gcd
from pathlib import Path
from time import process_time, time
import argparse
import json

from flint import fmpz_mod_poly_ctx


BASE = Path(__file__).resolve().parent
STEM = "shanks-paired-torsion"
SOURCE = BASE / "cm-five-vertical-manifest.json"
MODES = ("linked", "rotate", "swap", "one_u", "one_v")


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def draw(n, name):
    msg = f"paired-shanks-cayley-v1/{n}/{name}".encode("ascii")
    width = (n.bit_length() + 7) // 8 + 16
    return int.from_bytes(shake_256(msg).digest(width), "big") % n


def trilinear_norm(a, x, modulus, n):
    b = a*x % modulus
    c = b*x % modulus
    a0,a1,a2 = (int(a[i]) for i in range(3))
    b0,b1,b2 = (int(b[i]) for i in range(3))
    c0,c1,c2 = (int(c[i]) for i in range(3))
    return (a0*(b1*c2-c1*b2)-b0*(a1*c2-c1*a2)+c0*(a1*b2-b1*a2)) % n


def prepare(n):
    ctx = fmpz_mod_poly_ctx(n)
    x = ctx.gen()
    t = draw(n, "curve")
    f = x**3 - t*x*x - (t+3)*x - 1
    sigma = (t+2) + t*x - x*x
    sigma2 = sigma*sigma % f
    assert (sigma*sigma2-t*sigma2-(t+3)*sigma-1) % f == ctx.zero()

    def evaluate(poly, position):
        return int(poly[0]) + int(poly[1])*position + int(poly[2])*(position*position % f)

    assert evaluate(evaluate(sigma, sigma) % f,sigma) % f == x
    guards = {}
    lanes = {}
    def norm(z):
        return trilinear_norm(z, x, f, n)

    def f_at(z):
        return ((z-t)*z*z-(t+3)*z-1) % n

    def inv_diff(z):
        return ((x*x + (z-t)*x + z*z-t*z-(t+3)) * pow(f_at(z),-1,n)) % f

    for key,z in (("discriminant",t*t+3*t+9),("squaring",t*t+3*t+1)):
        guards[key]=str(gcd(z,n))
    if all(int(a)==1 for a in guards.values()):
        for i in range(2):
            c = draw(n, f"origin-{i}")
            checks = [c,f_at(c),f_at(-c),norm(c*c+x*x)]
            factors = [gcd(z,n) for z in checks]
            guards[f"origin-{i}"] = list(map(str,factors))
            if any(v!=1 for v in factors):
                continue
            u = ((c+x)*inv_diff(c)) % f
            inverse = ((x-c)*inv_diff(-c)) % f
            assert u*inverse % f == ctx.one()
            v = (u+inverse)*pow(2,-1,n) % f
            assert (v*(c*c-x*x)-(c*c+x*x)) % f == ctx.zero()
            lanes[i]=(u,v)

    return (f,x,sigma,sigma2,guards,lanes)


def solve(n):
    t0=process_time()
    f,x,sigma,sigma2,guards,lanes = prepare(n)
    setup_time = process_time()-t0
    output=[]
    phases={}
    for i,(u,v) in lanes.items():
        phases[i]=(u,v)
    multiply=process_time()
    for level in (1,2):
        powers={i:(pow(u,n,f),pow(v,n,f)) for i,(u,v) in phases.items()}
        phases = powers
        for delta in (0,2):
            for i,(u0,v0) in powers.items():
                u1,v1 = lanes[i]
                u,v=(u0,v0) if not delta else (u0*u1*u1%f,v0*v1*v1%f)
                vv=(int(v[0])+int(v[1])*sigma+int(v[2])*sigma2) % f
                def graph(y):
                    return (2*u*y-u*u-1) % f
                polys={"linked":graph(v), "rotate":graph(vv),"one_u":(u-1)%f,"one_v":(v-1)%f}
                if 1-i in powers:
                    cross = powers[1-i][1]
                    if delta:
                        w=lanes[1-i][1]
                        cross=cross*w*w%f
                    polys["swap"]=graph(cross)
                for mode,p in polys.items():
                    norm=trilinear_norm(p,x,f,n)
                    g=gcd(n,norm)
                    content=gcd(n,*(int(p[j]) for j in range(3)))
                    assert g%content==0
                    output.append([level,delta,i,mode,str(g),str(content)])
    return dict(n=str(n),guards=guards,lanes=len(lanes),tests=output,
                cpu_setup=setup_time,cpu_propagate=process_time()-multiply)


def freeze():
    path=BASE / f"{STEM}-freeze.json"
    smallprimes=[p for p in range(11,98) if all(p%z for z in range(2,1+int(p**.5)))]
    rows=[["prime_sanity",str(p),str(p)] for p in (101,103,107,109,113,127,131,137)]
    rows.extend([["exhaustive",f"{p}x{q}",str(p*q)] for i,p in enumerate(smallprimes) for q in smallprimes[i+1:]])
    official=json.loads(SOURCE.read_bytes())["rows"]
    rows.extend([r for r in official if r[0] in ("sanity","small","solved","hard","matched")])
    pins={p.name:digest(p) for p in [Path(__file__).resolve(),BASE/f"{STEM}-protocol.md",SOURCE]}
    blob=json.dumps(dict(sha256=pins,rows=rows),indent=2)+"\n"
    if path.exists():
        assert path.read_text()==blob
    else:
        path.write_text(blob)
    return path


def run():
    path=BASE/f"{STEM}-freeze.json"
    state=json.loads(path.read_bytes())
    assert all(digest(BASE/name)==h for name,h in state["sha256"].items())
    out=BASE/f"{STEM}-rows.jsonl"
    start=time()
    with out.open("x") as records:
        for family,label,n in state["rows"]:
            row=solve(int(n))
            print(json.dumps(dict(family=family,label=label,**row),separators=(",",":")),file=records,flush=True)
    return time()-start


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["freeze","run"])
    options=parser.parse_args()
    print(freeze() if options.mode=="freeze" else run())

