"""Two-step marked Richelot degeneration on y^2=x(x-1)(x-2)(x-4)(x-7)(x-z)."""
import argparse
import hashlib
import itertools
import json
import math
import time
from pathlib import Path

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_poly_ctx, fmpz_poly

HERE = Path(__file__).resolve().parent
PANELS = {
    "known": HERE.parents[1] / "cubic-reproducibility-audit/known-rsa/N.tsv",
    "hard": HERE / "user-rsa-28-decimals.tsv",
    "matched": HERE / "elliptic-large-balanced.tsv",
    "ladder": HERE / "tensor-power-rank-repeat.tsv",
}
FIXED = (0, 1, 2, 4, 7)


def matchings(points):
    if not points:
        yield ()
        return
    for j in range(1, len(points)):
        for rest in matchings(points[1:j] + points[j + 1:]):
            yield ((points[0], points[j]),) + rest


PARTITIONS = tuple(matchings(tuple(range(6))))


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def bracket(g, h):
    a, b, c = g
    d, e, f = h
    return a*e-b*d, 2*(a*f-c*d), b*f-c*e


def radical_product(x, y, masks):
    # Coordinates are coefficients of squarefree radical monomials in binary order.
    out = [0] * len(x)
    for i, a in enumerate(x):
        if a != 0:
            for j, b in enumerate(y):
                if b != 0:
                    out[i ^ j] += a*b*masks[i & j]
    return out


def norm_radicals(x, ds, masks):
    for u in reversed(range(len(ds))):
        half = 1 << u
        a, b = x[:half], x[half:]
        aa = radical_product(a, a, masks)
        bb = radical_product(b, b, masks)
        x = [v-ds[u]*w for v, w in zip(aa, bb)]
    return x[0]


def moving_sections(points, partition):
    quad = [(1, -points[i]-points[j], points[i]*points[j]) for i, j in partition]
    first = determinant(quad)
    dual = [bracket(quad[(i+1)%3], quad[(i+2)%3]) for i in range(3)]
    assert determinant(dual) == 2*first**2
    lead = [q[0] for q in dual]
    guard = math.prod(lead)
    centers, ds = [], []
    for i, (a, b, c) in enumerate(dual):
        scale = lead[(i+1)%3]*lead[(i+2)%3]
        centers.append(-b*scale)
        ds.append((b*b-4*a*c)*scale**2)
    # Galois norm for the two outgoing partitions preserving dual pair i.
    single = []
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        u = (centers[k]-centers[i])**2-ds[i]-ds[k]
        v = (centers[j]-centers[i])**2-ds[i]-ds[j]
        single.append(ds[j]*u*u-ds[k]*v*v)
    # Remaining eight partitions form the sign orbit of (a+,b+),(b-,c+),(c-,a-).
    masks = [math.prod(d for i, d in enumerate(ds) if (mask>>i)&1) for mask in range(8)]
    roots = {}
    for i in range(3):
        for sign in (1, -1):
            r = [0]*8
            r[0], r[1<<i] = centers[i], sign
            roots[i,sign] = r
    edges = [((0,1),(1,1)),((1,-1),(2,1)),((2,-1),(0,-1))]
    sums, prods = [], []
    for v, w in edges:
        a, b = roots[v], roots[w]
        sums.append([u+t for u,t in zip(a,b)])
        prods.append(radical_product(a, b, masks))
    def subtract(a,b):
        return [u-v for u,v in zip(a,b)]
    left = radical_product(subtract(sums[1],sums[0]), subtract(prods[2],prods[0]), masks)
    right = radical_product(subtract(sums[2],sums[0]), subtract(prods[1],prods[0]), masks)
    return first, guard, single + [norm_radicals(subtract(left,right),ds,masks)]


def trial_point(n, trial):
    bits = n.bit_length()
    for retry in itertools.count():
        key = f"richelot-walk-2026-12-16-v1|{n}|{trial}|{retry}".encode()
        z = int.from_bytes(hashlib.shake_256(key).digest((bits+7)//8),"big") % (1<<bits)
        if z < n:
            return z


def poly_table():
    z = fmpz_poly([0,1])
    points = [fmpz_poly([i]) for i in FIXED] + [z]
    return [moving_sections(points, pi) for pi in PARTITIONS]


def asints(poly):
    return [int(a) for a in poly.coeffs()]


def factor_record(g, n, stage, trial, z, k):
    assert 1 < g < n and n % g == 0
    return {"stage":stage, "trial":trial, "z":str(z), "partition":k, "divisor":str(g)}


def run_input(n, polydata, trials):
    counts = {k:0 for k in ("smooth_guard","chart_guard","first","second","first_n","second_n")}
    hits = []
    start = time.process_time()
    ring = fmpz_mod_ctx(n)
    common = fmpz_mod_poly_ctx(n)
    cache = {}
    def convert(poly):
        key = tuple(asints(poly))
        if key not in cache:
            cache[key] = common(list(key))
        return cache[key]
    table = [(convert(a),convert(b),[convert(p) for p in s]) for a,b,s in polydata]
    for trial in range(trials):
        z = trial_point(n,trial)
        smooth = math.gcd(2*math.prod(z-i for i in FIXED)*math.prod(a-b for a,b in itertools.combinations(FIXED,2)),n)
        if smooth != 1:
            counts["smooth_guard"] += 1
            if smooth != n:
                hits.append(factor_record(smooth,n,"smooth_guard",trial,z,None))
            continue
        points = [ring(i) for i in FIXED]+[ring(z)]
        for k, (a,b,s) in enumerate(table):
            first,guard,sects = moving_sections(points,PARTITIONS[k])
            raw = [first,guard]+sects
            direct = [poly(ring(z)) for poly in [a,b]+s]
            assert all(v == w for v,w in zip(raw,direct))
            g = math.gcd(int(first),n)
            if g != 1:
                counts["first" if g<n else "first_n"] += 1
                if g<n:
                    hits.append(factor_record(g,n,"first",trial,z,k))
                continue
            g = math.gcd(int(guard),n)
            if g != 1:
                counts["chart_guard"] += 1
                if g<n:
                    hits.append(factor_record(g,n,"chart_guard",trial,z,k))
                continue
            for j,v in enumerate(sects):
                g=math.gcd(int(v),n)
                if g != 1:
                    counts["second" if g<n else "second_n"]+=1
                    if g<n:
                        hits.append(factor_record(g,n,f"second_{j}",trial,z,k))
    return {"bits":n.bit_length(),"cpu_seconds":round(time.process_time()-start,4),"counts":counts,"hits":hits}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',choices=list(PANELS)+['polys'])
    ap.add_argument('--trials',type=int,default=64)
    ap.add_argument('--limit',type=int)
    args=ap.parse_args()
    data=poly_table()
    if args.panel=='polys':
        for i,(p,g,fs) in enumerate(data):
            print(i,p,[[f.degree() for f,e in v.factor()[1]] for v in fs])
        return
    rows=[s.split()[:2] for s in PANELS[args.panel].read_text().splitlines() if s.strip()]
    output={"panel":args.panel,"trials":args.trials,"inputs":{}}
    for label,nn in rows[:args.limit]:
        output["inputs"][label]=run_input(int(nn),data,args.trials)
    (HERE/f'genus-two-richelot-{args.panel}.json').write_text(json.dumps(output,indent=1)+'\n')


if __name__=='__main__':
    main()

