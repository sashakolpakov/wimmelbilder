"""Check the left order threshold on both primes using the pinned task-0 decimal only."""
from hashlib import sha256
import json
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx


HERE = Path(__file__).resolve().parent
SEED = "matched-torsor-ten-hour-dec17-v1-0"
EXPECTED = "ea9072a9e8651f6f3d5500bb83b8cfd855e1ccce30ab2aa2c2e3b8e31db487a9"


def check():
    start = process_time()
    manifest = json.loads((HERE/"ordinary-critical-cross-slice-freeze.json").read_bytes())
    _,label,decimal = manifest["rows"][0]
    assert label=="matched-hard-0"
    n = int(decimal)
    model = run_path(str(HERE/"torsor-even-linked.py"))
    setup,chart = model["SELF"]["origins"](n,SEED)
    assert not setup and chart is not None
    a,c,P,lam,Q,z = chart
    assert sha256(f"{a}|{c}|{P}|{lam}|{Q}".encode()).hexdigest()==EXPECTED
    limit,ring = 554370, fmpz(n)
    w = isqrt(limit)+1
    multiplier = model["J"]["multiplier"]
    at = lambda pt: multiplier(ring,fmpz(a),fmpz(c),*map(fmpz,pt))[0]
    guards = []
    def normalize(points,tag):
        return model["regular"](n,points,tag,guards)
    e = (1<<16)*lcm(*range(1,256,2))
    startpoint = normalize([at(P)(e)],"start")[0]
    assert startpoint is not None
    multiples = at(startpoint)
    babies = normalize([multiples(i) for i in range(1,w)],"baby")
    stride = normalize([multiples(w)],"stride")[0]
    assert stride is not None
    giant = at(stride)
    giants = normalize([giant(j) for j in range(1,w+1)],"giant")
    assert not guards
    polynomial = model["BASE"]["root_product"](fmpz_mod_poly_ctx(n),[x for x,_ in babies])
    values = polynomial.multipoint_evaluate([x for x,_ in giants])
    product = fmpz(1)
    for v in values:
        product = product*int(v) % ring
    common = gcd(int(product),n)
    assert common == 1
    print(json.dumps(dict(label=label,modulus_bits=n.bit_length(),B1=255,seed=SEED,
                          curve_sha256=EXPECTED,babies=len(babies),giants=len(giants),
                          comparisons=len(babies)*len(giants),product_gcd=str(common),
                          chart_nonunits=len(guards),both_local_orders_strictly_above=limit,
                          cpu_seconds=round(process_time()-start,6)),indent=2))


if __name__=="__main__":
    check()
