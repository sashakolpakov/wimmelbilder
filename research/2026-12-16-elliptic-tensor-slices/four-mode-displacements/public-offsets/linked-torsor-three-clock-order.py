"""Certificate for the left doubled point on preassigned tasks 0, 28 and 56."""
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from runpy import run_path
from time import perf_counter, process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
RUN = HERE / "linked-torsor-ten-hour"
W = 4096
PRINTED = {
    0: "ea9072a9e8651f6f3d5500bb83b8cfd855e1ccce30ab2aa2c2e3b8e31db487a9",
    28: "6e3dc1c7c745a553d9d386ee22fbc1aaed09a616c9481b5b59c15cca28e55312",
    56: "63ae80b04a1841d05151ba5bea4134435b97c4114f0ce90db5d54b2bf9ca5392",
}


def roots(ctx_poly, xs):
    nodes = [ctx_poly([-x, 1]) for x in xs]
    while len(nodes) > 1:
        nodes = [nodes[i]*nodes[i+1] for i in range(0, len(nodes)-1, 2)] + (nodes[-1:] if len(nodes)%2 else [])
    return nodes[0]


def product(r, babies, giants):
    polynomial = roots(fmpz_mod_poly_ctx(r), babies)
    values = list(map(int, polynomial.multipoint_evaluate(giants)))
    result = fmpz(1)
    for val in values:
        result = result*val % r
    return int(result), values


def trial(manifest, lib, task):
    cpu, wall = process_time(), perf_counter()
    family,label,decimal = manifest["rows"][task % 28]
    assert (family, label) == ("matched","matched-hard-0")
    n = int(decimal)
    seed = manifest["seed_prefix"]+str(task)
    bound = manifest["B1_cycle"][task//28]
    e = 2**16 * math.lcm(*range(1,bound+1,2))
    record = dict(task=task, n=decimal, bits=n.bit_length(), seed=seed, B1=bound,
                  guards=[], hits=[], strict_order_lower_bound=None)
    setup, chart = lib["SELF"]["origins"](n,seed)
    def hit(g, **details):
        if 1 < g < n:
            c, rem = divmod(n,g)
            assert rem == 0 and c*g == n
            record["hits"].append(dict(factor=str(g),cofactor=str(c),**details))
    for g in setup:
        if g!=1:
            record["guards"].append(["origin",None,"setup",str(g)])
            hit(int(g),kind="origin")
    if chart:
        a,c,P,lam,Q,_ = chart
        fingerprint = hashlib.sha256(f"{a}|{c}|{P}|{lam}|{Q}".encode()).hexdigest()
        assert fingerprint == PRINTED[task]
        record["curve_sha256"] = fingerprint
        r = fmpz(n)
        def mult(pt):
            return lib["J"]["multiplier"](r, fmpz(a), fmpz(c), *map(fmpz,pt))[0]
        def regular(pts, stage):
            return lib["regular"](n,pts,stage,record["guards"])
        R = regular([mult(P)(e)],"R")[0]
        S = regular([mult(R)(2)],"2R")[0] if R else None
        if S:
            at = mult(S)
            babies = regular([at(j) for j in range(1,W)],"baby")
            stride = regular([at(W)],"stride")[0]
            if stride:
                giant = mult(stride)
                giants = regular([giant(j) for j in range(1,W+1)],"giant")
                record["table_wall_s"] = perf_counter()-wall
                record["table_cpu_s"] = process_time()-cpu
                lc = [(i,v[0]) for i,v in enumerate(babies,1) if v]
                rc = [(j,v[0]) for j,v in enumerate(giants,1) if v]
                if lc and rc:
                    value, rows = product(r,[v for _,v in lc],[v for _,v in rc])
                    g = math.gcd(value,n)
                    record.update(babies=len(lc),giants=len(rc),cells=len(lc)*len(rc),
                                  product_residue=str(value),product_gcd=str(g),whole_cells=[])
                    if g!=1:
                        hit(g,kind="aggregate")
                        for (j,x),row in zip(rc,rows,strict=True):
                            if math.gcd(row,n)!=1:
                                for i,y in lc:
                                    cell = math.gcd(x-y,n)
                                    if cell==n:
                                        record["whole_cells"].append([i,j])
                                    hit(cell,kind="cell",baby=i,giant=j)
                    if not record["guards"] and g==1:
                        assert len(lc)==W-1 and len(rc)==W
                        record["strict_order_lower_bound"] = W**2
        for stage,k,kind,value in record["guards"]:
            if stage!="origin":
                hit(int(value),kind="chart",stage=stage,index=k,coordinate=kind)
    record.update(discovery_cpu_s=process_time()-cpu, discovery_wall_s=perf_counter()-wall)
    return record,chart,e


def verify_affine(row,chart,e,affine):
    cpu,wall = process_time(),perf_counter()
    a,c,P,_,_,_ = chart
    n = fmpz(row["n"])
    a,c,P = fmpz(a),fmpz(c),tuple(map(fmpz,P))
    S = affine["mul"](P,2*e,a,c,n)
    def line(step_point, count):
        current = None
        xs = []
        for _ in range(count):
            current = affine["add"](current,step_point,a,c,n)
            x,y = current
            assert y*y % n == x*(x*x+a*x+c)%n and math.gcd(int(x*y),int(n))==1
            xs.append(int(x))
        return xs,current
    babies,_ = line(S,W-1)
    stride = affine["mul"](S,W,a,c,n)
    giants,_ = line(stride,W)
    # Reversing which table supplies the roots reverses every difference.
    res,_ = product(n,giants,babies)
    assert (W*(W-1))%2 == 0 and str(res) == row["product_residue"]
    return dict(reversed_product_matches=True, affine_babies=len(babies),affine_giants=len(giants),
                cpu_s=process_time()-cpu,wall_s=perf_counter()-wall)


def main():
    start = datetime.now(timezone.utc).isoformat()
    manifest = json.loads((RUN/"freeze.json").read_bytes())
    for filename, h in manifest["source_sha256"].items():
        assert hashlib.sha256((RUN/"src"/filename).read_bytes()).hexdigest()==h
    ctx.threads = 1
    lib = run_path(str(RUN/"src"/"torsor-even-linked.py"))
    affine = run_path(str(RUN/"src"/"torsor-tensor-bilinear-native-grade.py"))
    results = []
    for task in PRINTED:
        row,chart,e = trial(manifest,lib,task)
        if row["hits"]:
            repeat,_,_ = trial(manifest,lib,task)
            assert row["hits"] == repeat["hits"]
            row["divisibility_replay"] = True
        elif row["strict_order_lower_bound"]:
            row["verification"] = verify_affine(row,chart,e,affine)
        results.append(row)
        print(f"verified task {task}",file=__import__("sys").stderr,flush=True)
    print(json.dumps(dict(started_utc=start,finished_utc=datetime.now(timezone.utc).isoformat(),
                          code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                          freeze_sha256=hashlib.sha256((RUN/"freeze.json").read_bytes()).hexdigest(),
                          tested_point="S=2R=[2e]P", width=W, flint_threads=ctx.threads,
                          product="product of x([4096*j]S) - x([i]S); i=1..4095, j=1..4096",
                          proof="For 1<=d<=4096^2 write d=4096*j+i, 0<=i<4096. If dS=0 locally, j=0 gives a baby infinity or i=0 gives a giant infinity. With i,j positive, the baby and giant have equal abscissas. Regular charts and a unit product exclude all three cases at either prime.",
                          rows=results),indent=2))


if __name__=="__main__":
    main()
