"""Build one deliberately planted vertical five-kernel cross-center control."""
from collections import Counter
from hashlib import sha256, shake_256
from itertools import combinations
import json
from math import gcd, prod
from pathlib import Path
from runpy import run_path
import shutil
import subprocess
import sys
import tempfile
from time import process_time
from flint import fmpz
from sympy import integer_nthroot, nextprime, primerange

ROOT = Path(__file__).resolve().parent
STEM = "cm-five-cross-resultant"
SOLVER = ROOT / "cm-five-vertical-sections.py"
search = run_path(str(SOLVER))["search"]
SMALL = prod(primerange(2, 100001))
KS = list(primerange(3, 252))
CENTERS = range(1, 9)


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+5*b*d, a*d+b*c


def minus(x, y):
    return x[0]-y[0], x[1]-y[1]


def scaled(t, x):
    return t*x[0], t*x[1]


def bar(x):
    return x[0], -x[1]


def norm(x):
    return mul(x, bar(x))[0]


def center_data(c):
    den = c**4 - 20*c*c - 80
    ptr = 2*(c**4+80), 24*c*c
    traces = [(2, 0), ptr]
    for j in range(2, 252):
        traces.append(minus(mul(ptr, traces[-1]), scaled(den**2, traces[-2])))
    return den, traces


def resultant(k, c, d, tables):
    dc, tc = tables[c]
    dd, td = tables[d]
    first = minus(scaled(dd, tc[1]), scaled(dc, bar(td[1])))
    diff = minus(scaled(dd**k, tc[k]), scaled(dc**k, bar(td[k])))
    a, b = mul(diff, bar(first))
    den = norm(first)
    assert den and a % den == b % den == 0
    a, b = a//den, b//den
    content = gcd(a, b)
    assert content and norm((a, b))*den == norm(diff)
    return content, abs(norm((a//content, b//content))), abs(dc*dd*k*den), norm(diff).bit_length()


def strip(n, pool):
    while (s := gcd(n, pool)) > 1:
        n //= s
    return n


def prime_candidates(raw, remove):
    v = strip(strip(raw, remove), SMALL)
    if v > 1 and fmpz(v).is_perfect_power():
        for a in primerange(2, v.bit_length()+1):
            g, exact = integer_nthroot(v, a)
            if exact:
                yield from prime_candidates(int(g), 1)
                return
        raise AssertionError("missing exact integer root")
    yield v


def observations(n, sol, scale, name):
    entries = sol["traces"][str(scale)][name]
    one, same, cross = [], [], []
    for cs, (aa, bb) in entries.items():
        c = int(cs)
        for target in (-2, 2):
            if ((aa-target)**2-5*bb**2) % n == 0:
                one.append([c, target])
        if (20*bb**2) % n == 0:
            same.append(c)
        for ds, (ar, br) in entries.items():
            if int(ds) > c and ((aa-ar)**2-5*(bb+br)**2) % n == 0:
                cross.append([c, int(ds)])
    return dict(setup_cleared=len(entries)==8, single=one, same_center=same, cross=cross)


def native_clean(p, k, c, d):
    obs = observations(p, search(p), 1, "smooth")
    return obs["setup_cleared"] and not obs["single"] and not obs["same_center"] and [c,d] in obs["cross"]


def gp_prime(p):
    result = subprocess.run(["gp", "-q", "-f"], input=f"print(isprime({p}))\n",
                            text=True, capture_output=True, check=True)
    assert result.stdout.strip()=="1", result.stdout
    return True


def cofactor(p, k, c, d):
    bits = p.bit_length()
    original = json.loads((ROOT/"cm-five-vertical-manifest.json").read_text())["rows"]
    for counter in range(1000):
        seed = f"cm-five-cross-resultant/{p}/{k}/{c}/{d}/{counter}".encode("ascii")
        random = int.from_bytes(shake_256(seed).digest((bits+7)//8), "big") % (1 << (bits-1))
        q = int(nextprime((1 << (bits-1)) + random))
        if q.bit_length()!=bits or q==p or any(int(row[2])%q==0 for row in original):
            continue
        obs = observations(q, search(q), 1, "smooth")
        if obs["setup_cleared"] and [c,d] not in obs["cross"]:
            return q, counter
    raise RuntimeError("no cofactor")


def isolated_solver(n):
    profile = '(version 1)(allow default)(deny network*)(deny file-read* (subpath "/Users/sasha/rumor"))(deny file-write*)'
    with tempfile.TemporaryDirectory(prefix="vertical-control-") as tmp:
        target = Path(tmp)/"run.py"
        shutil.copyfile(SOLVER, target)
        result = subprocess.run(["/usr/bin/sandbox-exec","-p",profile,sys.executable,
                                 "-IB",str(target),str(n)],text=True,capture_output=True,
                                check=True,cwd=tmp,env={"PATH":"/usr/bin:/bin","LC_ALL":"C"})
    return json.loads(result.stdout), profile


def find():
    start = process_time()
    tables = {c: center_data(c) for c in CENTERS}
    counts = Counter()
    max_bits = 0
    cheap = []
    unresolved = []
    def checked(v, k, c, d, source):
        if not 40 <= v.bit_length() <= 2048:
            return None
        if not fmpz(v).is_probable_prime():
            return None
        counts["probable_primes"] += 1
        if not native_clean(v, k, c, d):
            counts["native_exclusions"] += 1
            return None
        row = (v,k,c,d,source)
        if v.bit_length() >= 464:
            return row
        cheap.append(row)
        return None
    def result(row):
        return row, dict(counts), max_bits, process_time()-start
    for k in KS:
        for c, d in combinations(CENTERS, 2):
            content, primitive, remove, bits = resultant(k,c,d,tables)
            counts["resultants"] += 1
            max_bits = max(max_bits, bits)
            for kind, v0 in (("content",content),("primitive norm",primitive)):
                for v in prime_candidates(v0,remove):
                    if row := checked(v,k,c,d,kind):
                        return result(row)
                    if 40 <= v.bit_length() <= 3072 and not fmpz(v).is_probable_prime():
                        unresolved.append((v,k,c,d,kind))
    from sympy.ntheory import pollard_pm1
    from sympy.ntheory.ecm import _ecm_one_factor
    second = process_time()
    for v,k,c,d,kind in unresolved:
        if process_time()-second>=120:
            break
        counts["stage_2_rows"] += 1
        parts=[v]
        for base in (2,3):
            factor = pollard_pm1(v,B=20000,a=base,retries=0)
            if factor:
                parts.extend((int(factor),v//int(factor)))
                break
        if len(parts)==1 and process_time()-second<120:
            factor = _ecm_one_factor(v, 2000, 20000, 20, seed=17)
            if factor not in (None, 1, v):
                parts.extend((int(factor),v//int(factor)))
        for comp in parts[1:]:
            for p in prime_candidates(comp,1):
                if row:=checked(p,k,c,d,kind+" second pass"):
                    return result(row)
    counts["stage_2_cpu_ms"]=int(1000*(process_time()-second))
    return result(max(cheap,default=None,key=lambda r:r[0]))


def main():
    row, counts, max_bits, seconds = find()
    out = dict(protocol_sha256=sha256((ROOT/(STEM+"-protocol.md")).read_bytes()).hexdigest(),
               solver_sha256=sha256(SOLVER.read_bytes()).hexdigest(),counts=counts,
               largest_resultant_bits=max_bits, cpu_search_seconds=seconds)
    if row:
        p,k,c,d,source = row
        assert gp_prime(p)
        q,counter = cofactor(p,k,c,d)
        assert gp_prime(q)
        n=p*q
        control,profile = isolated_solver(n)
        assert all(1<int(h["factor"])<n and n%int(h["factor"])==0 for h in control["hits"])
        assert any(h["factor"]==str(p) and h["scale"]==1 and h["clock"]=="smooth"
                   and h["stage"]=="two_traces" and (h["first"],h["second"])==(c,d) for h in control["hits"])
        natives = {}
        for key,prime in (("p",p),("q",q)):
            natives[key] = {f"{scale}/{name}":observations(prime,control,scale,name)
                            for scale in (1,3) for name in ("smooth","lifted")}
        raw = resultant(k,c,d,{v:center_data(v) for v in (c,d)})
        assert raw[0]*raw[1] % p==0 and gcd(raw[2],p)==1
        out.update(p=str(p),q=str(q),n=str(n),k=k,c=c,d=d,cofactor_counter=counter,
                   divisor_bits=p.bit_length(),product_bits=n.bit_length(),p_source=source,
                   gp_isprime=[1,1],target_resultant_bits=raw[-1],norm_content=str(raw[0]),
                   primitive_norm=str(raw[1]),local_grade=natives,child_profile=profile,blind_run=control)
    target=ROOT/(STEM+".json")
    target.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k in
                      {"counts","largest_resultant_bits","cpu_search_seconds","k","c","d","divisor_bits","product_bits","p_source"}}))


if __name__ == "__main__":
    main()
