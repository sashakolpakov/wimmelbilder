"""Regrade the sealed regular panel by affine addition and all literal pair products."""
import hashlib
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time, perf_counter

from flint import fmpz, ctx

HERE = Path(__file__).resolve().parent
SRC = HERE / "linked-torsor-ten-hour" / "src"
GRADE = run_path(str(SRC / "torsor-tensor-bilinear-native-grade.py"))
COMP = run_path(str(SRC / "torsor-linked-twist-self-bsgs.py"))


def table(a, c, P, at, e, n):
    r = fmpz(n)
    a, c = fmpz(a), fmpz(c)
    pt = GRADE["mul"](tuple(map(fmpz,P)), e, a, c, r)
    assert pt is not None
    jump = GRADE["add"](pt, pt, a, c, r)
    xs = {}
    for j in range(1, max(at)+1, 2):
        if j in at:
            x, y = pt
            assert gcd(int(x*y), n) == 1 and (y*y-x*(x*x+a*x+c)) % r == 0
            xs[j] = x
        if j < max(at):
            pt = GRADE["add"](pt, jump, a, c, r)
    return xs


def main():
    ctx.threads = 1
    receipt = HERE / "linked-torsor-prime-menu-pilot.json"
    saved = json.loads(receipt.read_bytes())
    plan = json.loads((HERE/"linked-torsor-prime-menu-pilot-freeze.json").read_bytes())["protocol"]
    menus = plan["right_multipliers"]
    clock = int(plan["clock"])
    wall, cpu = perf_counter(), process_time()
    matched = checked = 0
    for row in saved["rows"]:
        n = int(row["n"])
        r = fmpz(n)
        setup, (a,c,P,lam,Q,_) = COMP["origins"](n,row["seed"])
        assert not setup and str(lam) == row["lambda_unit"]
        left = table(a, c, P, set(plan["left_multipliers"]), clock, n)
        right = table(lam*a%n, lam*lam*c%n, Q, set(menus["prime"]+menus["odd"]), clock, n)
        for name, rr in menus.items():
            product = fmpz(1)
            for j in rr:
                y = right[j]*pow(lam,-1,n)%r
                for x in left.values():
                    product = product*(y-x)%r
            check = row["menus"][name]
            assert str(product)==check["product_residue"] and str(gcd(int(product),n))==check["product_gcd"]
            count=len(left)*len(rr)
            assert count==check["live_cells"]==16384
            checked += count
            matched += 1
    assert matched == 56 and checked == 917504
    print(json.dumps(dict(sealed_receipt_sha256=hashlib.sha256(receipt.read_bytes()).hexdigest(),
                          script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                          method="Regenerate same origin from n and seed. Contract both curves by affine binary scalar multiplication, walk odd multiples by affine addition. Check curve and unit coordinates, then multiply every right-minus-left difference individually before testing the full residue and gcd.",
                          matching_products=matched, individual_cells=checked,
                          wall_s=perf_counter()-wall,cpu_s=process_time()-cpu),indent=2))


if __name__=="__main__":
    main()
