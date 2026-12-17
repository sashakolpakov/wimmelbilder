"""Post-seal size of the best powered elliptic group available among nine CM fields."""

import json
import subprocess
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
DISCRIMINANTS = (-3, -4, -7, -8, -11, -19, -43, -67, -163)


def native_orders(primes):
    queries = []
    for prime in primes:
        for disc in DISCRIMINANTS:
            if pow(disc % prime, (prime-1)//2, prime) == 1:
                b = disc % 2
                c = (b*b-disc)//4
                queries.append((prime, disc, b, c))
    code = "\n".join(f"print(qfbsolve(Qfb(1,{b},{c}),{prime}));" for prime, _, b, c in queries)
    process = subprocess.run(["gp", "-q", "-f"], input=code+"\n", text=True, capture_output=True, check=True)
    assert not process.stderr, process.stderr
    lines = process.stdout.splitlines()
    assert len(lines) == len(queries)
    # Always grant trace zero, including when maximizing over all fields.
    orders = {prime: {prime+1} for prime in primes}
    for (prime, disc, b, c), line in zip(queries, lines):
        x, y = json.loads(line)
        assert x*x+b*x*y+c*y*y == prime
        trace = 2*x+b*y
        traces = {trace}
        if disc == -4:
            traces.add(2*y)
        elif disc == -3:
            traces.update(((trace+3*y)//2, (trace-3*y)//2))
        for t in traces:
            orders[prime].update((prime+1+t, prime+1-t))
    return orders


def main():
    inputs = [r for r in json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text()) if r["cohort"]=="solved"]
    sealed = [json.loads(s) for s in (HERE/"signed-torsion-26/solved-26-replay.jsonl").read_text().splitlines()]
    assert [r["n"] for r in inputs] == [r["n"] for r in sealed]
    keys = json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    pairs = [tuple(sorted(map(int, keys[r["n"]]))) for r in inputs]
    orders = native_orders(sorted({p for pair in pairs for p in pair}))
    smooth = lcm(*range(1,4097))
    H = 2**25
    total = Fraction(0)
    rows = []
    for (p, q), row in zip(pairs, inputs):
        n = int(row["n"])
        assert n == p*q
        exponent = ((n*n-1)*smooth) << (n.bit_length()+1)
        best = []
        for prime in (p,q):
            image_and_order = []
            for order in orders[prime]:
                lower = order // gcd(order, exponent*gcd(exponent,prime-1))
                image_and_order.append((lower,order))
            best.append(min(image_and_order))
        upper = min(1,H*(Fraction(1,best[0][0])+Fraction(1,best[1][0])))
        total += upper
        rows.append(dict(label=row["label"], order_counts=[len(orders[p]),len(orders[q])],
                         best_image_lower=[str(v[0]) for v in best],best_orders=[str(v[1]) for v in best],
                         hit_upper=float(upper)))
    result = dict(exponent="2^(bitlength(n)+1)*(n^2-1)*lcm(1..4096)", words=H,
                  maximal_order_discriminants=DISCRIMINANTS, expected_split_inputs_upper=float(total),
                  inputs_with_upper_above_40_percent=sum(r["hit_upper"]>=0.4 for r in rows),rows=rows)
    (HERE/"cm-tensor-image-frontier.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="rows"},indent=2))


if __name__=="__main__":
    main()

