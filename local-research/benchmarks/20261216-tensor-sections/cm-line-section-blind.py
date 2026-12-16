"""Public Kummer coordinates for the five-isogeny section, with one eligible arm per input."""

from hashlib import sha256, shake_256
from math import gcd, lcm
from pathlib import Path
import json
import time

from flint import fmpz

HERE = Path(__file__).resolve().parent
ARMS = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97)
SMOOTH = lcm(*range(1,257))


def double(point, n):
    x, z = point
    x2, z2 = x*x % n, z*z % n
    return (x2+z2)**2 % n, 4*x*z*(x2-z2) % n


def add_adjacent(p, q, initial_x, n):
    x, z = p
    y, w = q
    return ((x*y+z*w) % n)**2 % n, initial_x*((x*w-y*z) % n)**2 % n


def multiply(k, initial_x, n):
    left = (fmpz(initial_x), fmpz(1))
    right = double(left,n)
    for bit in bin(k)[3:]:
        joint = add_adjacent(left,right,initial_x,n)
        if bit == "0":
            left, right = double(left,n), joint
        else:
            left, right = joint, double(right,n)
    return left


def probe(n, label, cohort):
    begin = time.process_time()
    arm = next((a for a in ARMS if n%4==3 and pow(n,(a-1)//2,a)==a-1),None)
    row = dict(cohort=cohort,label=label,n=str(n),ell=arm,trials=[])
    if arm is None:
        return row
    eigen = next(i for i in range(1,arm) if (i*i+1)%arm==0)
    exponent = (n*n-1)*SMOOTH
    while exponent%arm==0:
        exponent //= arm
    for j in range(4):
        seed = f"cm-line-section-v1/{n}/{j}".encode()
        xraw = 1+int.from_bytes(shake_256(seed).digest((n.bit_length()+31)//8),"big")%(n-1)
        qx, qz = multiply(exponent,xraw,n)
        at_infinity = gcd(qz,n)
        record = dict(seed_index=j,prepared_infinity=str(at_infinity))
        if at_infinity==1:
            xq = int(qx) * pow(int(qz),-1,n) % n
            _, end_z = multiply(arm,xq,n)
            xa, za = multiply(eigen,xq,n)
            order_mark = gcd(end_z,n)
            eigen_chart = gcd(za,n)
            tensor = gcd(xa+xq*za,n)
            record.update(torsion_gcd=str(order_mark),eigen_chart=str(eigen_chart),section_gcd=str(tensor),
                          two_native_lines=order_mark==n and eigen_chart==1)
        row["trials"].append(record)
    row["cpu"]=time.process_time()-begin
    return row


def main():
    inputs = json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    panels = [(int(r["n"]),r["label"],r["cohort"]) for r in inputs if r["cohort"] in ("solved","hard")]
    other = json.loads((HERE/"six-isogeny-neighbor-inputs.json").read_text())
    panels += [(int(r["n"]),r["label"],r["cohort"]) for r in other if r["cohort"]=="matched"]
    small = json.loads((HERE/"cm-line-small-moduli.json").read_text())
    panels += [(int(n),f"small-{i}","small") for i,n in enumerate(small)]
    panels.append((247,"247","sanity"))
    path = HERE/"cm-line-section-blind.jsonl"
    with path.open("w") as out:
        for n,label,cohort in panels:
            print(json.dumps(probe(n,label,cohort),separators=(",",":")),file=out,flush=True)
    print(sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    main()

