"""Modulus-only determinant solver and matched lower tensor controls."""
from hashlib import sha256
from itertools import combinations
import argparse
import json
from math import gcd
from pathlib import Path
from time import process_time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
D = (2, 3, 5, 7)
CENTERS = range(1, 13)
POWERS = range(7, 151)


def step(coeffs, center, radicands, modulus=None):
    output = [center*x for x in coeffs]
    for bit, d in enumerate(radicands):
        flag = 1 << bit
        for mask, value in enumerate(coeffs):
            output[mask ^ flag] += d*value if mask & flag else value
    return output if modulus is None else [x % modulus for x in output]


def powers(radicands, modulus=None):
    states = [[1]+[0]*((1 << len(radicands))-1) for _ in CENTERS]
    for m in range(1, max(POWERS)+1):
        for i, c in enumerate(CENTERS):
            states[i] = step(states[i], c, radicands, modulus)
            if m >= min(POWERS):
                yield m, c, states[i]


def submasks(bits):
    masks = [0]
    for i in bits:
        masks += [v | 1 << i for v in masks]
    return masks


def matrix(values, rows, cols):
    return fmpz_mat([[values[i | j] for j in submasks(cols)] for i in submasks(rows)])


def det(values):
    return int(matrix(values,(0, 1),(2, 3)).det())


def check(n):
    started=process_time()
    out={}
    for length in range(1,5):
        for axes in combinations(range(4),length):
            radicands=tuple(D[i] for i in axes)
            hits={}
            def inspect(label, values, m, c):
                for v in values:
                    g=gcd(int(v),n)
                    if 1<g<n and label not in hits:
                        hits[label]=dict(g=str(g),m=m,c=c)
            for m,c,v in powers(radicands,n):
                if length==4:
                    for j in (1,2,3):
                        others=tuple(k for k in range(1,4) if k!=j)
                        inspect("0123" if j==1 else "partition-0"+str(j),
                                [matrix(v,(0,j),others).det()],m,c)
                else:
                    inspect("coefficient",v,m,c)
                    if length>1:
                        for i in range(length if length==3 else 1):
                            columns=submasks(k for k in range(length) if k!=i)
                            minors=(v[a]*v[b | (1<<i)]-v[b]*v[a | (1<<i)]
                                    for a,b in combinations(columns,2))
                            inspect("minor",minors,m,c)
            out["".join(map(str,axes))]=hits
    scalar=[str(gcd(pow(2,e,n)-1,n)) for e in (n-1,n+1,n**6-1)]
    return dict(n=str(n),tensors=out,scalar=scalar,cpu=process_time()-started)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("panel",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    with args.out.open("x") as f:
        for line in args.panel.read_text().splitlines():
            name,n=line.split()
            row=check(int(n))
            f.write(json.dumps(dict(id=name,**row))+"\n")
            f.flush()
