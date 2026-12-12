"""Exact examples for reading compact quadratic products with a held square root."""
from itertools import product
from math import gcd, isqrt
import json
from pathlib import Path
import argparse


def normalize(a, b):
    content = gcd(a, b)
    a, b = a // content, b // content
    return (-a, -b) if b < 0 or b == 0 and a < 0 else (a, b)


def multiply(left, right, z):
    a, b = left
    c, d = right
    return normalize(a*c + z*b*d, a*d + b*c)


def inspect(leaves, modulus, z, t):
    for a, b in leaves:
        w = abs(a*a-z*b*b)
        peeled = False
        while w % modulus == 0:
            w //= modulus
            peeled = True
        residual = gcd(w, modulus)
        if residual > 1:
            return residual, "norm"
        if peeled:
            comparison = gcd(a*pow(b, -1, modulus)-t, modulus)
            if 1 < comparison < modulus:
                return comparison, "root"
    return 1, "synchronized"


def check(power1, power2):
    modulus = power1 * power2
    t = next(x for x in range(1,modulus) if gcd(2*x,modulus)==1 and isqrt(x*x+modulus)**2 != x*x+modulus)
    z = t*t+modulus
    # Each leaf has the very same visible root t. The quotient has a mixed root.
    first_index = power2 * pow(2*t*power2, -1, power1) % modulus
    second_index = power1 * pow(2*t*power1, -1, power2) % modulus
    leaves = [(t+first_index*modulus, 1), (t+second_index*modulus, 1)]
    output = multiply(leaves[0], (leaves[1][0], -1), z)
    assert gcd(output[1],modulus) == 1
    root = output[0]*pow(output[1], -1, modulus) % modulus
    assert (root*root-z)%modulus == 0
    assert root != t and root != (-t)%modulus
    g, cause = inspect(leaves,modulus,z,t)
    assert 1 < g < modulus and modulus%g == 0 and cause=="norm"
    examples = [(1,0),(0,1),(t,1),(-t,1), (t+modulus,1)] + leaves
    tested = mixed = 0
    for indices in product(range(len(examples)), repeat=3):
        chosen = [examples[i] for i in indices]
        for signs in product((-1,1),repeat=3):
            pair = (1,0)
            for (a,b),sign in zip(chosen,signs):
                pair = multiply(pair,(a,sign*b),z)
            a,b = pair
            if (a*a-z*b*b) % modulus != 0:
                continue
            tested += 1
            value = a*pow(b,-1,modulus)%modulus
            if value not in (t,(-t)%modulus):
                mixed += 1
                g, _ = inspect(chosen,modulus,z,t)
                assert 1 < g < modulus and modulus%g == 0
    return {"prime_powers":[power1,power2],"N":modulus,"Z":z,"held_root":t,
            "engineered_leaves":leaves,"primitive_quotient":output,"quotient_root":root,
            "factor_on_inspection":inspect(leaves,modulus,z,t)[0],
            "tested_full_norm_outputs":tested,"mixed_outputs":mixed}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    data = [check(a,b) for a,b in [(3,5),(9,5),(25,7),(27,49),(61,67),(121,169)]]
    args.output.write_text(json.dumps(data,indent=2)+'\n')
