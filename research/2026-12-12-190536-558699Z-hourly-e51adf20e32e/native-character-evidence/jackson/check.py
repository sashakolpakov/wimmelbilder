"""Check the complete native residue law in cyclotomic integer rings."""
from math import isqrt
import json
from flint import fmpz_poly


def fourier_sum(n, B, j):
    coeff = [0] * n
    for r in range(B):
        coeff[j*r % n] += 1
    return fmpz_poly(coeff)


def run(n, p):
    q = n // p
    B = isqrt(n) // 2
    energy = (2*B**3+B)//3
    assert p*q == n and 2*(B-1) < q
    phi = fmpz_poly.cyclotomic(n)
    sums = [fmpz_poly([]) for _ in range(p)]
    for j in range(n):
        norm = fourier_sum(n, B, j)*fourier_sum(n, B, -j) % phi
        fourth = norm*norm % phi
        sums[j % p] += fourth
    target = fmpz_poly([q*energy])
    assert sums == [target]*p
    for address in range(n):
        for residue in range(p):
            assert sums[(address-residue) % p] == target
    return dict(n=n,p=p,B=B,native_classes=p,address_class_pairs=n*p,
                raw_coset_sum=q*energy)


def square(p):
    n = p*p
    B = isqrt(n)//2
    assert (2*B**3+B) % 3 == 0
    assert (2*B**3+B)//3 == B*B + (B-1)*B*(2*B-1)//3
    assert 2*(B-1) < p
    return dict(n=str(n),p=str(p),cutoff=str(2*(B-1)),
                energy=str((2*B**3+B)//3))


if __name__ == "__main__":
    fixtures=[(9,3),(15,3),(21,3),(25,5),(35,5),(49,7),(77,7),
              (121,11),(143,11),(221,13),(289,17)]
    cases=[run(n,p) for n,p in fixtures]
    print(json.dumps(dict(cases=cases,squares=[square(257),square(2**61-1)],
                          checked_addresses=sum(c["n"] for c in cases),
                          checked_pairs=sum(c["address_class_pairs"] for c in cases)),
                     indent=2,sort_keys=True))
