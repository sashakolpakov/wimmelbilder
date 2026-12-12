"""Direct certificate for both the native linear and the public quadratic ideals."""
from math import gcd, isqrt
from flint import fmpz, fmpz_mat, fmpz_poly
from pooled import chi


def compile_quadratic(n, primes, coordinates):
    c0, c1, modulus = 0, 0, 1
    for ell, c in zip(primes, coordinates, strict=True):
        if ell % 4 != 3 or not fmpz(ell).is_prime() or gcd(ell, modulus*n) != 1:
            raise ValueError('each arm must be a distinct eligible prime')
        d = -chi(n, ell)*n
        if chi(c*c-4*d, ell) != 1:
            raise ValueError('empty coordinate fiber')
        inverse = pow(modulus, -1, ell)
        c0 += modulus*((d-c0)*inverse % ell)
        c1 += modulus*((c-c1)*inverse % ell)
        modulus *= ell
    centered = lambda a: (a + modulus//2) % modulus - modulus//2
    return fmpz_poly([centered(c0), centered(c1), 1]), modulus


def in_ideals(poly, n, modulus, quadratic, multiplicity):
    if int(poly[0]) % n:
        return False
    for j in range(multiplicity):
        poly, remainder = divmod(poly, quadratic)
        if any(int(a) % modulus**(multiplicity-j) for a in remainder):
            return False
    return True


def certified_roots(n, primes, coordinates, threshold):
    if not 1 <= threshold <= len(primes):
        raise ValueError('threshold outside arm range')
    quadratic, modulus = compile_quadratic(n, primes, coordinates)
    protected = min(primes)**threshold
    radius = isqrt(n)
    monomial = fmpz_poly([0, 1])
    calls = 0
    for dim in (3, 4, 6, 8, 12, 16, 20, 24, 32):
        weights = [radius**j for j in range(dim)]
        for mult in range(1, dim//2+1):
            anchor = modulus**mult
            anchor_inverse = pow(anchor, -1, n)
            matrix = []
            for j in range(dim):
                exp, odd = divmod(j, 2)
                poly = modulus**max(0,mult-exp) * quadratic**exp * monomial**odd
                if j == 0:
                    poly *= n
                else:
                    poly -= (int(poly[0])*anchor_inverse % n)*anchor
                assert in_ideals(poly, n, modulus, quadratic, mult)
                matrix.append([int(poly[h])*weights[h] for h in range(dim)])
            calls += 1
            reduced = fmpz_mat(matrix).lll(delta=0.99, eta=0.51)
            for row in range(min(dim, 3)):
                coeffs = [int(reduced[row,h]) for h in range(dim)]
                norm = sum(map(abs, coeffs))
                bound = 2*protected**mult
                if not 0 < norm < bound:
                    continue
                assert all(a % w == 0 for a,w in zip(coeffs,weights))
                poly = fmpz_poly([a//w for a,w in zip(coeffs,weights)])
                assert in_ideals(poly,n,modulus,quadratic,mult)
                roots = sorted(int(a) for a,_ in poly.roots() if 2 <= a <= radius)
                hits = []
                for a in roots:
                    if n % a or not fmpz(a).is_prime():
                        continue
                    b = n//a
                    score = sum((a+c-chi(n,ell)*b) % ell == 0
                                for ell,c in zip(primes,coordinates))
                    if score >= threshold:
                        hits.append((a,score))
                return dict(dimension=dim, multiplicity=mult, calls=calls,
                            norm_bits=norm.bit_length(), bound_bits=bound.bit_length(),
                            integer_roots=roots, signed_prime_hits=hits)
    raise RuntimeError('no polynomial certified within the registered cap')
