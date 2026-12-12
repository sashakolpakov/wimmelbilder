"""Compare complete CRT root harmonics and perform an exhaustive blind frequency test."""
from collections import Counter
from math import gcd, prod
import json
from flint import acb, arb, ctx, fmpz

ctx.prec = 192
ABS_TOL = arb(2)**-135
CUT = arb(1)/32
INPUTS = (3, 9, 25, 49, 15, 35, 45, 63, 77, 105, 135, 165, 225, 315, 385, 945, 1155)
ENERGY_INPUTS = {35, 45, 105, 315}
PROFILES = ("exact", "alternating", "corrupted")


def unit_roots(n):
    return [acb(arb(2*j)/n).exp_pi_i() for j in range(n)]


def reference(n, phases):
    roots = [x for x in range(n) if x*(x-1) % n == 0]
    return [abs(sum((phases[(2*k*x) % n] for x in roots), acb(0))) for k in range(n)]


def grade_components(n, magnitudes, stats):
    powers = [int(p)**e for p,e in fmpz(n).factor()]
    assert prod(powers) == n
    natives = [(d, pow(n//d, -1, d)) for d in powers]
    grids = {d:unit_roots(d) for d in powers}
    for k,value in enumerate(magnitudes):
        crt_prod = prod((2*abs(grids[d][k*b % d].real) for d,b in natives), start=arb(1))
        assert abs(crt_prod-value) < ABS_TOL
    stats["literal_vs_crt_sites"] += n
    return [(d, (2*b*(n//d)) % n) for d,b in natives]


def log_table(magnitudes, profile):
    values = []
    for k, exact in enumerate(magnitudes):
        x = exact
        if profile != "exact":
            x += (arb(1) if k%2 == 0 else arb(-1)) / 512
        if profile == "corrupted" and k%97 == 1:
            x = arb(16)
        values.append(x.max(arb(0)).max(arb(1)).log())
    return values


def transform_and_scan(n, values):
    """This routine receives a modulus and observations only."""
    transform = [x/n for x in acb.dft(values)]
    for h in range(1, n):
        w = transform[h].real
        if w > CUT:
            g = gcd(h,n)
            if 1 < g < n:
                assert n % g == 0
                return transform, {"frequency": h, "factor": g}
        else:
            assert w < CUT
    return transform, None


def energy_check(n, phases, values, transform, stats):
    correlations = [sum((values[x]*values[(x+t)%n] for x in range(n)), arb(0))/n
                    for t in range(n)]
    for a,b in [(0,n),(0,1),(1,2),(2,n//2+1),(n//2,n)]:
        fourier_energy = sum((abs(c)**2 for c in transform[a:b]), arb(0))
        shift_energy = acb(0)
        for t,R in enumerate(correlations):
            kernel = sum((phases[(t*h)%n] for h in range(a,b)), acb(0))
            shift_energy += R*kernel/n
        assert abs(shift_energy-fourier_energy) < ABS_TOL
        stats["exhaustive_energy_intervals"] += 1


def floor_micro(x):
    return int((10**6*x).floor().unique_fmpz())


def main():
    stats = Counter()
    reports = []
    for n in INPUTS:
        phases = unit_roots(n)
        magnitudes = reference(n, phases)
        natives = grade_components(n, magnitudes, stats)
        report = {"n":n, "component_count":len(natives), "scans":{}}
        for profile in PROFILES:
            values = log_table(magnitudes,profile)
            ft, detected = transform_and_scan(n,values)
            report["scans"][profile] = detected
            stats["blind_scans"] += 1
            if detected:
                stats["verified_proper_factors"] += 1
            if len(natives)>1:
                stats["multi_prime_scans"] += 1
                if not detected:
                    stats["multi_prime_misses"] += 1
            if profile == "exact":
                coeffs = []
                for d,h in natives:
                    assert gcd(n,h) == n//d
                    cov = sum((z*phases[(k*h)%n].real for k,z in enumerate(values)),arb(0))/n
                    assert abs(cov-ft[h].real)<ABS_TOL and abs(ft[h].imag)<ABS_TOL
                    assert ft[h].real>0
                    coeffs.append({"d":d,"h":h,"lower_micro":floor_micro(ft[h].real)})
                    stats["strict_positive_own_frequencies"] += 1
                report["graded_local_coefficients"] = coeffs
                if n in ENERGY_INPUTS:
                    energy_check(n, phases, values, ft, stats)
        reports.append(report)
    stats.setdefault("multi_prime_misses",0)
    print(json.dumps({"counts":dict(stats),"inputs":reports},indent=2,sort_keys=True))


if __name__=="__main__":
    main()
