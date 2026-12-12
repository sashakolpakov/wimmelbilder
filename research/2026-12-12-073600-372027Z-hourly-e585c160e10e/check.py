"""Finite identity checks against transforms of directly evaluated physical rows."""
from hashlib import sha256
from pathlib import Path
import json
import math

import numpy as np


def jacobi(a, n):
    a %= n
    s = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        if a % 4 == n % 4 == 3:
            s = -s
        a, n = n % a, a
    return s if n == 1 else 0


def weights(P, rows):
    w = np.zeros(P)
    for x in range(1, P, 2):
        w[x] = math.prod((1-jacobi(h, x))/2 for h in rows)
    return w


def phase(a, P):
    return np.exp(2j*np.pi*(a % P)/P)


def direct_band(coefficients, A, B, a, W):
    P = len(coefficients)
    k = np.arange(A, B+1)
    D = phase(np.arange(a, a+W)[:, None]*k, P).sum(axis=0)
    return coefficients[k] @ D


def exhaustive_abel(P):
    w = weights(P, (85,))
    wh = np.fft.fft(w)/P
    h = np.arange(P)
    distance = np.minimum(h, P-h)
    vh = 2.0**(-np.floor(np.log2(np.maximum(distance, 1))))
    results = {"endpoint_abel_checks": 0, "low_reconstructions": 0,
               "low_translates": 0, "max_abel_error": 0.,
               "max_reconstruction_error": 0., "max_translate_error": 0.,
               "max_coefficient_envelope_ratio": 0., "max_kernel_envelope_ratio": 0.,
               "max_envelope_in_units_of_P_over_d": 0.}
    intervals = [(1,65), (44,137), (627,693)]
    for A,B in ((1,37),(14,138),(113,435),(339,339),(221,665)):
        k = np.arange(A,B+1)
        d = min(A,P-B)
        b = 1/(1-phase(k,P))
        c = np.append(b[:-1]-b[1:], b[-1])
        cut = np.minimum(k[:-1], P-1-k[:-1])
        uj = np.append(P / (2.0**np.floor(np.log2(cut)))**2, P/d)
        assert np.all(np.abs(c) <= uj+1e-9)
        results["max_coefficient_envelope_ratio"] = max(
            results["max_coefficient_envelope_ratio"], float(np.max(abs(c)/uj)))
        results["max_envelope_in_units_of_P_over_d"] = max(
            results["max_envelope_in_units_of_P_over_d"], float(uj.sum()*d/P))
        assert uj.sum() <= 10*P/d+1e-9
        kernel = np.cumsum(phase(h[:, None]*k, P), axis=1)/P
        results["max_kernel_envelope_ratio"] = max(
            results["max_kernel_envelope_ratio"],float(np.max(np.abs(kernel)/vh[:, None])))
        assert np.all(np.abs(kernel) <= vh[:, None] + 1e-9)
        for a,last in intervals:
            W = last-a+1
            # Exact finite expectation over both proposal indices in the estimator.
            result = (w[(a-h)%P] - w[(a+W-h)%P]) @ kernel @ c
            reference = direct_band(wh,A,B,a,W)
            results["max_abel_error"] = max(results["max_abel_error"],float(abs(result-reference)))
            results["endpoint_abel_checks"] += 1
    for K in (17,97):
        f = np.arange(1,K+1)
        kernel = phase(h[:,None]*f,P).sum(axis=1)/P
        for a,last in intervals:
            W = last-a+1
            inner = direct_band(wh,1,K,a,W)
            outer = direct_band(wh,K+1,P-K-1,a,W)
            raw = w[np.arange(a,last+1)%P].sum()
            err = abs(raw-outer-wh[0]*W-2*inner.real)
            results["max_reconstruction_error"] = max(results["max_reconstruction_error"],float(err))
            results["low_reconstructions"] += 1
            change = (w[(a+W-h)%P]-w[(a-h)%P]) @ kernel
            reference = direct_band(wh,1,K,a+1,W)-inner
            results["max_translate_error"] = max(results["max_translate_error"],float(abs(change-reference)))
            results["low_translates"] += 1
    return results


def global_addresses():
    rows = (585,77)
    P = 8*math.prod(rows)
    primitive = P//3
    w = weights(P, rows)
    wh = np.fft.fft(w)/P
    wh_small = np.fft.fft(w[:primitive])/primitive
    err = np.max(np.abs(wh[::3]-wh_small))
    off_grid = np.max(np.abs(wh.reshape(-1,3)[:,1:]))
    alpha = ((2/3)/math.sqrt(5*13), 1/math.sqrt(7*11))
    W = 59
    lo = 19
    results = {"lifted_period":P, "radical_period":primitive, "max_lift_error":float(err),
               "max_off_lift_support":float(off_grid), "bounds_checked":0,
               "max_actual_to_bound_ratio":0.}
    for a in (0,17,P-13):
        for n in (1,65,3901):
            bound = W/8*(math.prod(1+x for x in alpha)
                         + n*math.prod(v+1/m for v,m in zip(alpha, rows)))
            for stride in (1,-1,17,-17):
                assert math.gcd(stride,P) == 1
                k = (a+stride*np.arange(n)) % P
                D = phase(np.arange(lo,lo+W)[:,None]*k, P).sum(axis=0)
                actual = np.abs(wh[k]*D).sum()
                assert actual < bound+1e-9
                results["bounds_checked"] += 1
                results["max_actual_to_bound_ratio"] = max(
                    results["max_actual_to_bound_ratio"],float(actual/bound))
    return results


a, b = exhaustive_abel(680), global_addresses()
assert all(v < 1e-9 for k,v in a.items() if k.endswith("error"))
assert b["max_lift_error"] < 1e-9 and b["max_off_lift_support"] < 1e-9
print(json.dumps({"protocol_sha256":sha256(Path(__file__).with_name("protocol.md").read_bytes()).hexdigest(),
                  "one_row":a, "two_rows":b},indent=2, sort_keys=True))
