import argparse
import hashlib
import json
from fractions import Fraction
from itertools import product
from shared_gap import Counter, frequency_count, half_records, majorant, orbit_count, shells


def centered(x, n):
    return (x + n // 2) % n - n // 2


def dyadic_floor(x):
    return 1 if not x else 1 << (abs(x).bit_length() - 1)


def explicit_guard(n, multipliers):
    result = Fraction(0)
    for r in product(range(-(n // 2), (n - 1) // 2 + 1), repeat=len(multipliers)):
        s = centered(sum(a * v for a, v in zip(multipliers, r)), n)
        if not s:
            continue
        scale = dyadic_floor(s)
        for v in r:
            scale *= dyadic_floor(v)
        result += Fraction(n, scale)
    return result


def direct_records(n, multipliers, lo, hi):
    codes = {label:0 for label in product(range(2), repeat=len(multipliers))}
    for y in range(lo,hi):
        codes[tuple(int(a*y % n >= (n+1)//2) for a in multipliers)] += 1
    count = 0
    records = []
    for label, value in codes.items():
        count += value
        records.append((label, Fraction(count,hi-lo)))
    return records


def check(executable):
    counter = Counter(executable)
    n, aa = 15, (4,6)
    guard = majorant(counter,n,aa)
    assert guard == explicit_guard(n,aa)
    for lo,hi in [(0,n),(3,5)]:
        assert half_records(counter,n,aa,lo,hi) == direct_records(n,aa,lo,hi)
    big = 2**67-1
    # Large slopes chosen near simple rational multiples to give both hits and misses.
    aa2 = (big//3+7, big//2-11)
    dot_boxes = [((-8,8),(-11,-2),(-100,110)), ((8,29),(4,13),(big//3-70,big//3+65)),
                 ((3,8),(5,7),(-5,5)), ((0,0),(0,0),(-9,9))]
    freq_results = []
    for u,v,s in dot_boxes:
        got=frequency_count(counter,big,aa2,(u,v),s)
        expected=sum(s[0] <= centered(aa2[0]*i+aa2[1]*j,big) <= s[1]
                     for i in range(u[0],u[1]+1) for j in range(v[0],v[1]+1))
        assert got == expected
        freq_results.append(got)
    physical=[]
    for lo,hi in [(2**60+3,2**60+196),(0,1),(big-260,big)]:
        angles=[(big//7,4*big//7),(big//11,9*big//11)]
        got=orbit_count(counter,big,aa2,(lo,hi-1),angles)
        expected=sum(all(l<=a*y%big<=h for (l,h),a in zip(angles,aa2)) for y in range(lo,hi))
        assert got == expected
        physical.append(got)
    return dict(n=n,multipliers=aa,guard=str(guard),native_calls=counter.calls,
                large_frequency_counts=freq_results,large_orbit_counts=physical,
                native_sha256=hashlib.sha256(counter.executable.read_bytes()).hexdigest()
                if hasattr(counter.executable,"read_bytes") else hashlib.sha256(open(counter.executable,"rb").read()).hexdigest())


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("executable")
    args=parser.parse_args()
    print(json.dumps(check(args.executable),indent=2,sort_keys=True))
