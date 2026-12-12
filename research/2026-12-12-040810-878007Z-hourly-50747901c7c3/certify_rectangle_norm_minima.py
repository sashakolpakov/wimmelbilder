"""Check the positive binary minima for one pinned negative-sign prime rectangle."""
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path


def gauss(v, C, N):
    def dot(x, y):
        return x[0]*y[0] + N*x[1]*y[1]
    a, b = (C, 0), (v, 1)
    while True:
        if dot(b,b) < dot(a,a):
            a,b = b,a
        k = round(Fraction(dot(a,b), dot(a,a)))
        if k == 0:
            break
        b = (b[0]-k*a[0], b[1]-k*a[1])
    assert abs(a[0]*b[1]-a[1]*b[0]) == C
    assert all((t[0]-v*t[1])%C==0 for t in (a,b))
    assert 2*abs(dot(a,b)) <= dot(a,a) <= dot(b,b)
    return a,b,dot(a,a)


def main(path):
    data = Path(path).read_bytes()
    results = json.loads(data)
    channels = {}
    for name,c in results['channels'].items():
        N, C = c['N'],c['C']
        assert (N,c['kappa'])==(4087,-1) and N==61*67 and 67/61<2
        vals = []
        for row in c['by_orientation']:
            v = row['helper_root']
            assert (v*v+N)%C==0
            a,b,n = gauss(v,C,N)
            assert n%C==0 and n>2*C
            raw = row['witnesses']
            assert all(t['native_gcd']==t['normalized_native_gcd']==1 for t in raw)
            assert all(t['E']**2+N*t['W']**2==C*t['D']**2 and
                       (t['E']-c['reference_native_root']*t['D'])%N==0 and
                       (t['E']-v*t['W'])%C==0 and 0<t['D']**2<=N for t in raw)
            assert any(t['content']==1 for t in raw)
            shortG=min(t['G'] for t in raw)
            vals.append(dict(signs=row['signs'],helper_root=v,reduced_basis=[a,b],
                             binary_min_over_C=n//C,raw_witnesses_up_to_overall_sign=len(raw),
                             shortest_absolute_denominators=sorted({abs(t['D']) for t in raw if t['G']==shortG})))
        channels[name]=vals
    return dict(input_sha256=hashlib.sha256(data).hexdigest(), ratio_certificate='67 < 2 * 61',
                orientation_count=sum(map(len,channels.values())),
                raw_witnesses_up_to_overall_sign=sum(v['raw_witnesses_up_to_overall_sign'] for vals in channels.values() for v in vals),
                channels=channels)
if __name__=='__main__':
    print(json.dumps(main(sys.argv[1]),indent=2))
