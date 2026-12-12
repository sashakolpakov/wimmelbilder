"""Public mixed-orientation secant predictions, followed by separate factor grading."""
import json
from fractions import Fraction as Q
from itertools import combinations
from math import gcd
from check import HERE, affine_result, first_prime, minimum


def sgn(x):
    return (x > 0) - (x < 0)


def make_public(n, D, xmin, xmax):
    S = Q(n, D)
    low, high = S*xmin, S*xmax
    m = 0
    v = 1
    while 3*v <= low:
        v *= 3
        m += 1
    cells = []
    switches = []
    while v < high:
        a, b = Q(max(low, v)), Q(min(high, 3*v))
        x = first_prime(n, a, (3*a+b)/4)
        y = first_prime(n, (a+3*b)/4, b)
        if x is None or y is None:
            raise ValueError("empty outer quartile")
        assert v < x < y < 3*v
        cells.append({'index':m, 'primes':[x,y], 'interval':[a,b]})
        if low < 3*v < high:
            switches.append(3*v)
        m += 1
        v *= 3
    contrasts = []
    for i, j in combinations(range(len(cells)), 2):
        ci, cj = cells[i], cells[j]
        gap = cj['index']-ci['index']
        same = gap % 2 == 0
        row = {'i':i,'j':j,'gap':gap,'same':same}
        if not same:
            z = 3**((ci['index']+cj['index']+1)//2)
            probes = ci['primes']+cj['primes']+[z,z-Q(1,2),z+Q(1,2)]
            row.update(crossing=z, probes=probes, signs=[sgn(t-z) for t in probes])
        contrasts.append(row)
    return low, high, cells, switches, contrasts


def grade(n, D, p, q, powers, public):
    low, high, cells, switches, contrasts = public
    C = n*D
    ds = sorted(d*r for d in (1,p,q,n) for r in powers)
    for x in (low,high):
        cost, labels = minimum(C,ds,x)
        # On non-switches there is one minimizer; at a public switch exactly two.
        v=1
        while v<x: v*=3
        assert len(labels)==(2 if v==x else 1)
        assert all(1<gcd(e,n)<n for e in labels)
    for v in switches:
        _, active = minimum(C,ds,v)
        assert len(active)==2 and active[0]*active[1]*v==C
        assert {gcd(e,n) for e in active}=={p,q}
    lines=[]
    for cell in cells:
        tags=cell['primes']
        vals=[minimum(C,ds,t) for t in tags]
        actual=affine_result(tags,[v[0] for v in vals])
        assert vals[0][1]==vals[1][1]==[actual[1]]
        a,b=cell['interval']
        assert minimum(C,ds,(a+b)/2)[1]==[actual[1]]
        lines.append(actual)
    by_gap={}
    mixed=same=ties=0
    for row in contrasts:
        l,m=lines[row['i']],lines[row['j']]
        assert (gcd(int(l[1]),n)==gcd(int(m[1]),n))==row['same']
        gap=row['gap']
        by_gap[gap]=by_gap.get(gap,0)+1
        if row['same']:
            assert l[1] == m[1]*3**(gap//2)
            same+=1
        else:
            mixed+=1
            assert Q(m[0]-l[0],l[1]-m[1])==row['crossing']
            observed=[sgn(l[0]-m[0]+t*(l[1]-m[1])) for t in row['probes']]
            assert observed==row['signs']
            ties+=observed.count(0)
    # Sampling the same line twice makes the signed difference identically zero.
    for cell,(b,e) in zip(cells,lines):
        left,right=cell['primes']
        for t in (left,Q(left+right,2),right):
            assert sgn((b+e*t)-(b+e*t))==0
    return {'endpoint_checks':2, 'periods':len(cells), 'public_switches':switches,
            'distinct_orientation_checks':len(contrasts), 'opposite_pairs':mixed,
            'same_pairs':same, 'seven_probe_signs':7*mixed, 'exact_ties':ties,
            'period_gaps':by_gap,'same_line_identity_examples':len(cells),
            'public_period_indices':[c['index'] for c in cells],
            'literal_opposite_crossings':[r['crossing'] for r in contrasts if not r['same']],
            'endpoint_prime_coordinates':[str(low),str(high)]}


def main():
    n=json.loads((HERE/'input.json').read_text())['n']
    L=n.bit_length()
    D=1
    powers=[1]
    while 3*D*L**8<=n:
        D*=3
        powers.append(D)
    bands={'stated':(Q(1,64),Q(3,16)),'wide':(Q(1,1024),Q(1,4))}
    predictions={key:make_public(n,D,*ab) for key,ab in bands.items()}
    # Only now open the independent grading reference.
    reference=json.loads((HERE/'grading-input.json').read_text())
    p,q=reference['p'],reference['q']
    assert p*q==n
    result={key:grade(n,D,p,q,powers,data) for key,data in predictions.items()}
    print(json.dumps(result,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
