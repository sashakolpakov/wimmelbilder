"""Arithmetic-only dyadic frequency search. Read the local frozen fixture inputs."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random
import json

from check import public_features


def probability(a):
    return sum((Fraction(1, 4**i) for i in range(a)), Fraction()) / (4*a*(a+1)**2)


def law(a, zero):
    buckets = a + int(zero)
    if zero:
        yield 0, Fraction(1, buckets)
    for i in range(a):
        for x in range(2**i, 2**(i+1)):
            for sign in (1,-1):
                yield x*sign, Fraction(1, 2*buckets*2**i)


def draw(rng, a, zero):
    i = rng.randrange(a + int(zero))
    if i == a:
        return 0
    return rng.randrange(2**i, 2**(i+1)) * (1 if rng.randrange(2) else -1)


def trial(n, data):
    """The public input is n and sampled frequencies. No arm, mark or grading factor."""
    d, e, _ = public_features(n)
    winners = {}
    for index,(h,k,l) in enumerate(data, 1):
        num = -(k*d+l*e)
        z, rem = divmod(num, h)
        if not rem and 1<z<n and n%z == 0:
            row = winners.setdefault(z, [0,index])
            row[0] += 1
    return winners


def main():
    counts = {}
    for a in (1,2,3):
        p = sum((ph*pk*pl for (h,ph),(k,pk),(l,pl) in product(law(a,False),law(a,True),law(a,True))
                 if h==-k==-l), Fraction())
        assert p == probability(a)
        counts[a] = str(p)
    fixtures = json.loads(Path(__file__).with_name('results.json').read_text())['cohorts']
    out = {}
    for a in (4,6,8,10):
        rng = Random(2026121200+a)
        data = [(draw(rng,a,False), draw(rng,a,True), draw(rng,a,True)) for _ in range(16384)]
        eq = sum(h==-k==-l for h,k,l in data)
        scores = {}
        for cohort in ('ordinary','structured'):
            examples = []
            for row in fixtures[cohort+'-1024']:
                found = trial(row['n'],data)
                if cohort=='structured':
                    assert found.get(row['grade_q'],[0])[0] == eq
                examples.append({'n':row['n'],'factor_counts_and_first_ticket':found})
            scores[cohort] = examples
        out[a] = {'H':2**a-1,'tickets':len(data),'equality_count':eq,
                  'equality_probability':str(probability(a)),'results':scores}
    print(json.dumps({'exhaustive_small_probabilities':counts,'trials':out},sort_keys=True,indent=2))


if __name__=='__main__':
    main()
