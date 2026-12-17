"""Conservative probabilities for independently uniform coordinate tuples, conditional on chart clearance."""

from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from math import gcd, isqrt, lcm
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
M = 2048
K = 24
SMOOTH = lcm(*range(1,65))


def upward(f):
    with localcontext() as context:
        context.prec = 55
        context.rounding = ROUND_CEILING
        return Decimal(f.numerator) / Decimal(f.denominator)


def fourier(r):
    # With H the Hasse lower bound, taking the ceiling of sqrt(r) weakens it.
    R = isqrt(r) + 1
    H = r+1-2*R
    assert H > 2**22
    exc = Fraction(H*((M-1)**2+(M-2)**2), (H-2**22)*(H-25))
    return Fraction(3*R+25,H-25)+exc


def solve_grade(row, keys):
    n = int(row["n"])
    p, q = map(int, keys[str(n)])
    assert p*q == n
    bounds=[]
    single=[]
    setup=[]
    for r in (p, q):
        tau = (r-1)//gcd((n-1)*SMOOTH,r-1)
        coef = fourier(r)
        bounds.append(Fraction(1,tau) + (1-Fraction(1,tau))*coef**K)
        single.append(Fraction(1,tau) + (1-Fraction(1,tau))*coef)
        U = r + 1 + 2*(isqrt(r)+1)
        setup.append(Fraction(5,r) + Fraction((2**22+25)*U,r*r))
    sections = 2**(K-1)*sum(bounds)
    return dict(label=row["label"], section_union_probability_upper=str(upward(sections)),
                full_invariant_program_upper=str(upward(sections+K*(sum(single)+sum(setup)))))


def main():
    keys = json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    rows = json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    solved = [solve_grade(row,keys) for row in rows if row["cohort"]=="solved"]
    # For all r>T, R<=sqrt(r)+1 and H>=0.9999 r. These looser expressions
    # are monotone in r; they apply without an upper bound on the unknown prime.
    roughness = json.loads((HERE/"hidden-pivot-original-pool-finite.json").read_text())
    hard = []
    for row in roughness["results"]:
        T = row["prime_lower_bound"]
        R = isqrt(T)
        assert R > 80000
        H = Fraction(9999*T,10000)
        bound = ((Fraction(3,R)+Fraction(28,T))/(Fraction(9999,10000)-Fraction(25,T))
                 + ((M-1)**2+(M-2)**2)*H/((H-2**22)*(H-25)))
        sections = 2**K*(Fraction(1,T)+bound**K)
        setup = Fraction(5,T) + Fraction((2**22+25)*10001,10000*T)
        hard.append(dict(index=row["index"], order_lower=T, cofactor_lower=T,
                         fourier_coefficient_upper=str(upward(bound)),
                         section_union_probability_upper=str(upward(sections)),
                         full_invariant_program_upper=str(upward(sections+2*K*(setup+Fraction(1,T)+bound)))))
    assert len(hard)==len(solved)==28
    with localcontext() as ctx:
        ctx.prec=45
        ctx.rounding=ROUND_CEILING
        summed={name:str(sum(Decimal(v["section_union_probability_upper"]) for v in rows))
                for name,rows in (("hard",hard),("solved",solved))}
        full_sum={name:str(sum(Decimal(v["full_invariant_program_upper"]) for v in rows))
                  for name,rows in (("hard",hard),("solved",solved))}
        moment = [Decimal(1)] + [Decimal(0)]*12
        for row in hard:
            pr = Decimal(row["full_invariant_program_upper"])
            for j in range(12,0,-1):
                moment[j] += pr*moment[j-1]
    print(json.dumps(dict(model="Independent uniform coordinate quadruples at each lane, given chart clearance",
                          m=M,k=K,section_count=2**(K-1),solved=solved,hard=hard,
                          sum_upper=summed, complete_program_sum_upper=full_sum,
                          hard_twelve_complete_upper_independent_moduli=str(moment[12])),indent=2))


if __name__=="__main__":
    main()
