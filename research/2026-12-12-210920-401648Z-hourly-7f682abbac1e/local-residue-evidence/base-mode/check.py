"""Base-ring coefficient solve with separate full-polynomial local grading."""
from collections import Counter
from math import gcd
import json
from flint import fmpz_mat, nmod_poly

def saturated_indicator(n, a):
    g = gcd(n, pow(a - 1, n.bit_length(), n))
    other = n // g
    if g == 1:
        return 0
    return other * pow(other, -1, g) % n

def base_mode(n):
    modulus = n * n
    x = nmod_poly([0, 1], modulus)
    M = 1 << (modulus - 1).bit_length()
    operator = (n - pow(x - 1, M, x ** n - 1)) % (x ** n - 1)
    A = fmpz_mat(n, n, [int(operator[(i-j) % n]) for i in range(n) for j in range(n)])
    addresses = [a for a in range(n) if gcd(a, n) == 1]
    columns = []
    for a in addresses:
        b = pow(a, (n-1)//2, n)
        V = [0]*n
        V[0] = 1-b
        aj = 1
        for j in range(1, n, 2):
            V[-j] = (a-1)*aj % n
            aj = aj*a % n
        columns.append(V)
    columns.append([1]+[0]*(n-1))
    B = fmpz_mat(n, len(columns), [n*column[i] for i in range(n) for column in columns])
    solution = A.solve(B)
    modes = []
    for j in range(len(columns)):
        y = solution[0,j]
        den = int(y.denom())
        assert gcd(den,n) == 1
        modes.append(int(y.numer())*pow(den,-1,n) % n)
    return M, [(a,y,(y+saturated_indicator(n,a)*modes[-1]) % n) for a,y in zip(addresses,modes)]

def laurent_residue(n, a, p):
    """Literal coefficient [u^-1] in the reduced native rational function."""
    T = nmod_poly([1,1],p)
    power = T**n
    num = power*((T**2-a)-(1-a)*T)
    den = (power-1)*T*(T**2-a)
    common = num.gcd(den)
    num, den = num//common, den//common
    d = next(i for i in range(den.degree()+1) if int(den[i]) != 0)
    if d == 0:
        return 0
    inv_constant = pow(int(den[d]),-1,p)
    coefficients = []
    for j in range(d):
        coefficient = int(num[j]) - sum(int(den[d+i])*coefficients[j-i] for i in range(1,j+1))
        coefficients.append(inv_constant*coefficient % p)
    return coefficients[-1]

def main():
    fixtures = {15:[(3,1),(5,1)],21:[(3,1),(7,1)],25:[(5,2)],35:[(5,1),(7,1)],
                45:[(3,2),(5,1)],55:[(5,1),(11,1)],63:[(3,2),(7,1)],
                75:[(3,1),(5,2)],77:[(7,1),(11,1)],133:[(7,1),(19,1)]}
    summary = Counter()
    rows = []
    for n, factors in fixtures.items():
        M, reports = base_mode(n)
        totals = Counter()
        for a, y, corrected in reports:
            totals['unit addresses'] += 1
            g = gcd(y,n)
            totals['proper gcd' if 1<g<n else 'total gcd' if g==n else 'unit gcd'] += 1
            for p,v in factors:
                h = p**v
                eps = pow(a,(p-1)//2,p)**v % p
                expected = (1-eps)*pow(n//h,-1,p) % p
                literal = laurent_residue(n,a,p)
                assert y%p == expected
                assert (g%p==0) == (eps==1)
                assert corrected%p == literal
                assert (expected != literal) == (a%p==1)
                totals['native full-polynomial comparisons'] += 1
                if a%p==1:
                    totals['confluent addresses'] += 1
                elif pow(a,n,p)==1:
                    totals['a^n=1 distinct from 1'] += 1
                if v>1:totals['repeated prime comparisons'] += 1
                if p==3:totals['characteristic-three comparisons'] += 1
        summary.update(totals)
        rows.append(dict(n=n,M=M,counts=dict(totals)))
    return dict(summary=dict(summary),rows=rows)

if __name__=='__main__':
    print(json.dumps(main(),sort_keys=True,indent=2))
