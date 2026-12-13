"""Grade local valuation masses and individual filled means on repeated prime powers."""
from math import gcd
import json

from defects import layers
from word import jacobi


def local_grade(prime, exponent, power):
    modulus = prime**exponent
    masses = [0] * (exponent + 1)
    for site in range(modulus):
        divisor = gcd(site * (site - 1), modulus)
        valuation = 0
        while prime**valuation != divisor:
            valuation += 1
        masses[valuation] += divisor**(2 * power)
    assert masses == layers(prime, exponent, power)
    assert prime * sum(masses[:-1]) < sum(masses)
    return masses


def individual_means(modulus, power):
    weights = [gcd(x * (x - 1), modulus)**(2 * power) for x in range(modulus)]
    symbols = [jacobi(x, modulus) for x in range(modulus)]
    centers = [a for a in range(2, modulus) if jacobi(a * (a - 1), modulus) == -1]
    for a in centers:
        assert sum(w * symbols[(x-a) % modulus] for x,w in enumerate(weights)) == 0
    return len(centers)


if __name__ == "__main__":
    local = [{"r":p,"e":e,"k":k,"masses":local_grade(p,e,k)}
             for p,e in [(3,4),(3,5),(11,2)] for k in (1,2,3)]
    means = [{"n":n,"k":k,"centers":individual_means(n,k)}
             for n in (81,243,405,605) for k in (1,2,3)]
    assert all(row["centers"] == 0 for row in means if row["n"] == 81)
    print(json.dumps({"local":local,"individual_means":means},indent=2,sort_keys=True))
