"""Public samplers for a reciprocal quotient at a supplied prime ell = 3 mod 4."""
from math import gcd
from random import SystemRandom


def chi(value, ell):
    residue=pow(value % ell,(ell-1)//2,ell)
    return -1 if residue==ell-1 else residue


def parameters(n,ell):
    if ell<3 or ell%4!=3 or gcd(n,ell)!=1:
        raise ValueError("supply a coprime prime congruent to 3 modulo 4")
    epsilon=-chi(n,ell)
    return epsilon,epsilon*n%ell


def draw(n,ell,c=None,rng=None):
    """Return (c, filled shifted sign); None means the prescribed fiber is empty."""
    rng=SystemRandom() if rng is None else rng
    _,d=parameters(n,ell)
    if c is None:
        unit=rng.randrange(1,ell)
        c=(unit+d*pow(unit,-1,ell))%ell
    else:
        c%=ell
        if chi(c*c-4*d,ell)!=1:
            return None
    return c,1 if rng.getrandbits(1) else -1


def zero_without_coordinate(ell,rng=None):
    """Standalone marginal of the genuine zero, without its quotient coordinate."""
    rng=SystemRandom() if rng is None else rng
    return rng.randrange(ell-1)<2
