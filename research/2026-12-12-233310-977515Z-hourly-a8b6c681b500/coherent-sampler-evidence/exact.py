"""Exact Gaussian rational arithmetic for the finite controls."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache


@dataclass(frozen=True, slots=True)
class G:
    x: F = F(0)
    y: F = F(0)

    def __add__(self,b):
        if isinstance(b,G): return G(self.x+b.x,self.y+b.y)
        return G(self.x+b,self.y)
    __radd__=__add__
    def __neg__(self): return G(-self.x,-self.y)
    def __sub__(self,b): return self+-b
    def __rsub__(self,b): return -self+b
    def __mul__(self,b):
        if isinstance(b,G):
            return G(self.x*b.x-self.y*b.y,self.x*b.y+self.y*b.x)
        return G(self.x*b,self.y*b)
    __rmul__=__mul__
    def __truediv__(self,b):
        if isinstance(b,G): return (self*b.conj())/b.abs2()
        return G(F(self.x,b),F(self.y,b))
    def __pow__(self,n):
        if n<0: return (ONE/self)**(-n)
        out,base=ONE,self
        while n:
            if n&1: out=out*base
            base=base*base
            n//=2
        return out
    def conj(self): return G(self.x,-self.y)
    def abs2(self): return self.x*self.x+self.y*self.y
    def real(self):
        assert self.y==0
        return self.x

ONE=G(F(1))
ZERO=G()
I=G(F(0),F(1))


@lru_cache(maxsize=None)
def geometric(z,n):
    """Return z^n and the sum of n successive powers starting at zero."""
    if not n: return ONE,ZERO
    if z==ONE: return ONE,G(F(n))
    power,series=geometric(z,n//2)
    square=power*power
    twice=(ONE+power)*series
    return (square*z,twice+square) if n%2 else (square,twice)


@lru_cache(maxsize=None)
def interval_sum(z,lo,hi):
    if lo>hi: return ZERO
    return geometric(z,lo)[0]*geometric(z,hi-lo+1)[1]
