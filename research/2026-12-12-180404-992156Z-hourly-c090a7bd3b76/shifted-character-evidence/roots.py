"""Certifying signed residual intervals, adapted from the archive's secant lattice.py."""
from math import comb, gcd, isqrt
from flint import fmpz_mat, fmpz_poly


class RootSearch:
    def __init__(self, n, cap=2000, max_dim=40):
        self.n = n
        self.P0 = isqrt(n//2)
        self.j = self.P0.bit_length()-1
        self.width = 1 << max(0,self.j*self.j//n.bit_length()-3)
        self.cap = cap
        self.max_dim = max_dim
        self.blocks = 0
        self.direct = 0
        self.dimensions = {}
        self.proper = []
        self.shared = 0

    def block(self, low, high):
        """List the integers v in [low,high] whose gcd(v,n) is at least 2^j."""
        n,j = self.n,self.j
        width=high-low+1
        if width<=8:
            self.direct+=width
            return [v for v in range(low,high+1) if gcd(v,n)>=1<<j]
        self.blocks+=1
        if self.blocks>self.cap:
            raise RuntimeError("finite LLL call cap")
        base=(low+n//2)%n-n//2
        L=n.bit_length()
        for dim in (4,8,12,20,32,40,4*L):
            if dim>self.max_dim:
                continue
            mult=max(1,dim*j//L)
            rows=[]
            for i in range(dim):
                scale=n**max(0,mult-i)
                coeff=[scale*comb(i,k)*base**(i-k)*width**k for k in range(i+1)]
                rows.append(coeff+[0]*(dim-i-1))
            reduced=fmpz_mat(rows).lll(delta=0.99,eta=0.51)
            for i in range(min(3,dim)):
                scaled=[int(reduced[i,k]) for k in range(dim)]
                if not any(scaled) or sum(map(abs,scaled)) >= 1<<(j*mult):
                    continue
                coeff=[]
                for k,y in enumerate(scaled):
                    v,rem=divmod(y,width**k)
                    assert not rem
                    coeff.append(v)
                self.dimensions[dim]=self.dimensions.get(dim,0)+1
                return sorted(low+int(x) for x,_ in fmpz_poly(coeff).roots()
                              if 0<=x<width and gcd(low+int(x),n)>=1<<j)
        raise RuntimeError("finite dimension cap without a shortness certificate")

    def interval(self, low, high):
        answer=[]
        while low<=high:
            end=min(high, low+self.width-1)
            answer.extend(self.block(low,end))
            low=end+1
        return answer

    def screen(self, center, radius):
        """Return a proper factor or a shared signed residual, else (None,None)."""
        shared=None
        for value in self.interval(center-radius,center+radius):
            g=gcd(value,self.n)
            if 1<g<self.n:
                self.proper.append((g,center-value))
                return g,None
            if g==self.n:
                shared=center-value
                self.shared+=1
        return None,shared

    def stats(self):
        return dict(LLL_blocks=self.blocks,short_vector_dimensions=self.dimensions,
                    scalar_gcd_sites=self.direct,proper_root_tests=self.proper,shared_roots=self.shared)
