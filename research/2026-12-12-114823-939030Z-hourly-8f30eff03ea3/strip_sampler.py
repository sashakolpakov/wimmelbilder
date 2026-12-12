"""Uniform coprime rough pair near uv=n, or None if the chosen cell is empty."""
import argparse
import json
from math import gcd, isqrt
from secrets import randbelow


def small_primes(z):
    sieve = bytearray(b'\x01') * (z + 1)
    sieve[:2] = b'\x00\x00'
    for p in range(2, isqrt(z)+1):
        if sieve[p]:
            count = (z-p*p)//p + 1
            sieve[p*p::p] = bytes(count)
    return [p for p in range(2,z+1) if sieve[p]]


class Strip:
    def __init__(self, n, modulus, height, sieve, address=None):
        if n < 3 or modulus < 2 or gcd(modulus,n) != 1 or height < 0 or sieve < 2:
            raise ValueError('Require n>=3, a coprime modulus>=2, height>=0, and sieve>=2')
        if address is not None and gcd(address,modulus) != 1:
            raise ValueError('A supplied address must be a unit')
        self.n = n
        self.modulus = modulus
        self.x = isqrt(n)
        self.top = n + self.x*height
        self.slots = 1 + (height + modulus-1)//modulus
        if address is None:
            self.start, self.step = self.x, 1
        else:
            self.start = self.x + (address-self.x) % modulus
            self.step = modulus
        self.u_count = max(0, (2*self.x-1-self.start)//self.step+1)
        self.tickets = self.u_count*self.slots
        self.primes = small_primes(sieve)

    def pair_at(self, i):
        row, column = divmod(i,self.slots)
        u = self.start + self.step*row
        if gcd(u,self.modulus) != 1:
            return None
        lo = (self.n + u-1)//u
        offset = (self.n*pow(u,-1,self.modulus) - lo) % self.modulus
        v = lo + offset + self.modulus*column
        if u*v > self.top or gcd(u,v) != 1 or any(u%p == 0 or v%p == 0 for p in self.primes):
            return None
        return (u,v)

    def sample(self, below=randbelow):
        for _ in range(self.tickets):
            pair = self.pair_at(below(self.tickets))
            if pair is not None:
                return pair
        kept, count = None, 0
        for i in range(self.tickets):
            pair = self.pair_at(i)
            if pair is not None:
                count += 1
                if below(count) == 0:
                    kept = pair
        return kept


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int)
    parser.add_argument('modulus', type=int)
    parser.add_argument('height', type=int)
    parser.add_argument('sieve', type=int)
    parser.add_argument('--address', type=int)
    args = parser.parse_args()
    print(json.dumps(Strip(**vars(args)).sample()))
