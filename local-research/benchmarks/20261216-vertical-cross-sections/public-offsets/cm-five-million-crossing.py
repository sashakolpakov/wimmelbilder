"""Compare positive multiples of two public degree-five resolvent traces."""

import argparse
import json
from math import gcd, lcm
from time import process_time, perf_counter

from flint import fmpz, fmpz_mod_poly_ctx


CENTERS = (6, 8)
WIDTH = 1024
SMOOTH = lcm(*range(1, 257))


def multiply(x, y, n):
    a, b = x
    c, d = y
    return ((a*c + 5*b*d) % n, (a*d + b*c) % n)


def minus(x, y, n):
    return ((x[0] - y[0]) % n, (x[1] - y[1]) % n)


def powered(trace, clock, n):
    two = (fmpz(2), fmpz(0))
    left, right = two, trace
    for bit in bin(clock)[2:]:
        mid = minus(multiply(left, right, n), trace, n)
        if bit == "0":
            left, right = minus(multiply(left, left, n), two, n), mid
        else:
            left, right = mid, minus(multiply(right, right, n), two, n)
    return left


def stream(n, center, scale, clock, width):
    c, h = center, scale
    den = c**4 - 20*h*c*c - 80*h*h
    guard = gcd(int(n), den)
    if guard != 1:
        return [], guard
    inv = pow(den, -1, int(n))
    initial = (fmpz(2*(c**4+80*h*h)*inv) % n, fmpz(24*h*c*c*inv) % n)
    step = powered(initial, clock, n)
    prev, cur = (fmpz(2), fmpz(0)), step
    entries = []
    for _ in range(width):
        entries.append(tuple(map(int,cur)))
        prev, cur = cur, minus(multiply(step,cur,n), prev,n)
    return entries, guard


def unique_entries(values, n):
    seen = set()
    unique = []
    for i, (a,b) in enumerate(values,1):
        key = (a,min(b,(-b)%n))
        if key not in seen:
            unique.append((i,a,b))
            seen.add(key)
    return unique


def factor_at(n, left, right):
    i,a,b = left
    j,c,d = right
    whole = False
    for name, v in (("same", b-d), ("conjugate", b+d)):
        f = gcd(n, (a-c)**2 - 5*v*v)
        if 1 < f < n:
            assert n % f == 0
            return {"i":i, "j":j, "orientation":name, "factor":str(f)}, whole
        whole |= f==n
    return None, whole


def tree(polynomials):
    levels = [polynomials]
    while len(levels[-1]) > 1:
        level = levels[-1]
        levels.append([level[k]*level[k+1] if k+1<len(level) else level[k]
                       for k in range(0,len(level),2)])
    return levels


def remainder_resultant(poly, quad, entry, n):
    rem = poly%quad if poly.degree()>=2 else poly
    a,b = entry[1:]
    r0,r1 = int(rem[0]),int(rem[1])
    return (r0*r0+2*a*r0*r1+(a*a-5*b*b)*r1*r1)%n


def tree_scan(n, left_raw, right_raw):
    left, right = unique_entries(left_raw,n), unique_entries(right_raw,n)
    ctx = fmpz_mod_poly_ctx(n)
    def quad(row):
        _,a,b=row
        return ctx([(a*a-5*b*b)%n,(-2*a)%n,1])
    ltree = tree([quad(w) for w in left])
    rtree = tree([quad(w) for w in right])
    residues = [rtree[-1][0] % ltree[-1][0]]
    for level in reversed(ltree[:-1]):
        residues = [residues[i//2] % poly for i,poly in enumerate(level)]
    resultants = [remainder_resultant(w,f,row,n) for w,f,row in zip(residues,ltree[0],left,strict=True)]
    total = 1
    for w in resultants:
        total=total*w%n
    global_gcd = gcd(total,n)
    receipt={"unique_left":len(left),"unique_right":len(right),"batch_gcd":str(global_gcd),
             "left_candidates":0,"verified_leaf_pairs":0,"whole_modulus_leaf_pairs":0,"hit":None}
    if global_gcd==1:
        return receipt
    for row,no,poly in zip(left,resultants,ltree[0],strict=True):
        if gcd(no,n)==1:
            continue
        receipt["left_candidates"]+=1
        stack=[(len(rtree)-1,0)]
        while stack:
            depth,pos=stack.pop()
            if gcd(remainder_resultant(rtree[depth][pos],poly,row,n),n)==1:
                continue
            if depth:
                children=rtree[depth-1]
                if 2*pos+1<len(children):
                    stack.append((depth-1,2*pos+1))
                stack.append((depth-1,2*pos))
                continue
            receipt["verified_leaf_pairs"]+=1
            hit,whole=factor_at(n,row,right[pos])
            receipt["whole_modulus_leaf_pairs"]+=whole
            if hit:
                receipt["hit"]=hit
                return receipt
    return receipt


def literal_first(n, left, right):
    for i, x in enumerate(left,1):
        for j,y in enumerate(right,1):
            h,_=factor_at(n,(i,*x),(j,*y))
            if h:
                return h
    return None


def search(n, width=WIDTH, literal=False):
    if n<7 or not n%2 or width<1:
        raise ValueError("expected an odd modulus of at least 7 and a positive width")
    start, wall=process_time(),perf_counter()
    clock=(n**4-1)*SMOOTH
    scales={}
    for scale in (1,3):
        t=process_time()
        streams=[stream(fmpz(n),c,scale,clock,width) for c in CENTERS]
        guards=[g for _,g in streams]
        out={"setup_gcds":list(map(str,guards)),"width":width}
        if all(g==1 for g in guards):
            left,right=[s for s,_ in streams]
            single=None
            for c,vals in zip(CENTERS,(left,right),strict=True):
                for i,(a,b) in enumerate(vals,1):
                    for target in (-2,2):
                        g=gcd(n,(a-target)**2-5*b*b)
                        if 1<g<n and single is None:
                            single={"center":c,"i":i,"target":target,"factor":str(g)}
            out["single"]=single
            out["base_traces"]=[[str(x) for x in v[0]] for v in (left,right)]
            out["section"]=tree_scan(n,left,right)
            if literal:
                direct=literal_first(n,left,right)
                assert out["section"]["hit"]==direct
                out["literal_first_checked"]=True
        out["cpu_s"]=process_time()-t
        scales[str(scale)]=out
    return {"n":str(n),"width":width,"clock_bits":clock.bit_length(),"scales":scales,
            "cpu_s":process_time()-start,"wall_s":perf_counter()-wall}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("n",type=int)
    ap.add_argument("--width",type=int,default=WIDTH)
    ap.add_argument("--literal",action="store_true")
    args=ap.parse_args()
    print(json.dumps(search(args.n,args.width,args.literal),separators=(",",":")))
