"""N-only candidate selection and deterministic paired arithmetic."""
import argparse
import collections
import hashlib
import json
import math
from pathlib import Path

from sympy import Matrix, ZZ, factorint, isprime
from sympy.matrices.normalforms import smith_normal_form

from paired_forms import arm as compare_words, lift

SLOTS = 20
WIDTH = 8


def crt(a, m, b, n):
    return a + m * ((b - a) * pow(m, -1, n) % n)


def make_anchor(N, M, recycled, previous, earlier_labels):
    bound = math.isqrt(N)
    ell = 1
    if recycled and previous is not None:
        candidates = [p for p, a in previous["factors"] if 3 < p <= bound and math.gcd(p, 6*M) == 1]
        if candidates:
            ell = max(candidates, key=lambda p: (p in earlier_labels, p))
    power, exponent = 1, 0
    while 3 * power * ell <= bound:
        power *= 3
        exponent += 1
    r = 0
    if exponent:
        r = lift(M, 3, exponent)
        r = min(r, power-r)
    if ell != 1:
        r = crt(r, power, -previous["t"] % ell, ell)
    u = ell * power
    assert r*r % u == -M % u
    t0 = next(r + i*u for i in range(6) if math.gcd(((r+i*u)**2+M)//u, 6) == 1)
    data = []
    if exponent:
        data.append((3, exponent))
    if ell != 1:
        data.append((ell, 1))
    return dict(u=u,r=r,t0=t0,recycled_prime=ell if ell!=1 else None,factors=data)


def acquire(N, M, recycled):
    previous = None
    labels, before_previous = {3}, set()
    cursors = collections.Counter()
    selected_t = set()
    slots = []
    for step in range(SLOTS):
        anchor = make_anchor(N, M, recycled, previous, before_previous)
        u,r,t0 = (anchor[k] for k in ('u','r','t0'))
        start = cursors[u,r]
        cursors[u,r] += WIDTH
        records, eligible = [], []
        for j in range(start,start+WIDTH):
            t = t0+6*u*j
            v, rem = divmod(t*t+M, u)
            assert rem == 0
            g = math.gcd(t,N)
            item = dict(j=j,t=t,v=v,direct_gcd=g)
            if not 1<v<N:
                item['skip']='size'
            elif math.gcd(v,6*u*M)!=1:
                item['skip']='cofactor_gcd'
            elif t in selected_t:
                item['skip']='previous_t'
            else:
                fac = sorted((int(p),int(e)) for p,e in factorint(v).items())
                assert math.prod(p**e for p,e in fac)==v and all(isprime(p) for p,e in fac)
                item.update(factors=fac,score=[sum(e%2 for p,e in fac if p not in labels),
                                              sum(p not in labels for p,e in fac),v,j])
                eligible.append(item)
            records.append(item)
        chosen = min(eligible,key=lambda x:x['score']) if eligible else None
        slots.append(dict(step=step,anchor=anchor,candidates=records,selected=chosen['j'] if chosen else None))
        before_previous = labels.copy()
        previous = chosen
        if chosen:
            selected_t.add(chosen['t'])
            labels.update(p for p,_ in anchor['factors']+chosen['factors'])
    return slots


def left_kernel_mod2(matrix):
    """XOR elimination retaining a certificate in original row coordinates."""
    pivots = {}
    dependencies = []
    for i,row in enumerate(matrix):
        b = sum((v%2)<<j for j,v in enumerate(row))
        c = 1<<i
        while b:
            pivot = b.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = (b,c)
                break
            bb,cc = pivots[pivot]
            b,c = b^bb,c^cc
        if not b:
            dependencies.append([j for j in range(i+1) if (c>>j)&1])
    return len(pivots),dependencies


def analyze(N,M,slots):
    rows, marks, bank, labels, step_ids = [], [], [], set(), []
    for slot in slots:
        j=slot['selected']
        if j is None:continue
        w=next(x for x in slot['candidates'] if x['j']==j)
        t=w['t']
        fac=sorted(slot['anchor']['factors']+w['factors'])
        assert math.prod(p**e for p,e in fac)==t*t+M
        row={}
        denom=1
        for p,e in fac:
            residue=-t%p
            assert 0<residue<p and residue*residue%p==-M%p and math.gcd(p,N)==1
            positive=2*residue<p
            row[p]=e if positive else -e
            if not positive:denom*=p**e
            if p not in labels:
                labels.add(p)
                if len(bank)<32:bank.append(p)
        rows.append(row)
        marks.append(t*pow(denom,-1,N)%N)
        step_ids.append(slot['step'])
    ps=sorted(labels)
    R=[[v.get(p,0) for p in ps] for v in rows]
    rank2,basis=left_kernel_mod2(R)
    smith_matrix=smith_normal_form(Matrix(R),domain=ZZ) if R else Matrix.zeros(0,0)
    smith=[abs(int(smith_matrix[i,i])) for i in range(min(smith_matrix.shape)) if smith_matrix[i,i]]
    assert rank2==sum(x%2 for x in smith)
    halves=[]
    for support in basis:
        v=[sum(R[i][j] for i in support) for j in range(len(ps))]
        assert all(x%2==0 for x in v)
        word=[x//2 for x in v]
        norm=math.prod(pow(p,y,N) for p,y in zip(ps,word))%N
        scalar=math.prod(marks[i] for i in support)%N
        z=scalar*pow(norm,-1,N)%N
        assert z*z%N==1
        cuts=[math.gcd(z-1,N),math.gcd(z+1,N)]
        halves.append(dict(slot_ids=[step_ids[i] for i in support],word=word,scalar=scalar,
                           norm_mod_N=norm,root=z,gcds=cuts,mixed=any(1<x<N for x in cuts)))
    comps=compare_words(N,M,bank)
    return dict(step_ids=step_ids,prime_columns=ps,rows=R,marks=marks,smith=smith,rank2=rank2,
                two_saturation_index=math.prod(s&-s for s in smith),halves=halves,
                bank=bank,word_result=comps)


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('N',type=int)
    args.add_argument('mode',choices=['ordinary','recycle'])
    a=args.parse_args()
    N=a.N;M=N*(1 if N%3==2 else 2)
    slots=acquire(N,M,a.mode=='recycle')
    print(json.dumps(dict(N=N,M=M,mode=a.mode,slots=slots,analysis=analyze(N,M,slots)),
                     separators=(',',':')))
