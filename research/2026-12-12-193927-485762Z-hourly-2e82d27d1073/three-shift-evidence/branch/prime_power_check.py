"""Reference for split and unramified nonsplit local components at prime powers."""
from collections import Counter
from itertools import product
import json
from math import prod
from check import Algebra, Factor, basis, columns, identity, vec

MODULI = (121,13,289)
N = prod(MODULI)


def glue(parts):
    total = 0
    for value,m in zip(parts,MODULI):
        complement = N//m
        total += value*complement*pow(complement,-1,m)
    return total%N


D = glue((4,1,3))


def pair(a,b,root,m):
    return ((a+b)*pow(2,-1,m)%m, (a-b)*pow(2*root,-1,m)%m)


def build():
    b,inv=basis(4,N)
    def multiply(x,y):
        out=[]
        for i in (0,2):
            a,k=x[i:i+2]; c,l=y[i:i+2]
            out.extend(((a*c+D*k*l)%N,(a*l+c*k)%N))
        return out
    table=[[vec(inv,multiply(a,c),N) for c in columns(b)] for a in columns(b)]
    return Algebra(N,table,vec(inv,[1,0,1,0],N)),b,inv


def element(x,y,z,inv):
    locals_=[]
    for values,root,m in ((x,2,121),(y,1,13)):
        locals_.append(list(pair(*values[:2],root,m))+list(pair(*values[2:],root,m)))
    # A live nonsplit coordinate is the nonconstant unit T times the supplied value.
    locals_.append([0,z[0],0,z[1]])
    return vec(inv,[glue(t) for t in zip(*locals_)],N)


def support(e,b):
    raw=vec(b,e,N)
    out=[]
    for root,m in ((2,121),(1,13)):
        vals=[]
        for i in (0,2):
            vals.extend(((raw[i]+root*raw[i+1])%m,(raw[i]-root*raw[i+1])%m))
        out.append(vals)
    assert raw[1]%289==raw[3]%289==0
    out.append([raw[0]%289,raw[2]%289])
    return out


def main():
    assert all((i*i-3)%17 for i in range(17))
    alg,b,inv=build()
    counts=Counter()
    for a,c,k in product(range(16),range(16),range(4)):
        masks=[[int((mask>>i)&1) for i in range(r)] for mask,r in ((a,4),(c,4),(k,2))]
        h=element(*masks,inv)
        ranks=[sum(masks[0]),sum(masks[1]),2*sum(masks[2])]
        try:
            what,result=alg.branch(h)
        except Factor as error:
            g=error.args[0]
            assert 1<g<N and N%g==0
            counts['proper factor']+=1
            if len(set(ranks))!=1:
                counts['unequal-rank proper factor']+=1
            continue
        assert len(set(ranks))==1
        counts[what]+=1
        if what=='unit':
            assert alg.product(h,result)==alg.one and all(all(m) for m in masks)
        elif what=='zero':
            assert all(not any(m) for m in masks)
        else:
            sub,embed,_=result
            wantzero=what=='zero-part'
            expected=[[int((v==0)==wantzero) for v in mask] for mask in masks]
            assert support(vec(embed,sub.one,N),b)==expected
            assert sub.rank==min(ranks[0],4-ranks[0])
            for x in identity(sub.rank):
                assert sub.product(sub.one,x)==x
                for y in identity(sub.rank):
                    assert vec(embed,sub.product(x,y),N)==alg.product(vec(embed,x,N),vec(embed,y,N))
    assert sum(counts[k] for k in ('proper factor','unit','zero','zero-part','unit-part'))==1024
    assert counts['zero-part'] + counts['unit-part'] > 0
    interior=[]
    for component,idx in [(0,i) for i in range(4)]+[(2,i) for i in range(2)]:
        values=[[1]*4,[1]*4,[1]*2]
        values[component][idx]=11 if component==0 else 17
        try:
            alg.branch(element(*values,inv))
        except Factor as error:
            g=error.args[0]
            assert 1<g<N and N%g==0
            interior.append(g)
        else:
            raise AssertionError('intermediate native valuation missed')
    return dict(moduli=MODULI,quadratic_parameter=D,exhaustive=dict(counts),intermediate_factors=interior)


if __name__=='__main__':
    print(json.dumps(main(),indent=2,sort_keys=True))
