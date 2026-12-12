"""Known factors are used only by paired graders and a deliberate window-repair fixture."""
from collections import Counter
from itertools import product
from random import Random
import json
from flint import acb, arb, ctx
from sampler import circle, compile_paths, distribution, draw, fresh_prime, split_modes, Ticket, true_index


def bank(n, kind):
    def carrier(path):
        if len(path)==2:
            return None
        if not path:
            return 1
        return {"units": n+2, "opposite": n+1, "repeat": 1}[kind] * (-1 if path[0] else 1)
    def report(C,path):
        u=C//7 + 2
        if kind=="opposite":
            return ((n+1)*u%C if not path else u), bool(path and path[0])
        if kind=="repeat":
            return (u if not path else u+n), not path
        return (C//16 if not path else (-3 if path[0] else 2*(C//16))), bool(path)
    return carrier, report


def direct(p,C,carriers,report):
    s=(p-1)//2
    inv=pow(p,-1,C)
    accum=[arb(0) for _ in range(4)]
    values={}
    for i in range(s-1):
        for j in range(s):
            for pos,path in enumerate(product((0,1),repeat=2)):
                prob=arb(1)
                for k,bit in enumerate(path):
                    partial=path[:k]
                    r,sine=report(C,partial)
                    index=carriers(partial)*(r-2*(i-j))*inv%C
                    if index not in values:
                        values[index]=circle(index,C)
                    trig=values[index].imag if sine else values[index].real
                    prob*=((1+trig) if bit else (1-trig))/2
                accum[pos]+=prob
    return [x/(s*(s-1)) for x in accum]


def grade(n,p,kind,seed,raw=False):
    carrier,report=bank(n,kind)
    C,label,stats=draw(n,carrier,report,rng=Random(seed))
    replay=Random(seed)
    assert fresh_prime(n,replay)[0]==C
    paths=compile_paths(C,carrier,report)
    ticket=Ticket(replay,2*n.bit_length()+len(paths).bit_length()+22)
    assert label==paths[true_index(p,C,paths,ticket)][0]
    if raw:
        for actual,expect in zip(distribution(p,C,paths),direct(p,C,carrier,report)):
            assert actual.overlaps(expect) and (actual-expect).abs_upper()<arb(2)**-140
    return stats


def run():
    small=Counter()
    comparisons=0
    for n,p in [(25,5),(35,5),(49,7),(77,7),(125,5),(143,11),(385,5)]:
        for kind in ("units","opposite","repeat"):
            for seed in (377,435):
                stats=grade(n,p,kind,seed,True)
                small[stats['branch']]+=1
                comparisons+=4
    # Demonstrate the exact repair and public exits on precommitted carriers.
    # At these sizes the ticket tolerance can force exact native evaluation.
    p=199
    n=p*227
    repair=grade(n,p,"units",377)
    p=664613997892457936451903530140184963
    n=p*996920996838686904677855295210326351
    public={}
    for kind,seed in [("units",377),("opposite",435),("repeat",911)]:
        public[kind]=grade(n,p,kind,seed)
        assert public[kind]['branch']=="public"
    rng=Random(377)
    C,_=fresh_prime(n,rng)
    bad=0
    for second in (n+1,1):
        carr=lambda path: None if len(path)==2 else (second if path else 1)
        rep=lambda C,path: ((C//4) if second!=1 else (4 if path else 2),False)
        paths=compile_paths(C,carr,rep)
        try:
            split_modes(n,C,paths,1)
        except ValueError as exc:
            assert str(exc)=="unprotected nonunit character"
            bad+=1
    assert bad==2
    return dict(small_compared=comparisons,small_paths=dict(small),medium_repair=repair,
                native_bits=n.bit_length(),large=public,excluded=bad)


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
