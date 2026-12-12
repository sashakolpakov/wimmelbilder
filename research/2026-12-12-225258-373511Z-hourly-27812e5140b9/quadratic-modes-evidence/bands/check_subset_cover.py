"""Memoized derivative-subset cover. Uses the Arb and tick primitives of the recursive replay."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from check_binary_mode_cover import Cover, arb, gaps, lower_integer, merge, upper_integer


def inspect(n, original):
    worker = Cover(n,original)
    k, top = len(original), worker.max_tick
    boxes = [(0,0),(top,top)]
    total_crossings = new_roots = 0
    for size in range(2,k+1):
        for support in combinations(range(k),size):
            removed = set(range(k)).difference(support)
            terms = []
            for i in support:
                a, c, s = original[i]
                for j in removed:
                    c *= a-original[j][0]
                terms.append((a,c,s))
            cross = []
            for ti,tj in combinations(terms,2):
                pos = (worker.log_coefficient(tj)-worker.log_coefficient(ti))*worker.scale/(ti[0]-tj[0])
                if pos >= -2 and pos <= top+2:
                    left,right = lower_integer(pos)-1,upper_integer(pos)+1
                    assert right-left <= 5
                    cross.append((max(0,left),min(top,right)))
            total_crossings += len(cross)
            before = merge(boxes+cross)
            located = []
            for a,b in gaps(0,top,before):
                if b-a <= 2*k+4:
                    continue  # both boundaries acquire a halo
                t = arb(a+b)/(2*worker.scale)
                logs = [worker.log_size(term,t) for term in terms]
                j = max(range(len(terms)), key=lambda i:logs[i].mid())
                assert all(i == j or logs[j]>logs[i] for i in range(len(logs)))
                def sign_at(tick):
                    v = worker.scaled_value(terms,tick,j)
                    if v > worker.delta:
                        return 1
                    if v < -worker.delta:
                        return -1
                    assert abs(v)<2*worker.delta
                    return 0
                left, right = sign_at(a), sign_at(b)
                if not left or not right or left == right:
                    continue
                # Opposite signs certify an actual root in this open gap.
                while b-a > 2*k+4:
                    mid=(a+b)//2
                    sign = sign_at(mid)
                    if not sign:
                        a,b = max(a,mid-k-1), min(b,mid+k+1)
                        break
                    if sign == left:
                        a=mid
                    else:
                        b=mid
                located.append((a,b))
            assert len(located) <= size-1
            new_roots += len(located)
            boxes=merge([(max(0,a-k-3),min(top,b+k+3)) for a,b in before]+located)
    # A singleton already has normalized absolute value one throughout.
    if k == 1:
        boxes=[]
    candidates=set()
    for a,b in boxes:
        left=(worker.ln2*a/worker.scale).exp()
        right=(worker.ln2*b/worker.scale).exp()
        candidates.update(range(max(2,lower_integer(left)),min(n-1,upper_integer(right))+1))
    return sorted(candidates), dict(boxes=len(boxes),crossings=total_crossings,
                                   sign_changing_gaps=new_roots,guard_bits=worker.places)


def main():
    reference=json.loads(Path(__file__).with_name("binary-results.json").read_text())
    rows=[]
    for item in reference["fixtures"]+reference["exact_grid_controls"]:
        n=item["n"]
        terms=[tuple(t) for t in item["terms"]]
        candidates, result=inspect(n,terms)
        assert all(x in candidates for x in item["targets"])
        if item["brute"]:
            for x in range(2,n):
                values=[c*n**s*Fraction(x)**a for a,c,s in terms]
                if abs(sum(values))*(1<<result["guard_bits"]) <= max(map(abs,values)):
                    assert x in candidates
        result.update(name=item["name"],candidates=len(candidates),
                      verified_divisors=[x for x in candidates if n%x == 0])
        rows.append(result)
    print(json.dumps(rows,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
