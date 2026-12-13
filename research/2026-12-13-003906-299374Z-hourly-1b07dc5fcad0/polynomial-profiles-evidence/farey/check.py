from collections import Counter
from math import gcd, isqrt
import json
from farey import block_screen, scan_coefficients, search


def direct_bound(n,H,z):
    return min((n//g for j in range(H) if j!=z
                and 1<(g:=gcd(n,z-j))<n),default=n+1)


def grade(n,H,z,D,factor,bound):
    true=bound<=min(n-1,D)
    if factor is None:
        assert not true,(n,H,z,D,bound)
        return "valid_clear"
    assert 1<factor<n and n%factor==0
    return "factor_with_hit" if true else "factor_without_hit"


def fixtures():
    counts=Counter()
    paths=Counter()
    af=0
    for n in (9,15,21,25,27,35,49,55,77):
        Ds=sorted({0,1,2,3,isqrt(n),n//3,n//2,n-1,n,n+1})
        for H in range(n+1):
            for z in range(n):
                bound=direct_bound(n,H,z)
                if H in (0,1,n//3,n) and z in (0,1,n//2,n-1):
                    # Pull a physically translated AP back to the index coordinate.
                    stride=2
                    offset=n//3
                    site=(offset+stride*z)%n
                    physical=[(offset+stride*j)%n for j in range(H)]
                    translated=min((n//g for y in physical if site!=y and
                                    1<(g:=gcd(n,site-y))<n),default=n+1)
                    assert translated==bound
                    af+=1
                for D in Ds:
                    factor,stats=search(n,H,z,D)
                    counts[grade(n,H,z,D,factor,bound)]+=1
                    paths[stats["path"]]+=1
    return dict(outcomes=counts,branches=paths,affine_checks=af)


def blocks():
    cases=[(35,1,4,[0]),(35,1,5,[3]),(35,1,8,[0]),
           (35,-1,4,[2,2]),(35,-2,5,[9,9,9]),
           (49,1,14,[1]),(49,-1,16,[0]),(49,3,4,[0,0])]
    rows=[]
    for n,step,length,starts in cases:
        stats=dict(zero_blocks=0,whole_blocks=0)
        expected={g for a in starts for k in range(length)
                  if 1<(g:=gcd(n,a+step*k))<n}
        g=block_screen(n,step,length,starts,stats)
        assert g is None if not expected else g is not None and 1<g<n and n%g==0
        rows.append([n,step,length,starts,g,stats])
    zc=[]
    for B in (2,8):
        stats=dict(path="",zero_blocks=0,whole_blocks=0)
        g=scan_coefficients(77,20,B,0,1,stats)
        assert stats["path"]=="long_step_zero" and g==(7 if B==8 else None)
        zc.append([B,g])
    return {"panels":rows,"zero_step":zc}


def spots():
    results=[]
    for p,q in ((1009,1013),(10007,10009),(2**61-1,2**89-1)):
        n=p*q
        trials=[(1,0,1),(27,13,isqrt(n//27)),(63,n//2,isqrt(n//63)),(255,n//3,3*isqrt(n//255)),
                (121,n//5+17,12*isqrt(n//121)),(127,q+3,p),(127,q+3,p-1),
                (255,2*q+254,p),(256,n-1,64)]
        for H,z,D in trials:
            bound=direct_bound(n,H,z)
            factor,stats=search(n,H,z,D)
            outcome=grade(n,H,z,D,factor,bound)
            results.append({"n":n,"H":H,"z":z,"D":D,"factor":factor,
                            "outcome":outcome,"path":stats["path"],
                            "box_points":stats["box_points"],
                            "block_length":stats["block_length"],
                            "block_starts":stats["block_starts"]})
    return results


if __name__=="__main__":
    print(json.dumps({"exhaustive":fixtures(),"blocks":blocks(),"larger":spots()},indent=2,sort_keys=True))
