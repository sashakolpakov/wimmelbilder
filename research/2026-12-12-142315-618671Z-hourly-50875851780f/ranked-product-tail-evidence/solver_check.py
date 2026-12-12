from math import isqrt
from triangle_fiber import solve
import json


def oracle(n,a,b,F,offset,M):
    (s,t),(h,j) = M
    determinant = s*j-t*h
    answer = set()
    for d in range(1,isqrt(n)+1):
        if n%d:
            continue
        for u,v in [(d,n//d),(n//d,d)]:
            if b*u + a*v > F:
                continue
            U,V=u-offset[0],v-offset[1]
            if (j*U-t*V)%determinant == (s*V-h*U)%determinant == 0:
                answer.add((u,v))
    return sorted(answer)


charts=[((0,0),((1,0),(0,1))),((4,-2),((2,3),(1,2))),
        ((1,1),((2,0),(0,3))),((3,-5),((2,3),(4,1)))]
stats=dict(fibers=0,empty=0,returned_pairs=0,lines=0)
for n in range(1,101):
    for a,b in [(1,1),(2,3),(5,2),(6,9)]:
        for j in [-1,0,1,8,25]:
            F=isqrt(4*a*b*n)+j
            for offset,matrix in charts:
                obtained,lines=solve(n,a,b,F,offset,matrix)
                assert obtained==oracle(n,a,b,F,offset,matrix)
                stats['fibers']+=1
                stats['empty']+=int(not obtained)
                stats['returned_pairs']+=len(obtained)
                stats['lines']+=lines
assert solve(35,1,1,-12)==([],0)

m=(1<<256)+1
Z=1<<128
large=[]
for j in (0,1,2,169,170):
    t=isqrt(j)
    expected=sorted(set([(m-t,m+t),(m+t,m-t)])) if t*t==j else []
    for matrix in (((1,0),(0,1)),((Z+1,Z),(1,1))):
        result,lines=solve(m*m-j,1,1,2*m,(0,0),matrix)
        assert result==expected
        large.append(dict(j=j,lines=lines,pairs=len(result),skew=bool(matrix[0][1])))
print(json.dumps(dict(small=stats,large=large),indent=2,sort_keys=True))
