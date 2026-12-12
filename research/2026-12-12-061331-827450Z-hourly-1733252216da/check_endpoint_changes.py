"""Check native root changes across both orientations of every held numerical endpoint."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys


def check(row):
    from original_verifier import compose,canonical
    from public_zero_masks import root_of_product
    n=row['N']
    total=Counter()
    for group in row['groups']:
        d=group['D']; forms=list(map(tuple,group['classes'])); loc={f:i for i,f in enumerate(forms)}
        def mul(i,j):return loc[compose(forms[i],forms[j],d)]
        def inv(i):
            a,b,c=forms[i];return loc[canonical(a,-b,c)]
        signs={}
        one=forms[0]
        for cell in group['cells']:
            for f1 in cell['fibers']:
                for f2 in cell['fibers']:
                    if f1['t']!=f2['t']: continue
                    T=f1['T']; opposite=T!=f2['T']
                    if opposite:assert inv(T)==f2['T']
                    for gi in range(len(group['h_fiber'])):
                        for i,C in enumerate(f1['translators']):
                            for j,C2 in enumerate(f2['translators']):
                                S=mul(C2,inv(C))
                                if opposite:S=mul(S,T)
                                assert mul(S,S)==0
                                if S not in signs:
                                    A,B,F=forms[S]; k=0
                                    while math.gcd(A+B*k+F*k*k,n)>1:k+=1
                                    K=(A+B*k+F*k*k,B+2*F*k,F)
                                    z=root_of_product(K,[one],d,n)
                                    signs[S]=min(z,n-z)
                                r1,r2=f1['tags'][gi][i],f2['tags'][gi][j]
                                ratio=r2*pow(r1,-1,n)%n
                                assert min(ratio,n-ratio)==signs[S]
                                total['pairs']+=1
                                total['mixed']+=signs[S]!=1
                                if opposite and C2==mul(C,inv(T)):
                                    total['terminal_flip']+=1
                                    total['flip_mixed']+=signs[S]!=1
    return dict(N=n,**total)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('modules',type=Path);p.add_argument('record_files',type=Path,nargs='+')
    a=p.parse_args();sys.path.insert(0,str(a.modules.resolve()))
    print(json.dumps([check(r) for path in a.record_files for r in json.loads(path.read_bytes())],indent=2))
