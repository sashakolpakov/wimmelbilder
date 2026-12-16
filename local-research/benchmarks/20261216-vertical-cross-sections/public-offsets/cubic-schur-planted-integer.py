"""Fixed public integer determinant library. Only n is an arithmetic input."""
from math import gcd
from time import process_time
import json,sys

def run(n):
    start=process_time()
    # Multiplication by -1+8X+4X² in the fixed basis of the cubic.
    rows=[(1,0,0)]
    for _ in range(128):
        a,b,c=rows[-1]
        rows.append((-a-12*b-24*c,8*a+11*b+12*c,4*a+8*b+11*c))
    positives=[];probe=0
    for j in range(2,129):
        for i in range(1,j):
            probe+=1
            g=gcd(n,rows[i][1]*rows[j][2]-rows[i][2]*rows[j][1])
            if 1<g<n:positives.append(dict(i=i,j=j,g=str(g),probe=probe))
    return dict(n=str(n),hits=positives,count=probe,cpu_s=process_time()-start)
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]))))
