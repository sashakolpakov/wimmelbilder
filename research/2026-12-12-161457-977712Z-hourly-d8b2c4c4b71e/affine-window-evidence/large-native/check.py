"""Extreme integer half cells across a complete finite conditional support."""
import json
from hashlib import sha256

p=664613997892457936451903530140184963
q=996920996838686904677855295210326351
n=p*q
m=(1<<521)-1
assert m>256*n*n
s=(p-1)//2
ceil=lambda a,b:-((-a)//b)
rows=[]
reconstructed=1
for j in range(2,n.bit_length()+1):
    hden=1<<j
    mid=(m+hden//2)//hden
    lo=ceil(m*(8*n-1),hden*8*n)
    hi=ceil(m*(8*n+1),hden*8*n)-1
    assert 0<=lo<=mid<=hi<m
    for a,b in ((mid,mid),(lo,hi)):
        half_min=2*q*(a-2*(s-2))//m
        half_max=2*q*(b+2*(s-1))//m
        assert half_min==half_max
        assert half_min%2 == ((q>>(j-1))&1)
        rows.append([j,a,b,half_min])
    reconstructed |= (half_min%2)<<(j-1)
assert reconstructed==q and n//reconstructed==p
print(json.dumps({"native_bits":n.bit_length(),"pad_prime_bits":m.bit_length(),
                  "singleton_half_tests":n.bit_length()-1,"interval_half_tests":n.bit_length()-1,
                  "least_admitted_residue_count":min(b-a+1 for _,a,b,_ in rows[1::2]),
                  "full_cofactor_reconstructed":True,
                  "extrema_digest":sha256(str(rows).encode()).hexdigest()},sort_keys=True,indent=2))
