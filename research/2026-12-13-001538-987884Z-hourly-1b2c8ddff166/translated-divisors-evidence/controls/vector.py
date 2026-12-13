"""Public factor-or-no-relation check on a supplied sparse integer vector."""
from math import gcd


def normalize(n,entries):
    vector={}
    for a,m in entries:
        a%=n
        vector[a]=vector.get(a,0)+m
    return {a:m for a,m in vector.items() if m}


def factor_or_certificate(n,entries):
    assert n>1 and n%2
    vector=normalize(n,entries)
    if not vector:
        return {"kind":"zero","gcd_calls":0}
    total=sum(vector.values())
    if total:
        return {"kind":"no_relation","certificate":"infinity","total":total,"gcd_calls":0}
    a=min(x for x,m in vector.items() if m>0)
    calls=0
    for b in sorted(x for x,m in vector.items() if m<0):
        g=gcd(n,a-b)
        calls+=1
        if 1<g<n:
            return {"kind":"factor","factor":g,"positive_address":a,
                    "negative_address":b,"gcd_calls":calls}
        assert g==1  # Duplicate addresses have already been combined.
    return {"kind":"no_relation","certificate":"positive_native_rows",
            "positive_address":a,"gcd_calls":calls}
