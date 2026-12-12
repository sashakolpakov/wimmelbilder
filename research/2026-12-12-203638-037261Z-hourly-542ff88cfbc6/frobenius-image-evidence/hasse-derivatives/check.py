#!/usr/bin/env python3
from fractions import Fraction
from math import comb,gcd
import json

FIXTURES=(35,45,75,77,125,143,221,323,343,437,667,899,1517)
def factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

def trim(a):
    while a and not a[-1]:a.pop()
    return a

def divrem(a,b,p):
    a=trim(a[:]);b=trim(b[:]);assert b
    inv=pow(b[-1],-1,p);q=[0]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b):
        k=len(a)-len(b);c=a[-1]*inv%p;q[k]=c
        for j,v in enumerate(b):a[k+j]=(a[k+j]-c*v)%p
        trim(a)
    return trim(q),a

def pgcd(a,b,p):
    while b:a,b=b,divrem(a,b,p)[1]
    inv=pow(a[-1],-1,p)
    return [x*inv%p for x in a]

def derivative(a,p):return trim([(i*a[i])%p for i in range(1,len(a))])
def value(a,z,p):
    out=0
    for c in reversed(a):out=(out*z+c)%p
    return out

def order_minus_one(a,p):
    a=trim(a[:]);order=0
    while a and value(a,-1,p)==0:
        a,r=divrem(a,[1,1],p);assert not r;order+=1
    return order

def log_jet(c,d,n):
    assert c[0]==1
    r=[]
    for k in range(d):r.append(((k+1)*c[k+1]-sum(c[i]*r[k-i] for i in range(1,k+1)))%n)
    return r

rows=[];native_count=jet_count=0
for n in FIXTURES:
    ps=factors(n);m=(n-1)//2
    coeff=[comb(m,k)**2 for k in range(m+1)]
    d=min(16,ps[0]-1)
    universal=[]
    for k in range(d+1):
        c=Fraction(comb(2*k,k)**2,16**k)
        assert gcd(c.denominator,n)==1
        universal.append(c.numerator*pow(c.denominator,-1,n)%n)
    actual=[c%n for c in coeff[:d+1]]
    assert actual==universal
    assert log_jet(actual,d,n)==log_jet(universal,d,n)
    jet_count+=d
    natives=[]
    for p in ps:
        a=[c%p for c in coeff];b=derivative(a,p);g=pgcd(a,b,p)
        den,r=divrem(a,g,p);assert not r
        num,r=divrem(b,g,p);assert not r
        s=(p-1)//2;native=[comb(s,k)**2%p for k in range(s+1)]
        assert pgcd(native,derivative(native,p),p)==[1]
        assert den==native and num==derivative(native,p)
        finite=None
        if p%4==1:
            finite=value(num,-1,p)*pow(value(den,-1,p),-1,p)%p
            assert finite==pow(4,-1,p)
        else:assert value(den,-1,p)==0 and value(num,-1,p)!=0
        natives.append({'p':p,'reduced_denominator_degree':len(den)-1,
          'D_order_at_minus_one':order_minus_one(a,p),
          'Dprime_order_at_minus_one':order_minus_one(b,p),
          'native_log_value_at_minus_one':finite,'native_has_simple_pole':p%4==3})
        native_count+=1
    failed=next(k for k in range(1,m+1) if gcd(k,n)>1)
    assert failed==ps[0]
    rows.append({'n':n,'m':m,'universal_log_jet_coefficients':d,
       'first_nonunit_recurrence_denominator':failed,'its_gcd':gcd(failed,n),'native_reference':natives})
print(json.dumps({'scope':'Reduced rational function and bounded-jet grades, not an acquired native Hasse evaluator.',
 'fixtures':rows,'totals':{'inputs':len(rows),'native_reductions':native_count,'universal_log_jet_coefficients':jet_count},'status':'PASS'},sort_keys=True,indent=2))
