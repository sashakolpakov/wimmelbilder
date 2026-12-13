import json
from fractions import Fraction
from math import ceil,gcd,isqrt
import numpy as np
from check import density


def signed(z,n):
    z %= n
    return z if 2*z<=n else z-n


def next_unit(v,n):
    while gcd(v,n)!=1: v+=1
    return v%n


def short(n,H,v,beta):
    B=ceil(Fraction(16)/beta)
    # For B a power of two, (2B).bit_length()=1+log2(2B).
    D=ceil(Fraction((2*B).bit_length()*n,H)/beta)
    for b in range(1,B+1):
        z=signed(b*v,n)
        if abs(z)<=D:
            return b,z,D
    return None


def neg_ceil_div(a,b):
    return -((-a)//b)


def progressions(n,first,H,v,J,length,b,z):
    assert (b*v-z)%n==0
    out=[]
    for shift in range(min(H,b)):
        base=first+shift
        N=(H-1-shift)//b+1
        start=(v*base-J)%n
        if z<0: start+=z*(N-1)
        step=abs(z)
        if not step:
            if start%n<length:out.append((base,b,N))
            continue
        end=start+step*(N-1)
        for winding in range(start//n,end//n+1):
            lo=max(0,neg_ceil_div(n*winding-start,step))
            hi=min(N,neg_ceil_div(n*winding+length-start,step))
            if lo>=hi:continue
            if z<0:lo,hi=N-hi,N-lo
            out.append((base+b*lo,b,hi-lo))
    return out


def kernel(n,M):
    x=np.arange(n)
    v=np.empty(n)
    v[0]=M/n
    v[1:]=np.sin(np.pi*M*x[1:]/n)**2/(n*M*np.sin(np.pi*x[1:]/n)**2)
    assert abs(v.sum()-1)<1e-8
    return v


def small():
    n=1009*1013
    beta=Fraction(1,8)
    M=ceil(Fraction(8)/(beta*beta))
    f,_=density(n)
    k=kernel(n,M)
    cumulative=np.r_[0,np.cumsum(np.r_[k,k])]
    shift=np.arange(n)
    tail=k[np.minimum(shift,n-shift)>n*float(beta)].sum()
    results=[]
    for K in (4,16,64):
        out=dict(K=K,resonant=0,dispersed=0,max_pieces=0,enumerated_AP_sites=0,actual_joint_tv=0.,max_collar_fraction=0.,max_source_error=0.)
        for i in range(K):
            first,end=i*n//K,(i+1)*n//K
            H=end-first
            v=next_unit((i+1,314159*n//1000000+i*i+17,(n+1)//2+i)[i%3],n)
            J=(7921*i+11)%n
            length=n*(2+i%4)//7
            x=np.arange(first,end)
            y=(v*x-J)%n
            hard=y<length
            candidate=short(n,H,v,beta)
            if candidate:
                out['resonant']+=1
                b,z,D=candidate
                runs=progressions(n,first,H,v,J,length,b,z)
                assert len(runs)<=2*b+H*abs(z)//n+1
                sites=np.zeros(H,dtype=bool)
                for start,step,count in runs:
                    idx=start-first+np.arange(count)*step
                    assert np.all((idx>=0)&(idx<H)) and not sites[idx].any()
                    sites[idx]=True
                assert np.array_equal(sites,hard)
                out['enumerated_AP_sites']+=int(sites.sum())
                out['max_pieces']=max(out['max_pieces'],len(runs))
            else:
                out['dispersed']+=1
                B=ceil(Fraction(16)/beta)
                D=ceil(Fraction((2*B).bit_length()*n,H)/beta)
                assert all(abs(signed(b*v,n))>D for b in range(1,B+1))
                right=(-y)%n
                softened=cumulative[right+length]-cumulative[right]
                distance=np.minimum(np.minimum(y,n-y),np.minimum((y-length)%n,(length-y)%n))
                collar=(distance<=float(beta)*n).mean()
                err=np.abs(hard-softened).mean()
                assert err<=collar+tail+1e-8
                out['max_source_error']=max(out['max_source_error'],float(err))
                out['max_collar_fraction']=max(out['max_collar_fraction'],float(collar))
                out['actual_joint_tv']+=float(abs(f[first:end]@(hard-softened)))
        for key,val in out.items():
            if isinstance(val,float):out[key]=round(val,10)
        results.append(out)
    return results


def large():
    n=(2**61-1)*(2**89-1)
    K=2**60
    H=n//K
    beta=Fraction(1,256)
    values=(5,314159*n//1000000,(isqrt(5*n*n)-n)//2)
    out=[]
    for v in values:
        v=next_unit(v,n)
        answer=short(n,H,v,beta)
        row=dict(n=n,K=K,v=v,short=answer)
        if answer:
            b,z,_=answer
            frac=progressions(n,0,H,v,11,n//3,b,z)
            row.update(pieces=len(frac),positive_sites=sum(c for _,_,c in frac))
        out.append(row)
    return out


if __name__=='__main__':
    print(json.dumps(dict(small=small(),large=large()),sort_keys=True,indent=2))
