"""Check arbitrary-center mixtures, local composite coefficients and two Gaussian formulas."""
from itertools import product
from math import ceil, prod
import json
import numpy as np
from flint import fmpz


def additive(x):
    return np.exp(2j*np.pi*x)


def symbol(n,m):
    return int(fmpz(int(n)).jacobi(m))


def local(q,nu,pcs):
    ans=1
    for p,a in pcs:
        pa=p**a
        k=nu*pow(q//pa,-1,pa)%pa
        if k%p**(a-1):return 0
        k//=p**(a-1)
        if a%2:
            ans*=symbol(-k,p) * (1 if p%4==1 else 1j) / np.sqrt(p)
        else:
            ans*=int(k==0)-1/p
    return ans


def check(mods,fac,centers):
    xs=np.arange(53,186,2)
    offsets=np.arange(-2,3)
    direct=[];formula=[];multipliers=[];err=0
    for i,(m,pcs) in enumerate(zip(mods,fac)):
        vals=np.array([symbol(n,m) for n in range(m)])
        brute=np.fft.fft(vals)/m
        tab=np.array([local(m,k,pcs) for k in range(m)])
        err=max(err,float(np.max(np.abs(tab-brute))))
        direct.append(brute);formula.append(tab)
        multipliers.append(np.array([((3*i+7*j)%9-4+1j*((5*i+3*j)%9-4))/8 for j in offsets]))
    row_sign=[-1,1];carrier=sum(c/m for c,m in zip(centers,mods));factored=additive(carrier*xs)
    for row,eta in enumerate(row_sign):
        terms=[]
        for delta in (0,1):
            val=np.ones(len(xs),dtype=complex)
            for i in range(3*row,3*row+3):
                m,c=mods[i],centers[i];frequencies=(offsets+c)%m
                local_coeff=formula[i][frequencies] if delta else frequencies==0
                val*= (multipliers[i]*local_coeff) @ additive(np.outer(offsets,xs)/m)
            terms.append(val)
        factored*=(terms[0]+eta*terms[1])/2
    # Separate direct Cartesian expansion, in global CRT/additive coordinates.
    I=prod(mods);cases=0;brute_total=0j
    for which in product(range(5),repeat=6):
        ks=[(c+j-2)%m for c,j,m in zip(centers,which,mods)]
        k=sum(n*(I//m) for n,m in zip(ks,mods))%I
        coef=prod(mult[j] for mult,j in zip(multipliers,which))/4
        for row,eta in enumerate(row_sign):
            inds=range(3*row,3*row+3)
            coef*=int(all(ks[i]==0 for i in inds))+eta*prod(direct[i][ks[i]] for i in inds)
        if abs(coef)>1e-19:
            cases+=1
            brute_total+=coef*sum(additive((xs*k%I)/I))
    packet_error=abs(brute_total-sum(factored));assert err<1e-8 and packet_error<1e-8
    dmean=[np.ones(len(xs)) for _ in range(2)];fmean=[np.ones(len(xs)) for _ in range(2)]
    local_err=0
    for i,(m,sig) in enumerate(zip(mods,(.5,3,17,1.25,6.5,128))):
        z=np.arange(-ceil(12*sig),ceil(12*sig)+1);mass=np.exp(-np.pi*(z/sig)**2);mass/=mass.sum()
        vals=np.array([symbol(n,m) for n in range(m)]);raw=vals[(xs[:,None]+z)%m]@mass
        n=np.arange(-ceil(12*m/sig),ceil(12*m/sig)+1);norm=np.sum(np.exp(-np.pi*(np.arange(-ceil(12/sig),ceil(12/sig)+1)*sig)**2));lam=np.bincount(n%m,weights=np.exp(-np.pi*(n*sig/m)**2),minlength=m)/norm
        ft=np.real((formula[i]*lam)@additive(np.outer(np.arange(m),xs)/m))
        local_err=max(local_err,float(np.max(abs(ft-raw))))
        dmean[i//3]*=raw;fmean[i//3]*=ft
    truth=(1-dmean[0])*(1+dmean[1])/4;pred=(1-fmean[0])*(1+fmean[1])/4
    gerr=abs(float((truth-pred).sum()));assert gerr<1e-8 and local_err<1e-8
    return dict(components=mods,local_transform_max_error=err,tuples=5**6,nonzero_terms=cases,sharp_sum=[brute_total.real,brute_total.imag],sharp_error=float(packet_error),gaussian_sites=len(xs),local_gaussian_max_error=local_err,gaussian_sum_error=gerr)


if __name__=='__main__':
    cases=[([25,29,37,27,31,41],[[(5,2)],[(29,1)],[(37,1)],[(3,3)],[(31,1)],[(41,1)]],[24,28,1,8,30,1]),([45,37,41,49,43,47],[[(3,2),(5,1)],[(37,1)],[(41,1)],[(7,2)],[(43,1)],[(47,1)]],[14,36,1,6,42,1])]
    print(json.dumps([check(*case) for case in cases],indent=2))
