"""Optional exact-certificate lattice backend; requires python-flint."""
from math import comb
from flint import fmpz_mat, fmpz_poly


def block_roots(n,start,stop,j):
    L=n.bit_length()
    X=stop-start+1
    if X<=8:
        return [i for i in range(start,stop+1) if n%i==0]
    # Small dimensions can already furnish a checked vanishing polynomial.
    dimensions=[4,8,12,20,4*L]
    for dim in dict.fromkeys(dimensions):
        m=4*j if dim==4*L else max(1,(dim*j)//L)
        rows=[]
        for i in range(dim):
            scale=n**max(0,m-i)
            row=[scale*comb(i,k)*start**(i-k)*X**k for k in range(i+1)]
            rows.append(row+[0]*(dim-i-1))
        basis=fmpz_mat(rows).lll(delta=0.99,eta=0.51)
        for i in range(min(dim,3)):
            row=[int(basis[i,k]) for k in range(dim)]
            if not any(row) or sum(map(abs,row))>=1<<(j*m):
                continue
            coefficients=[]
            for k,item in enumerate(row):
                value,rem=divmod(item,X**k)
                assert rem==0
                coefficients.append(value)
            poly=fmpz_poly(coefficients)
            roots=[]
            for root,_ in poly.roots():
                v=start+int(root)
                if start<=v<=stop and n%v==0:
                    roots.append(v)
            return sorted(roots)
    raise ArithmeticError("the lattice implementation did not supply a verifiable short vector")


def search_interval(n, low, high, cap):
    blocks=0
    while low<=high:
        j=low.bit_length()-1
        band_end=min(high,2**(j+1)-1)
        width=1<<max(0,j*j//n.bit_length()-3)
        while low<=band_end:
            if cap is not None and blocks>=cap:
                return blocks,None,True
            end=min(band_end,low+width-1)
            roots=block_roots(n,low,end,j)
            blocks+=1
            if roots:
                return blocks,roots[0],False
            low=end+1
    return blocks,None,False
