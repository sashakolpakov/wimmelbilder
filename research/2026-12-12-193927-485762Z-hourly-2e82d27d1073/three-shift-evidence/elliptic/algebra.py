"""Tiny free-algebra descent over Z/n. No prime factors enter these routines."""
from math import gcd,prod


class FactorFound(Exception):
    def __init__(self,factor):self.factor=factor


def rref(matrix,n):
    a=[[x%n for x in row] for row in matrix]
    rows=len(a);cols=len(a[0]) if rows else 0;piv=[];r=0
    for c in range(cols):
        target=None
        for i in range(r,rows):
            x=a[i][c]
            if not x:continue
            g=gcd(x,n)
            if g!=1:raise FactorFound(g)
            target=i;break
        if target is None:continue
        a[r],a[target]=a[target],a[r]
        inv=pow(a[r][c],-1,n);a[r]=[inv*x%n for x in a[r]]
        for i in range(rows):
            if i!=r and a[i][c]:
                q=a[i][c];a[i]=[(x-q*y)%n for x,y in zip(a[i],a[r])]
        piv.append(c);r+=1
        if r==rows:break
    return a,piv


def inverse(a,n):
    d=len(a);b=[row+[int(i==j) for j in range(d)] for i,row in enumerate(a)]
    rr,pp=rref(b,n)
    assert pp[:d]==list(range(d))
    assert all(rr[i][j]==int(i==j) for i in range(d) for j in range(d))
    return [row[d:] for row in rr]


def columns_matrix(cols):return [list(row) for row in zip(*cols)]


def mv(matrix,v,n):return [sum(x*y for x,y in zip(row,v))%n for row in matrix]


def linear_combination(cols,v,n):return mv(columns_matrix(cols),v,n)


def coordinate_map(cols,n):
    # Independent rows of the tall basis matrix are pivot columns of its transpose.
    _,rows=rref(cols,n)
    r=len(cols);assert len(rows)==r
    B=columns_matrix(cols);inv=inverse([B[i] for i in rows],n)
    out=[[0]*len(B) for _ in range(r)]
    for i in range(r):
        for j,pos in enumerate(rows):out[i][pos]=inv[i][j]
    assert all(mv(out,col,n)==[int(i==j) for i in range(r)] for j,col in enumerate(cols))
    return out


class Algebra:
    def __init__(self,n,constants,identity,embedding=None,root=None):
        self.n=n;self.constants=constants;self.d=len(constants);self.identity=identity
        self.embedding=embedding or [[int(i==j) for i in range(self.d)] for j in range(self.d)]
        self.root=root or self

    @classmethod
    def multiquadratic(cls,n,radicands):
        d=1<<len(radicands);cc=[]
        for i in range(d):
            row=[]
            for j in range(d):
                v=[0]*d;v[i^j]=prod(a for b,a in enumerate(radicands) if (i&j)>>b&1)%n
                row.append(v)
            cc.append(row)
        a=cls(n,cc,[1]+[0]*(d-1));a.radicands=list(radicands)
        return a

    def mul(self,a,b):
        out=[0]*self.d
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                for k,z in enumerate(self.constants[i][j]):out[k]=(out[k]+x*y*z)%self.n
        return out

    def embed(self,v):return linear_combination(self.embedding,v,self.n)

    def project_global(self,v):
        projected=self.root.mul(v,self.embed(self.identity))
        ans=mv(coordinate_map(self.embedding,self.n),projected,self.n)
        assert self.embed(ans)==projected
        return ans

    def multiplication_matrix(self,h):
        return columns_matrix([self.mul(h,[int(i==j) for i in range(self.d)]) for j in range(self.d)])

    def split(self,h,tie='kernel'):
        n=self.n;d=self.d;M=self.multiplication_matrix(h);R,piv=rref(M,n);r=len(piv)
        if r in (0,d):return None,dict(status='zero' if r==0 else 'unit',rank=r)
        free=[j for j in range(d) if j not in piv];kernel=[]
        for f in free:
            v=[0]*d;v[f]=1
            for i,c in enumerate(piv):v[c]=-R[i][f]%n
            assert self.mul(h,v)==[0]*d;kernel.append(v)
        image=[[M[i][c] for i in range(d)] for c in piv]
        inv=inverse(columns_matrix(image+kernel),n)
        onecoords=mv(inv,self.identity,n)
        ei=linear_combination(image,onecoords[:r],n)
        ek=[(a-b)%n for a,b in zip(self.identity,ei)]
        assert self.mul(ei,ei)==ei and self.mul(ek,ek)==ek
        assert self.mul(ei,ek)==[0]*d
        use_image=r<d-r or (r==d-r and tie=='image')
        basis=image if use_image else kernel;e=ei if use_image else ek
        left=coordinate_map(basis,n);rd=len(basis);constants=[]
        for a in basis:
            row=[]
            for b in basis:
                v=self.mul(a,b);c=mv(left,v,n)
                assert linear_combination(basis,c,n)==v;row.append(c)
            constants.append(row)
            assert self.mul(e,a)==a
        reduced=Algebra(n,constants,mv(left,e,n),[self.embed(b) for b in basis],self.root)
        return reduced,dict(status='split',rank=r,dimension_before=d,dimension_after=rd,
             component='image' if use_image else 'kernel',idempotent_global=self.embed(e))
