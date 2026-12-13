"""Factor-or-clear for a bounded reduced denominator at a nonself interval site."""
from math import gcd, isqrt
from flint import fmpz_mod_poly_ctx


def norm2(u):
    return u[0]*u[0]+u[1]*u[1]


def gauss_reduce(u,v):
    """Lagrange–Gauss reduction in the ordinary Euclidean metric, exact over Z."""
    while True:
        if norm2(v)<norm2(u):
            u,v=v,u
        uu=norm2(u)
        uv=u[0]*v[0]+u[1]*v[1]
        if 2*abs(uv)<=uu:
            return u,v
        multiple=(2*uv+uu)//(2*uu)
        v=(v[0]-multiple*u[0],v[1]-multiple*u[1])


def block_polynomial(ctx, length, step):
    x=ctx.gen()
    chunks=[x+i*step for i in range(length)]
    while len(chunks)>1:
        chunks=[chunks[i]*chunks[i+1] for i in range(0,len(chunks)-1,2)]+(
            [chunks[-1]] if len(chunks)%2 else [])
    return chunks[0]


def block_screen(n, step, length, starts, stats):
    """Unit step and length < n. The zero modulo n is excluded at every start."""
    assert length<n and gcd(step,n)==1
    ctx=fmpz_mod_poly_ctx(n)
    P=block_polynomial(ctx,length,step % n)
    values=P.multipoint_evaluate(starts)
    derivative=P.derivative().multipoint_evaluate(starts)
    inverse=pow(step,-1,n)
    for start,val,der in zip(starts,values,derivative):
        zero_offset=(-start*inverse)%n
        if zero_offset<length:
            stats["zero_blocks"]+=1
            val=der
        g=gcd(n,int(val))
        if g==1:
            continue
        if g<n:
            return g
        stats["whole_blocks"]+=1
        for k in range(length):
            if k!=zero_offset:
                g=gcd(n,start+k*step)
                if 1<g<n:
                    return g
        raise AssertionError("a corrected whole product has a proper nonunit factor")
    return None


def scan_coefficients(n, A, B, bu, bv, stats):
    """Check all first coordinates in the centered coefficient rectangle."""
    assert A>=B>=1
    for a in (bu,bv):
        g=gcd(a,n)
        if 1<g<n:
            stats["path"]="basis_gcd"
            return g
    if bu%n==0:
        stats["path"]="long_step_zero"
        assert gcd(bv,n)==1
        for t in range(1,B+1):
            g=gcd(n,t)
            if 1<g<n:
                return g
        return None
    width=2*A+1
    height=2*B+1 if bv%n else 1
    area=width*height
    length=1+isqrt(area-1)
    if length>=isqrt(n):
        stats["path"]="whole_trial"
        for k in range(2,isqrt(n)+1):
            if n%k==0:
                return k
        return None
    stats["path"]="batched"
    # The last block can extend beyond A. Every extra nonunit is a valid factor.
    rows=range(-B,B+1) if height>1 else (0,)
    starts=[(bu*i+bv*j)%n for j in rows for i in range(-A,A+1,length)]
    stats["block_length"]=length
    stats["block_starts"]=len(starts)
    return block_screen(n,bu,length,starts,stats)


def search(n, H, z, D):
    """Return a proper divisor or None (no admissible nonself partner)."""
    if n<2 or not 0<=H<=n or D<0:
        raise ValueError("require n>=2, 0<=H<=n and D>=0")
    z%=n
    D=min(D,n-1)
    stats={"path":"empty","box_points":0,"zero_blocks":0,"whole_blocks":0,
           "block_length":0,"block_starts":0}
    if H==0 or D<2:
        return None,stats
    A0=2*z-H+1
    u,v=gauss_reduce((2*H,-A0),(0,2*n))
    det=4*n*H
    radius=3*D*H
    A=isqrt(radius*radius*norm2(v))//det
    B=isqrt(radius*radius*norm2(u))//det
    bu,bv=u[0]//(2*H),v[0]//(2*H)
    if B==0:
        stats["path"]="primitive_line"
        g=gcd(n,bu)
        return g if 1<g<n else None,stats
    stats["box_points"]=(2*A+1)*(2*B+1)
    assert n*stats["box_points"]<=27*D*D*H
    g=scan_coefficients(n,A,B,bu,bv,stats)
    return g,stats
