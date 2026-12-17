import time, math, random, sys
import sympy as sp
from sympy import Matrix, Poly, gcd, factorint, nextprime, isprime
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

# ---------- basic polynomial arithmetic in O=Z[beta], g monic low->high ----------
def poly_mul_mod(a, b, g):
    d = len(g)-1
    res = [0]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        if ai:
            for j,bj in enumerate(b):
                if bj:
                    res[i+j] += ai*bj
    for k in range(len(res)-1, d-1, -1):
        c = res[k]
        if c:
            for j in range(d+1):
                res[k-d+j] -= c*g[j]
    return res[:d]

def elem_mul(x, y, g):
    return poly_mul_mod(x, y, g)

def mult_matrix(x, g):
    d = len(g)-1
    cols = []
    for j in range(d):
        e = [0]*d; e[j]=1
        cols.append(elem_mul(x, e, g))
    return Matrix([[cols[j][i] for j in range(d)] for i in range(d)])

def ideal_basis(gens, g):
    d = len(g)-1
    cols = []
    for x in gens:
        cols.append(mult_matrix(x, g))
    big = Matrix.hstack(*cols)
    return hermite_normal_form(big)

def ideal_product(B1, B2, g):
    d = B1.rows
    gens = []
    for j in range(B2.cols):
        c = [int(B2[i,j]) for i in range(d)]
        for k in range(B1.cols):
            b = [int(B1[i,k]) for i in range(d)]
            gens.append(elem_mul(b, c, g))
    return ideal_basis(gens, g)

def ideal_index(B):
    return abs(int(B.det()))

def saturate(B, T0):
    A, S, T = smith_normal_decomp(B)
    d = B.rows
    diag = [abs(int(A[i,i])) for i in range(d)]
    newdiag = []
    for a in diag:
        x = a
        while True:
            gg = math.gcd(x, T0)
            if gg == 1:
                break
            x //= gg
        newdiag.append(x)
    Sinv = S.inv()
    Dnew = sp.zeros(d,d)
    for i in range(d):
        Dnew[i,i] = newdiag[i]
    Bsat = Sinv * Dnew
    Bsat = Matrix([[int(Bsat[i,j]) for j in range(d)] for i in range(d)])
    return hermite_normal_form(Bsat)

# ---------- integer linear algebra ----------
def int_solve_with_kernel(M, b):
    """Solve M x = b over Z. Returns (x0, K) where K is n x r matrix whose columns
    form a basis of the integer kernel, or None if no solution."""
    m, n = M.shape
    A, S, T = smith_normal_decomp(M)
    bp = S * b
    rank = min(m,n)
    # find actual rank from diagonal
    diag = [int(A[i,i]) for i in range(rank)]
    # check rows beyond rank (assuming diagonal entries nonzero until rank)
    r = 0
    while r < rank and diag[r] != 0:
        r += 1
    for i in range(r, m):
        if int(bp[i]) != 0:
            return None
    y = [0]*n
    for i in range(r):
        di = diag[i]
        if int(bp[i]) % di != 0:
            return None
        y[i] = int(bp[i]) // di
    yv = Matrix(y)
    x0 = T * yv
    x0 = Matrix([int(v) for v in x0])
    if M*x0 != b:
        return None
    # kernel basis: columns of T for indices i>=r
    kcols = []
    for i in range(r, n):
        col = T.col(i)
        kcols.append([int(v) for v in col])
    if kcols:
        K = Matrix.hstack(*[Matrix(c) for c in kcols])
    else:
        K = Matrix.zeros(n,0)
    return x0, K

def int_solve(M, b):
    res = int_solve_with_kernel(M, b)
    return None if res is None else res[0]

# ---------- LLL / Babai for finding small affine solution ----------
def lll_rows(rows):
    # rows: list of lists of ints, linearly independent
    M = Matrix(rows)
    return [ [int(v) for v in M.lll().row(i)] for i in range(M.rows) ]

def babai_nearest_plane(Brows, target):
    # Brows: list of rows (basis of lattice, reduced), target: list of ints
    # exact rational Gram-Schmidt and nearest plane
    from fractions import Fraction
    import math as _math
    n = len(Brows[0]); k = len(Brows)
    B = [[Fraction(x) for x in row] for row in Brows]
    Bstar = []
    mu = [[Fraction(0)]*k for _ in range(k)]
    for i in range(k):
        vi = B[i][:]
        for j in range(i):
            dot = sum(B[i][t]*Bstar[j][t] for t in range(n))
            den = sum(Bstar[j][t]*Bstar[j][t] for t in range(n))
            mu[i][j] = dot/den if den else Fraction(0)
            for t in range(n):
                vi[t] -= mu[i][j]*Bstar[j][t]
        Bstar.append(vi)
    # nearest plane
    t = [Fraction(x) for x in target]
    z = [0]*k
    for i in range(k-1, -1, -1):
        den = sum(Bstar[i][t]*Bstar[i][t] for t in range(n))
        c = sum(t[j]*Bstar[i][j] for j in range(n))/den if den else Fraction(0)
        zi = int(_math.floor(c + Fraction(1,2)))
        z[i] = zi
        for j in range(n):
            t[j] -= zi*B[i][j]
    return z

def small_affine_solution(M, b, tries=5):
    """Find an integer solution to M x = b with small norm, using LLL+Babai."""
    res = int_solve_with_kernel(M, b)
    if res is None:
        return None
    x0, K = res
    n = M.cols
    if K.cols == 0:
        return x0
    # rows of K^T are basis vectors of kernel lattice (in Z^n)
    rows = [[int(K[i,j]) for i in range(n)] for j in range(K.cols)]
    red = lll_rows(rows)
    # target for kernel vector is -x0
    target = [-int(x0[i]) for i in range(n)]
    z = babai_nearest_plane(red, target)
    x = [int(x0[i]) for i in range(n)]
    for zi, row in zip(z, red):
        if zi:
            for i in range(n):
                x[i] += zi*row[i]
    # check
    if M*Matrix(x) != b:
        # fallback: use x0
        return x0
    return Matrix(x)

# ---------- form helpers ----------
def eval_hom(c, d, a, b):
    # c[k] is coeff of X^k Y^{d-k}
    return sum(c[k]*a**k*b**(d-k) for k in range(d+1))

def make_g(c, d):
    A = c[d]
    g = [c[k] * A**(d-1-k) for k in range(d)] + [1]
    return g, A

def disc_f(c, d):
    X = sp.Symbol('X')
    f = sum(c[k]*X**k for k in range(d+1))
    return int(sp.discriminant(Poly(f, X)))

def parity_f_irreducible(c, d):
    # f(X)=sum c[k] X^k mod 2; check degree d monic irreducible
    if c[d] % 2 == 0:
        return False
    X = sp.Symbol('X')
    f2 = sum((c[k] % 2)*X**k for k in range(d+1))
    return Poly(f2, X, modulus=2).is_irreducible

def G_eval(a,b,r,Q):
    return Q*a - r*b

def make_G_R_coeffs(R, d, r, Q):
    # R homogeneous degree d-1: coeffs R[j] of X^j Y^{d-1-j}, j=0..d-1
    # G(X,Y)=Q X - r Y. Product G*R has degree d:
    # coeff of X^k Y^{d-k}: Q*R[k-1] (if k>=1) - r*R[k] (if k<=d-1)
    out = [0]*(d+1)
    for k in range(d+1):
        if k >= 1:
            out[k] += Q * R[k-1]
        if k <= d-1:
            out[k] -= r * R[k]
    return out

# ---------- point selection ----------
def choose_points(N, d=3, seed=0, bmax=200):
    rng = random.Random(seed)
    # a1 even, a2 odd, b1,b2 odd, primitive, slopes in (0,11/12], separated
    for _ in range(50000):
        b1 = rng.randrange(3, bmax+1, 2)
        b2 = rng.randrange(3, bmax+1, 2)
        if math.gcd(b1,b2) != 1: continue
        a1 = rng.randrange(2, max(3,(11*b1)//12 + 1))
        if a1 % 2 != 0: a1 += 1
        if a1*12 > 11*b1: continue
        a2 = rng.randrange(1, (11*b2)//12 + 1)
        if a2 % 2 == 0: a2 += 1
        if a2*12 > 11*b2: continue
        if math.gcd(a1,b1)!=1 or math.gcd(a2,b2)!=1: continue
        if abs(a1/b1 - a2/b2) < 1/128: continue
        D = a1*b2 - a2*b1
        if D < 0:
            # swap so D>0; but parity a1 even/a2 odd would swap; we need a1 even a2 odd for P1/P2?
            # The parity requirement in the source is a1 even, a2 odd; if swapped we'd lose it.
            continue
        if D == 0 or D % 2 == 0: continue
        fac = factorint(D)
        good = [p for p,e in fac.items() if e == 1 and p > 2 and b1 % p != 0 and b2 % p != 0 and N % p != 0]
        if not good: continue
        ell = max(good)
        delta = D // ell
        if delta % 2 == 0 or delta % ell == 0: continue
        return (a1,b1),(a2,b2),ell,delta
    raise RuntimeError('no points found')

# ---------- exact two-point construction ----------
def construct_field(N, d=3, seed=0, bmax=200, verbose=False):
    t0 = time.time()
    M = int(sp.integer_nthroot(N, d)[0])
    # Q prime in (3M/4, M]
    Q = int(nextprime(3*M//4))
    while Q > M:
        Q = int(nextprime(Q+1))
    rng = random.Random(seed+999)
    while True:
        r = rng.randrange(M//2+1, 3*M//4+1)
        if math.gcd(r,Q)==1: break
    (a1,b1),(a2,b2),ell,delta = choose_points(N, d, seed, bmax)
    G1 = G_eval(a1,b1,r,Q); G2 = G_eval(a2,b2,r,Q)
    if G1 == 0 or G2 == 0 or math.gcd(N,abs(G1)) != 1 or math.gcd(N,abs(G2)) != 1:
        if verbose: print('G gate fail')
        return None
    s = (a1 * pow(b1, -1, ell)) % ell
    if (a2 * pow(b2, -1, ell)) % ell != s:
        raise RuntimeError('parent congruence fail')
    z1, z2 = 1, 3
    if z2 % ell == 0: z2 = 5
    h1, h2 = delta*z1, delta*z2
    v1, v2 = ell*h1*h1, ell*h2*h2
    Delta = ell*delta
    # small \hat F with \hat F(r,Q)=N
    mvec = [r**k * Q**(d-k) for k in range(d+1)]
    E1 = Matrix([mvec])
    bvec = Matrix([N])
    Fhat = small_affine_solution(E1, bvec)
    if Fhat is None:
        raise RuntimeError('no Fhat')
    Fhat = [int(v) for v in Fhat]
    if eval_hom(Fhat, d, r, Q) != N:
        raise RuntimeError('Fhat value fail')
    # find binary R (degree d-1) so F0=Fhat+G R is irreducible mod 2 and f0(0)=f0(1)=1
    Rbin = None; F0 = None
    for bits in range(1<<d):
        R = [(bits>>j)&1 for j in range(d)]
        GR = make_G_R_coeffs(R, d, r, Q)
        F0cand = [Fhat[k] + GR[k] for k in range(d+1)]
        if not parity_f_irreducible(F0cand, d):
            continue
        # check F0(P_i) odd, equivalently h_d(P_i mod2)=1; check directly
        if eval_hom(F0cand, d, a1, b1) % 2 == 0 or eval_hom(F0cand, d, a2, b2) % 2 == 0:
            continue
        Rbin = R; F0 = F0cand; break
    if F0 is None:
        if verbose: print('no irreducible parity correction')
        return None
    A1 = eval_hom(Fhat, d, a1, b1); A2 = eval_hom(Fhat, d, a2, b2)
    f1 = eval_hom(F0, d, a1, b1); f2 = eval_hom(F0, d, a2, b2)
    if (v1 - f1) % 2 != 0 or (v2 - f2) % 2 != 0:
        if verbose: print('t_i not integer')
        return None
    t1 = (v1 - f1)//2; t2 = (v2 - f2)//2
    # u from extended gcd of a2,b2
    # extended gcd of positive integers a2,b2
    def egcd(A,B):
        old_r, r = A, B
        old_s, s = 1, 0
        old_t, t = 0, 1
        while r:
            q = old_r // r
            old_r, r = r, old_r - q*r
            old_s, s = s, old_s - q*s
            old_t, t = t, old_t - q*t
        return old_r, old_s, old_t
    gg, x, y = egcd(a2, b2)
    if gg != 1:
        raise RuntimeError('gcd not 1')
    u = int(x)*a1 + int(y)*b1
    # compatibility checks
    if (t1 - pow(u, d, Delta)*t2) % Delta != 0:
        if verbose: print('t compatibility fail', (t1 - pow(u,d,Delta)*t2) % Delta)
        return None
    # T degree d with T(P1)=t1, T(P2)=t2
    E2 = Matrix([[a1**k * b1**(d-k) for k in range(d+1)],
                 [a2**k * b2**(d-k) for k in range(d+1)]])
    T = small_affine_solution(E2, Matrix([t1,t2]))
    if T is None:
        if verbose: print('no T')
        return None
    T = [int(v) for v in T]
    TrQ = eval_hom(T, d, r, Q)
    Mw = abs(G1*G2)
    if math.gcd(N, Mw) != 1:
        raise RuntimeError('N not unit mod Mw')
    w0 = (TrQ * pow(N, -1, Mw)) % Mw
    if w0 == 0: w0 = Mw
    # choose w = w0 (or add multiples of Mw) ; try a few to find manageable coefficients
    chosen = None
    for jw in range(0, 20):
        w = w0 + Mw*jw
        xi1_num = t1 - w*A1
        xi2_num = t2 - w*A2
        if xi1_num % G1 != 0 or xi2_num % G2 != 0:
            continue
        xi1 = xi1_num // G1; xi2 = xi2_num // G2
        if (xi1 - pow(u, d-1, Delta)*xi2) % Delta != 0:
            continue
        # solve Rc degree n=d-1 with values xi
        n = d-1
        E3 = Matrix([[a1**k * b1**(n-k) for k in range(n+1)],
                     [a2**k * b2**(n-k) for k in range(n+1)]])
        Rc = small_affine_solution(E3, Matrix([xi1,xi2]))
        if Rc is None:
            continue
        Rc = [int(v) for v in Rc]
        if eval_hom(Rc, n, a1, b1) != xi1 or eval_hom(Rc, n, a2, b2) != xi2:
            continue
        GRc = make_G_R_coeffs(Rc, d, r, Q)
        F = [F0[k] + 2*w*Fhat[k] + 2*GRc[k] for k in range(d+1)]
        # verify
        if eval_hom(F, d, a1, b1) != v1 or eval_hom(F, d, a2, b2) != v2:
            continue
        if eval_hom(F, d, r, Q) != N*(1+2*w):
            continue
        if not parity_f_irreducible(F, d):
            continue
        chosen = (w, Rc, F, xi1, xi2, T, Fhat, F0, Rbin, A1, A2, f1, f2, t1, t2)
        break
    if chosen is None:
        if verbose: print('no F constructed')
        return None
    w, Rc, F, xi1, xi2, T, Fhat, F0, Rbin, A1, A2, f1, f2, t1, t2 = chosen
    A = F[d]
    if A == 0:
        if verbose: print('A=0')
        return None
    # simple root mod ell
    fp = sum(k*F[k]*pow(s,k-1,ell) for k in range(1,d+1)) % ell
    if fp == 0:
        if verbose: print('non-simple root')
        return None
    if A % ell == 0 or b1 % ell == 0 or b2 % ell == 0 or h1 % ell == 0 or h2 % ell == 0:
        if verbose: print('admission gate fail')
        return None
    if verbose:
        print(f'N={N.bit_length()}b d={d} Q={Q.bit_length()}b r={r.bit_length()}b ell={ell} delta={delta}')
        print(f'P1=({a1},{b1}) P2=({a2},{b2}) Delta={Delta} s={s} u={u}')
        print(f'v1={v1.bit_length()}b v2={v2.bit_length()}b; F coeff bits={[abs(x).bit_length() for x in F]}')
        print(f'w bits={w.bit_length()} Mw bits={Mw.bit_length()} T coeff bits={[abs(x).bit_length() for x in T]}')
    # build order and certificate
    g, A = make_g(F, d)
    disc = disc_f(F, d)
    Ttot = abs(A*disc)
    T0 = Ttot
    while T0 % ell == 0:
        T0 //= ell
    z1c = [0]*d; z1c[0] = A*a1; z1c[1] -= b1
    z2c = [0]*d; z2c[0] = A*a2; z2c[1] -= b2
    B1 = ideal_basis([z1c], g); B2 = ideal_basis([z2c], g)
    exp1 = abs(A)**(d-1)*ell*h1*h1
    exp2 = abs(A)**(d-1)*ell*h2*h2
    idx_ok = (ideal_index(B1)==exp1 and ideal_index(B2)==exp2)
    def J_basis(zc, h):
        Bz = ideal_basis([zc], g)
        Bh = ideal_basis([[h]+[0]*(d-1)], g)
        return hermite_normal_form(Matrix.hstack(Bz, Bh))
    J1 = J_basis(z1c, h1); J2 = J_basis(z2c, h2)
    I1s = saturate(B1, T0); I2s = saturate(B2, T0)
    J1s = saturate(J1, T0); J2s = saturate(J2, T0)
    t = (A*s) % ell
    elt = [0]*d; elt[0] = (-t) % (10**100)  # placeholder
    elt = [0]*d; elt[0] = -t; elt[1] = 1
    p_basis = ideal_basis([[ell]+[0]*(d-1), elt], g)
    p_idx_ok = (ideal_index(p_basis)==ell)
    def sq(B): return ideal_product(B,B,g)
    rhs1 = ideal_product(p_basis, sq(J1s), g)
    rhs2 = ideal_product(p_basis, sq(J2s), g)
    ok1 = (hermite_normal_form(I1s) == hermite_normal_form(rhs1))
    ok2 = (hermite_normal_form(I2s) == hermite_normal_form(rhs2))
    idxs = [ideal_index(B) for B in [I1s,I2s,J1s,J2s]]
    cop = [math.gcd(v,T0)==1 for v in idxs]
    total = time.time()-t0
    if verbose:
        print(f'index identities: {idx_ok}; p index ok: {p_idx_ok}; cert: {ok1},{ok2}; coprime: {cop}')
        print(f'disc bits={abs(disc).bit_length()} T0 bits={T0.bit_length()} sat indices={idxs} total={total:.3f}s')
    return dict(N=N, d=d, ell=ell, delta=delta, a1=a1,b1=b1,a2=a2,b2=b2, h1=h1,h2=h2, v1=v1,v2=v2,
                F=F, g=g, A=A, disc=disc, T0=T0, idx_ok=idx_ok, p_idx_ok=p_idx_ok, cert=(ok1,ok2),
                coprime=cop, times=total, w=w, Mw=Mw, u=u, s=s, Delta=Delta)

if __name__ == '__main__':
    tests = [
        (10007*10009, 'small27'),
        (1000003*1000033, 'small40'),
        (1000000007*1000000009, 'small60'),
    ]
    for N,name in tests:
        print('===', name, N.bit_length(), 'bits ===')
        res = construct_field(N, d=3, seed=0, bmax=200, verbose=True)
        print('RESULT', name, None if res is None else (res['idx_ok'], res['p_idx_ok'], res['cert'], res['coprime'], res['times']))
