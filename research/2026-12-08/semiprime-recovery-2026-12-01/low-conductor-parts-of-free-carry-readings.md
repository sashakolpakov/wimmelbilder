# Acquiring low-conductor parts of the actual free-carry readings

This is an exact partial aggregate retaining both physical marks of the four-reading construction. Its cost is numerical cutoff times polynomial overhead. The omitted high-conductor contribution remains unpriced; no L[1/4,O(1)] factorization bound follows. No arithmetic target runs are used.

## Integer coefficients and their meaning

Fix H=2^W, W>=0, and 0<=v<2H. For positive odd a use the reading from `four-free-carry-readings-for-divisor-counts.md`:

    qa+C-2HD=v, 0<=q<2H, 0<=C,D<a,
    Z_a(v)=sum_C (-1)^C g_a(D_v(C)),
    g_a(D)=+1 if 2D<a, and -1 otherwise.

This includes a=1, when Z_1(v)=1, and includes even and zero public words. For odd d define the integer

    A_d(v)=sum_(e|d) mu(d/e) e Z_e(v).                       (1)

Möbius inversion gives a Z_a(v)=sum_(d|a) A_d(v).

Write e_d(r)=exp(2*pi*i*r/d). Canonical parity on the odd cyclic group has normalized Fourier coefficients fhat_a(r)=2/[a(1+e_a(-r))]. Since g_a(D_v(C))=f_a([H^(-1)(C-v)]_a), orthogonality gives

    a Z_a(v)=sum_(r mod a)
       4 e_a(-rv)/[(1+e_a(r))(1+e_a(-Hr))].                 (2)

Grouping r by its exact character order d and applying Möbius inversion proves

    A_d(v)=sum_(r mod d, gcd(r,d)=1)
       4 e_d(-rv)/[(1+e_d(r))(1+e_d(-Hr))].                 (3)

The denominators are nonzero because d is odd. Formula (1), not numerical complex arithmetic, implements these integer coefficients.

## Paid acquisition

For an integer cutoff B>=1, the fixed-address two-floor-sum formula in the four-reading note computes each Z_e(v), odd e<=B, in poly(W+log(B+2)) bit work. A Möbius sieve and divisor convolution then acquire all A_d, odd d<=B, in B poly(W+log(B+2)) work. Coefficient heights are bounded: |Z_e|<=e, so |A_d|<=sum_(e|d)e^2<2d^2. Every sieve entry and term is charged.

Let m>=3 be odd, possibly composite, and I=[u_0,v_0] a written positive integer interval. Restrict to odd a with gcd(a,m)=1. Define the exact conductor-at-most-B projection modulo m by

    Z^(<=B)_(I,m)(v)=sum_(odd d<=B) A_d(v) S_d(I;m),
    S_d(I;m)=sum_(odd a in I, d|a, gcd(a,m)=1) a^(-1) mod m. (4)

This specifies a Fourier projection, not an approximation guarantee. All inverses in (4) are units.

For gcd(d,m)>1, S_d=0. Otherwise put a=dt, u=ceil(u_0/d), v'=floor(v_0/d). For each unit residue r mod m, let rho_r be its unique odd representative modulo 2m. If u<=v', set

    n_r=floor((v'-rho_r)/(2m))-floor((u-1-rho_r)/(2m)).

These count the permitted t exactly, giving

    S_d=d^(-1) sum_(r mod m, gcd(r,m)=1) r^(-1)n_r mod m.   (5)

An empty interval contributes zero. Gcds and extended Euclid suffice; factoring m is unnecessary. Total bit work, including construction, is

    B m poly(W+log(B+2)+log m+endpoint bit lengths).         (6)

Put Q_N=(log N)^(1/4)(log log N)^(3/4). For W and endpoint bit lengths polynomial in log N, polynomial m, and B=exp(O(Q_N)), this projection fits the quarter budget. It does not enumerate the long candidate interval.

## The missing part after cancellation

For odd N>=9 take H=2^bitlen(N). In (3), summing the four words N,N+H,N-1,N-1+H multiplies the numerator by (1+e_d(-Hr))(1+e_d(r)). Both denominators cancel, so

    A_d(N)+A_d(N+H)+A_d(N-1)+A_d(N-1+H)=4 c_d(N),          (7)

where c_d(N)=sum_(r mod d, gcd(r,d)=1)e_d(rN)=sum_(e|gcd(d,N))e mu(d/e). Negating r does not change this sum. The projected quartet is therefore exactly 4 sum_(odd d<=B)c_d(N) S_d(I;m).

After unsuccessful trial division through B, all retained d are coprime to N and c_d(N)=mu(d). The full quartet is4 times the divisor count on permitted addresses; its difference from this computed projection lies in the omitted orders. At any permitted prime address a>B only d=1 is retained: the projected single reading is a^(-1) for every v, and the projected quartet is4a^(-1), while the full quartet is4*1{a|N}. No small-error conclusion follows from the cheap projection alone.

For the receiver's m=2bitlen(N)+1, first compute g=gcd(N,m). If1<g<N, this is already a proper split. If g=N, then N<=m and trial division has polynomial bit cost. Otherwise g=1, so every divisor of N is a unit modulo m. Restricting to unit addresses can change individual readings but loses no true factor from their quartet. The theorem concerns this specific acquired projection, not all scalar algorithms.
