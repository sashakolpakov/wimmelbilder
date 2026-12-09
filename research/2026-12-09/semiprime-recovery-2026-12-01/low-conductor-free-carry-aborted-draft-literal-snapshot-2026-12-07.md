# Acquiring low-conductor parts of the actual free-carry readings

This gives an exact partial aggregate for the four-reading construction, including both of its physical marks. The computation takes numerical cutoff times a polynomial overhead; choosing that cutoff at the quarter scale prices this projection. The remaining high-conductor contribution is not bounded or acquired, so this is not an L[1/4,O(1)] factorization algorithm. No arithmetic target run is used.

## Integer coefficients for every public word

Fix H=2^W, with W>=0, and a public integer 0<=v<2H. For every positive odd a, use the canonical free-carry reading from `four-free-carry-readings-for-divisor-counts.md`:

    qa+C-2H D=v,  0<=q<2H,  0<=C,D<a,
    Z_a(v)=sum_C (-1)^C g_a(D_v(C)),
    g_a(D)=+1 if 2D<a, and -1 otherwise.

This includes a=1, when Z_1(v)=1, and includes even or zero public words. For odd d define the ordinary integer

    A_d(v)=sum_(e|d) mu(d/e) e Z_e(v).                         (1)

Möbius inversion gives a Z_a(v)=sum_(d|a) A_d(v). Thus (1) is already an exact arithmetic definition that needs neither complex evaluation nor a supplied factorization of a.

For its spectral meaning write e_d(r)=exp(2*pi*i*r/d). The normalized Fourier coefficients of the canonical parity function on the odd cyclic group are

    fhat_a(r)=2/[a(1+e_a(-r))].

Since g_a(D_v(C))=f_a([H^(-1)(C-v)]_a), Fourier orthogonality gives

    a Z_a(v)=sum_(r mod a)
           4 e_a(-rv)/[(1+e_a(r))(1+e_a(-Hr))].              (2)

Grouping r by its exact character order d yields

    A_d(v)=sum_(r mod d, gcd(r,d)=1)
           4 e_d(-rv)/[(1+e_d(r))(1+e_d(-Hr))].              (3)

The denominators are nonzero because all roots have odd order. The exact-order grouping in (2) and ordinary Möbius inversion prove (3); its value is the integer (1). These formulas are a proof of the interpretation, not the implementation.

## Paid construction of the projection

Let B>=1 be an integer cutoff. The fixed-address two-floor-sum formula in the four-reading note computes every Z_e(v), odd e<=B, in poly(W+log(B+2)) bit operations each. Sieve the Möbius function through B and accumulate (1) by divisor convolution. All odd A_d(v), d<=B, therefore cost

    B poly(W+log(B+2)) bit operations.                       (4)

The coefficient heights are controlled: |Z_e(v)|<=e, hence |A_d(v)|<=sum_(e|d)e^2<2d^2. The sieve, each arithmetic operation and the complete enumeration through B are charged. This does not enumerate candidate addresses in a long interval.

Let m>=3 be odd, possibly composite, and let I=[u_0,v_0] be a written interval of positive integer addresses. Restrict to odd a in I with gcd(a,m)=1. The exact conductor-at-most-B projection of the unweighted reading, interpreted modulo m, is

    Z^(<=B)_(I,m)(v)=sum_(d<=B, d odd) A_d(v) S_d(I;m),
    S_d(I;m)=sum_(a in I odd, d|a, gcd(a,m)=1) a^(-1) mod m. (5)

The word “projection” specifies this Fourier truncation; no claim that (5) approximates the full reading is made. Division by a is legal only on the stated unit addresses.

If gcd(d,m)>1, S_d=0. Otherwise write a=dt, u=ceil(u_0/d), and v'=floor(v_0/d). For every unit residue r mod m, let rho_r be its unique odd representative modulo 2m. Put

    n_r=floor((v'-rho_r)/(2m))-floor((u-1-rho_r)/(2m)).

When u<=v', these are the exact counts of the permitted t in that residue class, and

    S_d=d^(-1) sum_(r mod m, gcd(r,m)=1) r^(-1)n_r mod m.    (6)

An empty interval contributes zero. Computing unit tests and inverses uses gcd and extended Euclid, without factoring m. Equations (4)--(6) give total work

    B m poly(W+log(B+2)+log m+endpoint bit lengths).         (7)

For m polynomial in the target bit length, B=exp(O(Q_N)) makes (7) fit exp(O(Q_N)). This is an actual acquisition of (5) on the same input, rather than an oracle assumption about that projection.

## What the four-word cancellation retains

Return to odd N>=9 and H=2^bitlen(N). Apply (3) to N,N+H,N-1,N-1+H. Their numerator gains the factor (1+e_d(-Hr))(1+e_d(r)), cancelling both denominators. Consequently, at every odd d,

    A_d(N)+A_d(N+H)+A_d(N-1)+A_d(N-1+H)=4 c_d(N),           (8)

where c_d(N)=sum_(r mod d, gcd(r,d)=1)e_d(rN) is the integer Ramanujan sum. Its sign convention is immaterial here because r and -r permute the units. The elementary formula c_d(N)=sum_(e|gcd(d,N))e mu(d/e) also proves integrality directly.

Thus the projected quartet is exactly 4 sum_(odd d<=B)c_d(N) S_d(I;m). After unsuccessful trial division through B, every retained d is coprime to N and c_d(N)=mu(d). The full quartet is 4 times the divisor count on the permitted addresses; the difference is entirely in the omitted orders. In particular, for any prime address a>B, only d=1 is retained, so the projected single reading is a^(-1) modulo m for every word v. Its quartet is 4a^(-1), whereas the full quartet is 4*1{a divides N}. A cheap low-order projection therefore supplies no bound on this difference by itself.

For the receiver's m=2bitlen(N)+1, restricting to unit addresses is harmless after a charged preliminary gcd. If 1<gcd(N,m)<N, a proper divisor is already found. If gcd(N,m)=N, then N<=m and direct trial division is polynomial in the written bit length. In the remaining case gcd(N,m)=1, every divisor of N is a unit modulo m. Removing nonunit addresses can change individual free-carry readings, but it cannot remove a true divisor from their four-word sum. All these qualifications concern this specified projection; they are not a lower bound for a different aggregate algorithm.
