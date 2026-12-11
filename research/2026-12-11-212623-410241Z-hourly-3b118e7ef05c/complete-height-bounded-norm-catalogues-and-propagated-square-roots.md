# Complete height-bounded norm catalogues and propagated square roots

Local discussion manuscript, December 11, 2026. Static proof only. No arithmetic experiments or executable mathematical tests. The all-input classical expected `L_N[1/4,O(1)]` factoring target remains unproved.

Write `L=ceil(log_2(2N))` and `Q_N=(log N)^(1/4)(log(2+log N))^(3/4)`. Even inputs can be split first; integer squares are detected by an integer square root. The catalogue below assumes only that `N>1` is a nonsquare integer. The root-of-one readout assumes that `N` is odd.

## 1. A shared catalogue for arbitrary signed norms

Supply positive integers `S,T`, and put `U=2^T` and

    K=1+ceil(S/floor(sqrt(N))).                             (1)

The algorithm first constructs one shared list of all primitive signed pairs

    (a,b),  max(|a|,|b|)<=U,
    0<|delta(a,b)|<=S,       delta(a,b)=a^2-Nb^2.            (2)

It then accepts any adaptively supplied nonzero signed integer `R` with `|R|<=S`, and returns EVERY integer pair

    (A,B),  max(|A|,|B|)<=U,       A^2-NB^2=R.              (3)

Primitivity is not required in (3). No factorization of `R`, its square part, or `N` is an input. The primitive list has `O((1+K)^2(T+1))` raw candidates before exact filtering, up to an absolute constant for signs and axes. For `M` queries, preprocessing and all replies have bit cost

    (1+M)(1+K)^2(T+1) poly(L+T+log(2S)+total query bits).    (4)

The same estimate covers an empty answer and every unsuccessful query. It charges the numerical bit-height cap `T`, not merely the binary length of `T`.

In particular, if

    S<=sqrt(N) exp(O(Q_N)),  T<=exp(O(Q_N)),
    M and the total query length <=exp(O(Q_N)),             (5)

then (4) is `exp(O(Q_N))`. The list is acquired once and can be reused throughout an adaptive walk at this original `N`. The theorem does not assert that any requested norm has a useful representation.

## 2. Complete finite continued-fraction construction

The primitive axis pairs `(1,0),(-1,0),(0,1),(0,-1)` are checked directly. For the others, first take `a,b>0` and restore the four sign choices afterward. Every pair in (2) satisfies

    b |a-sqrt(N)b|
       =|delta(a,b)|/(a/b+sqrt(N))
       <=S/sqrt(N)<K.                                    (6)

Compute the ordinary continued fraction of `theta=sqrt(N)` through the first denominator exceeding `U`. Exact quadratic-surd arithmetic computes all partial quotients. After the initial denominator convention, denominators grow at least as fast as Fibonacci numbers; there are `O(T+1)` stages. The partial quotients are at most `2 floor(sqrt(N))`, so the first overshoot and all candidates have `O(T+L+log(2K))` bits.

Here is a finite enumeration that includes large partial quotients without scanning their whole numerical range. Let `p_i/q_i` be the convergents, including `p_{-1}=1,q_{-1}=0`. For any primitive positive pair with `q_i<=b<q_{i+1}`, write uniquely

    (a,b)=r(p_i,q_i)+s(p_{i-1},q_{i-1}).

Put `v=q_{i-1}/q_i`, `z=b/q_i=r+s v`, and let
`W=[a_{i+1};a_{i+2},...]+v` denote the next complete quotient plus `v`. The exact convergent-error identity turns (6) into

    z |s-z/W| < K,       1<=z<W.                          (7)

This identity is used only for the proof; the algorithm needs no approximation to the infinite tail. Since `0<z/W<1`, (7) gives `|s|<=K+1`. For `s<=-1` or `s>=2`, it gives `z<K`; hence `|r|<=2K+1`. For `s=0`, primitivity leaves only `r=1`. For `s=1`, either `z<=2K` or `W-z<=2K`. The first case again bounds `|r|` by `2K+1`. In the latter, `r` lies within `2K+2` of the KNOWN next partial quotient `a_{i+1}` because `W-v` lies between `a_{i+1}` and `a_{i+1}+1`.

Thus at stage `i` it suffices to enumerate the rectangle

    |s|<=K+1,       |r|<=3K+3,

and also the integers `r` with `s=1` and

    a_{i+1}-2K-3 <= r <= a_{i+1}+2.                       (8)

Filter each resulting pair by positivity, primitivity, the height bound, and the exact norm condition in (2). Initial repeated denominators one cause only duplicate candidates; they can be retained and then removed. All positive denominators have an interval `q_i<=b<q_{i+1}` before the first overshoot, so (7)--(8) prove completeness. Each stage has `O((1+K)^2)` candidates. Restore signs and remove duplicates. Every norm and gcd test has polynomial cost in the displayed bit bounds, proving the preprocessing part of (4).

This elementary finite enumeration is the same continued-fraction lemma used in Section 3 of the archive's *Mixed half branches and a small-square catalogue*. Its earlier latent-plane hypotheses are not used here. The numerical approximation parameter, both real signs, initial cases, huge partial quotients, and failed candidates are all explicit in this construction.

## 3. Restoring every imprimitive solution without divisor enumeration

For each primitive catalogue pair `(a,b)` with nonzero norm `delta`, compute the rational quotient `R/delta`. Keep it exactly when it is a positive integer square `g^2`. Output

    (A,B)=(g a,g b)

if the final height bound holds. Integer division and an integer-square test suffice. For a fixed primitive pair there is at most one positive scaling `g`; its negative is already accounted for by the restored signs.

Conversely, take any pair (3), and let `g=gcd(|A|,|B|)>0`. The pair is not zero because `R!=0`. Its primitive quotient belongs to (2): its norm is the nonzero integer `delta=R/g^2`, of absolute value at most `S`, and its coordinates are no larger. The exact quotient test therefore recovers it. This proves completeness even when `R` has arbitrarily many square divisors. It also bounds the output inventory by the shared primitive catalogue size for each query. Testing every list entry for each adaptive query gives (4).

### Rational generators with an unknown modest denominator

Supply a positive integer denominator cap `D`. The same construction lists all rational generators

    (A+B sqrt(N))/d,       Norm=R,
    1<=d<=D,       max(|A|,|B|)<=U,                        (3a)

using their unique representation with `gcd(|A|,|B|,d)=1`. Build the primitive catalogue with norm cap `S D^2` instead of `S`. For each primitive norm `delta`, reduce the positive rational number `R/delta` to lowest terms. It is a rational square precisely when its numerator and denominator are both integer squares, say `m^2/n^2` with positive coprime `m,n`. The unique positive rational scaling is then `m/n`. Keep it if `n<=D` and `max(|ma|,|mb|)<=U`, and output `(ma,mb,n)`.

This is complete. In any representation (3a), division of `A,B` by their common content gives a primitive pair of norm `delta=R d^2/g^2`, whose absolute value is at most `S D^2`. The reduced scaling is exactly the one just tested. Since `gcd(a,b)=1` and `gcd(m,n)=1`, the integer `n` is the minimal common denominator of the two rational coordinates. Reducing a nonminimal representation can only decrease its numerator height and denominator. Thus no list of denominator divisors, and no numerical scan through `D`, is required. If the desired bound concerns absolute rational coordinates rather than numerator height, replace `U` by `D U`, adding only `O(log D)` to the bit-height cap.

The cost is (4) with the enlarged norm cap and its resulting approximation parameter. In particular `D<=exp(O(Q_N))` preserves the target under (5). In the readout below, test the gcd of `n` with `N` and use the scalar `ma/n mod N` only when it is a unit denominator. A proper denominator gcd is itself a split; a whole-modulus gcd is never silently inverted. This covers modest denominators arising in rational norm representations from small-support CRT changes, without asserting a useful second sign.

## 4. A factor-or-global-sign certificate for propagated roots

Suppose a query additionally supplies a written residue `z_R` with

    z_R^2=R mod N.

Verify this equality and compute its gcd with `N`. A proper gcd is already a split. The following claim is for the unit branch; a whole-modulus gcd is not silently inverted.

For every returned pair (3), one has `A^2=z_R^2 mod N`. Test both `gcd(A-z_R,N)` and `gcd(A+z_R,N)`. Any nontrivial value splits `N`. If both tests give no proper factor, then

    A=+z_R mod N  or  A=-z_R mod N.                       (9)

Indeed, at every odd prime power of `N`, the quotient `A/z_R` is a root of one and has one of the two signs. Different signs at different prime powers make one of the two gcds proper. A unit root modulo a prime power has no further sign choices.

Therefore failure after the complete query certifies that EVERY height-bounded representation of that signed norm has a global sign relative to the supplied root. This is an exact statement for the actual adaptive bank. It assigns no independent random signs to different queries and makes no distributional assumption about the walk that produced them. Factoring the norm alone is unnecessary for this terminal.

The hypothesis allows roots propagated from prior steps, rather than only an initial near-square root. The cost includes verifying and reducing those written residues. A new root outside the current global sign pair is the required arithmetic event, not a consequence of the mere availability of the catalogue.

## 5. An explicit supported family

For every odd integer `n>1`, put

    N=n(9n+2),       x=3n+1=ceil(sqrt(N)),
    R=x^2-N=4n+1.

The input is nonsquare because `(3n)^2<N<(3n+1)^2`. Also `gcd(x,N)=1`: the gcd with `n` is one, and subtracting `9n+2` from `3x` leaves one. The known initial root is `z_R=x mod N`.

The second primitive row

    A=6n+1,       B=2

satisfies `A^2-NB^2=4n+1=R`. Thus the catalogue finds it with `S>=R`, height at least `6n+1`, and a bounded numerical approximation parameter. Its exact gcds are

    gcd(N,A-x)=gcd(N,3n)=n,
    gcd(N,A+x)=gcd(N,9n+2)=9n+2.                           (10)

Both are proper. This is an infinite, explicitly acquired balanced composite family with a polynomial-bit terminal. The factors need not be prime; no assertion of infinitely many prime pairs in these two forms is made. The two square identities and gcds are symbolic, not numerical experimental evidence.

## 6. The two norm fields and the remaining condition

Start instead from a factored remainder `R=x^2-N`, and acquire a mixed CRT root `u` modulo `R`. The immediate identity is

    u^2-N=Rk,       (u/x)^2=k mod N,                       (11)

on the unit branch. The resulting root can be submitted to this catalogue with norm parameter `k` if `0<|k|<=S`: one searches `A^2-NB^2=k` in the FIXED field `Q(sqrt(N))` and compares its scalar to `u/x mod N`. The original norm parameter `R` and its known root `x` can likewise be queried. An adaptive sequence of such roots and norms fits the same shared list and cost bounds.

The special condition `k=h^2` in (11), by contrast, asks for `u^2-Rh^2=N`, a norm-`N` representation in the DIFFERENT field `Q(sqrt(R))`. It should not be substituted into the approximation bound (6), which uses the fixed radicand `N` and small norm on the right. The two fields are not interchangeable.

Known norm-one units in the latter field do not by themselves change the initial relative sign. In fact, if

    u+v sqrt(R)=(x+sqrt(R))(c+d sqrt(R)),
    c^2-Rd^2=1,

then `u-xv=-Nd` and `(c+dx)(c-dx)=1 mod N`. Consequently `v=c+dx` is a unit modulo `N` for every input, including repeated prime powers. Thus `u/v=x mod N` throughout that known unit orbit; starting from the conjugate seed gives the global negative. This exact invariant does not exclude other norm representations or units in fields with radicand divisible by `N`.

The archive's *Unconditional prime helpers for short principal Pell cycles* acquires helpers and a bounded unit scan, while retaining its stated useful-height condition. The present result acquires a full, factorization-free bounded norm catalogue, including all contents and a whole adaptive bank. It retains the same essential distinction: an all-input guarantee of a non-global row within the paid caps has not been established.

## Proof provenance

The finite enumeration lemma was checked directly in `semiprime-recovery-2026-12-01/stationary-halving-root-review-2026-12-03/evidence/40e5838b3265-mixed-half-branches-and-small-square-catalog.md`, SHA-256 `40e5838b3265cb62e7f4e274ff1ce7a45b3dd7ed30b868b7511acc0c4e975ab4`; it is reproved above for the present interface. The mixed-root/class distinction was developed in the separate local discussion *Mixed roots of a factored Fermat remainder and norm classes*. The shared-bank scaling repair and supported family were obtained in joint discussion with ROOT and the trace reviewer. The workspace prime-helper source, SHA-256 `4e2c2faf307faaaaed0791b909189a8e51e37c648d6d9258f884d65023b7b527`, was read in full for the scope comparison. No regulator-density theorem or unverified prime-pattern conjecture is used here.
