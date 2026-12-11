# Factor-sum recovery from an unfactored shared-predecessor multiple

Let N=pq for distinct odd primes with p<=q<=Cp, where C is a fixed integer constant. Put G=gcd(p-1,q-1). A supplied integer need not identify G, or even be factored, to be useful: sufficiently large overlap with G allows a deterministic small-root search for p+q. This note proves the exact cost, gives a factor-free overlap identity, and supplies an N-only application to factored smooth parts with sparse extraneous prime support. It does not acquire useful overlap on every input.

Write L=log N and Q=L^(1/4)(log(2+L))^(3/4). All logarithms in these expressions are natural. No arithmetic experiments or unproved lattice independence assumptions are used.

## 1. The overlap theorem

Supply integers S,D with 2<=D<=S and log S=O(L). There is a deterministic algorithm with bit cost

    (1+sqrt(N)/Y) poly(log N+log S),
    Y=exp(2(log D)^2/log S),                                 (1)

which returns verified proper factors whenever

    gcd(G,S)>=D.                                            (2)

Its running-time bound holds also when (2) fails; in that case it may report no factor. The hidden overlap is a success premise, not an extra input or a publicly available test. The algorithm never factors S or enumerates its divisors.

For the true sum s=p+q, let F(T)=T-(N+1). Since F(s)=-(p-1)(q-1),

    gcd(S^2,F(s)) >= gcd(S,G)^2 >= D^2.                     (3)

The sum s lies in a known integer interval of length O_C(sqrt N), for example from 2 floor(sqrt N) to (C+1) ceil(sqrt N). Applying the monic linear unknown-divisor small-root construction to (3) in consecutive short intervals gives (1). Every candidate s is checked by testing that s^2-4N is a nonnegative integer square and that the two resulting integers are proper factors whose product is N. The finite lattice proof, including exact parameter decisions, is given in Section 3.

There is a stronger identity whenever S divides N-1:

    gcd(S^2,N+1-p-q) = gcd(S,G)^2.                          (4)

Indeed, write p-1=Ga and q-1=Gb with gcd(a,b)=1. Then

    (N-1)/G=Gab+a+b

is coprime to ab. At a prime dividing ab, its exponent in S is at most its exponent in G, because S divides N-1. At a prime not dividing ab, its exponent in (p-1)(q-1) is exactly twice its exponent in G. Taking the minimum with twice the S-exponent proves (4), including all prime powers. No factorization is needed to state or apply this identity.

## 2. The amount of useful overlap at the critical scale

For comparison, a supplied common sub-divisor d|G gives p+q=N+1 mod d^2, so an elementary discriminant scan costs

    (1+sqrt(N)/d^2) poly(log N).                            (5)

Equation (1) replaces that written common divisor by an unfactored multiple whose common part is unknown. The smaller window is the explicit price of the extra factors.

To describe this price, put

    g0=log G,    x=log gcd(G,S),    z=log S-x >= 0.

The best overlap exponent in (1), if the exact overlap were used as the threshold, is

    I(S)=2x^2/(x+z)=2x-2xz/(x+z).                          (6)

Suppose g0=L/4+O(Q). Then

    I(S)>=L/2-O(Q)

is equivalent, up to constants in O(Q), to

    g0-x=O(Q),    z=O(Q).                                  (7)

For necessity, I(S)<=2x and x<=g0 give the first condition. The lost term 2xz/(x+z) is O(Q), while x is comparable to L. If z>=x that term is at least x, impossible for large N; if z<x it is at least z. Conversely, (7) gives I(S)>=2x-2z>=L/2-O(Q).

Thus near G=N^(1/4), the multiple must omit only O(Q) common logarithmic mass and add only O(Q) irrelevant logarithmic mass. It may still have an enormous number of divisors. This criterion does not assume that x or z can be computed. With public constants bounding (7), a public lower threshold D=N^(1/4)exp(-O(Q)), rounded downward to an integer, suffices for the algorithm.

The completely public choice S=N-1 has I(S)=2(log G)^2/log(N-1). At G=N^(1/4+o(1)) its window is N^(1/8+o(1)), so this choice alone does not give the target cost. This observation concerns the displayed contractor, not all possible uses of N-1.

## 3. A uniform finite lattice proof

Set U=S^2, T=D^2, beta=log T/log U, and

    n=4(bitlen(U)+3),    m=floor(n beta).

Determine m exactly by the comparisons U^m<=T^n<U^(m+1). In a window beginning at an integer b, write

    F_b(Z)=Z+b-(N+1),

reducing its constant coefficient modulo U. Use the n polynomials

    U^(m-i) F_b(Z)^i             (0<=i<m),
    Z^j F_b(Z)^m                (0<=j<n-m).

Their degrees are 0,...,n-1. After scaling coefficient column j by H^j, their full-rank integer lattice has determinant

    U^(m(m+1)/2) H^(n(n-1)/2).                              (8)

At a target z, every generator is divisible by gcd(U,F_b(z))^m, whose size is at least T^m. LLL supplies a nonzero integer polynomial g of degree below n whose value for |z|<=H obeys

    |g(z)| <= n 2^((n-1)/4)
              U^(m(m+1)/(2n)) H^((n-1)/2).                 (9)

This uses the standard first-vector bound and Cauchy--Schwarz. The norm estimate and polynomial bit algorithm are [Lenstra--Lenstra--Lovasz, Proposition 1.6, equation (1.9), and Section 3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf). The unknown-divisor theorem is also stated in [May, Theorems 6--7, printed pp.34--37](https://digital.ub.uni-paderborn.de/hsmig/download/pdf/3235#page=38). Here the parameters are explicit and uniform in beta.

Let Y=U^(beta^2), which equals the expression in (1). If Y>=16 and H<=Y/8, the right side of (9) is strictly below T^m. To verify this, use

    m beta-m(m+1)/(2n) >= n beta^2/2-1/(2n)-beta/2.

The base-two logarithm of T^m divided by the right side of (9) is then at least

    5(n-1)/4-log_2 n-(1/(2n)+beta/2)log_2 U > 0.             (10)

The final inequality follows from beta<=1, n>=16 and log_2 U<n/4. Hence divisibility forces g(z)=0 over the integers.

No numerical comparison with the generally irrational Y is required. Test the dyadic integers H<=U using the exact certificate

    n^(4n) 2^(n(n-1)) U^(2m(m+1)) H^(2n(n-1)) < T^(4mn).   (11)

This is (9)'s bound raised to the power 4n. Choose the largest successful H; if none succeeds, scan one integer at a time. When Y>=16, every H<=Y/8 is certified, so the chosen H is at least Y/16. If no certificate succeeds, Y<16 and the direct scan still meets (1). Testing all dyadic choices and (11) costs polynomial bit work. The case m=n simply has no second family and the determinant remains (8).

Cover the integer factor-sum interval by windows of H+1 consecutive integers. List all integer roots of g using rational polynomial factorization, retain those in the window, check the original gcd threshold and the final discriminant, and discard all other candidates. Each polynomial has fewer than n roots. Its degree and coefficient lengths, as well as the lattice entries and the integers in (11), are polynomial in the input bit lengths. The content of g is removed by a gcd, not by integer factorization. No inverse modulo U occurs, so even S and composite unknown divisors pose no additional condition. This proves the full bit invoice (1), including failed windows and candidates.

## 4. Acquiring a suitable multiple from a smooth predecessor part

For a supplied numerical B, trial division computes the full B-smooth part S_B of N-1 with its factorization in O(B poly(L)) bit work. When S_B>=D>=2, applying Section 1 directly to S_B costs

    (B+1+sqrt(N)/Y) poly(L),                               (12)

with no divisor-count factor. This is an N-only algorithm, with the explicit success condition gcd(G,S_B)>=D. Smoothness of G by itself is insufficient: if G is entirely B-smooth and H=(N-1)/G, then S_B=G H_B. At the critical scale, (7) requires log H_B=O(Q). There is no general small-noise assertion here.

Suppose G is squarefree. Replace S_B by its radical R, which is obtained from the supplied trial factorization. Then

    gcd(G,R)=gcd(G,S_B),

so all prime-power multiplicity noise is removed without any loss of common mass. This is a useful deterministic improvement before the small-root search.

Here is a more general explicit completeness statement for sparse extraneous support. Fix public constants for the following promises: G is squarefree and B-smooth, log G=L/4+O(Q), and there is a set J of at most k prime divisors of R, all absent from G, such that

    log((R/product_{ell in J} ell)/G)=O(Q).                 (13)

The set J is not supplied. Enumerate all subsets of at most k primes from the known prime list of R, forming their complementary products R_J. With a sufficiently large public constant A, set

    D=floor(N^(1/4)exp(-A Q))

and retain only candidates satisfying

    D<=R_J<=N^(1/4)exp(A Q).                               (14)

Rounded bounds with a constant slack are enough; bounded small inputs with D<2 can be handled directly. The promised member survives (14), has gcd(G,R_J)=G>=D, and therefore factors N. Every retained member, successful or not, has Y>=sqrt(N)exp(-O_A(Q)) just from (14) and the public D. Thus every attempted lattice call has the target-scale cap; no failed branch is hidden in the guarantee.

If r=omega(R), the literal menu size is

    K=sum_{j=0}^{min(k,r)} binom(r,j).

For 1<=k<=r/2, log K=O(k log(er/k)); for k=0 the menu has one member. Therefore B<=exp(O(Q)) and log K=O(Q) give a classical exp(O(Q)) bit algorithm on this stated input class. The displayed bound on k is one sufficient menu-size condition, even when r is large and the original S_B has far more than exp(O(Q)) divisors. Taking all subsets is also affordable when r=O(Q). This guarantee does not assert that k is small on arbitrary inputs. For nonsquarefree G, radicalization can lose substantial common mass; no general remedy from power-layer splitting alone is claimed.

## 5. Relation to the target and existing results

The supplied-common-divisor completion is classical in spirit; Hinek separates it from acquiring the common divisor in [Chapter 6, printed pp.108--112](https://dspacemainprd01.lib.uwaterloo.ca/server/api/core/bitstreams/c1baec8e-ba2e-49ab-8439-11a60b3957fa/content#page=126). The workspace's exact fourth-power residue receiver, `round53_residue_lattice.md`, and the archived [affine outside-window receiver](https://github.com/sashakolpakov/wimmelbilder/blob/ca1ab9bc1e50118834ecbbbd59ea9b44141c8802/research/2026-12-09/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md) use the same underlying univariate lattice method for different supplied information. The new transfer here is the factor-sum congruence (3), its exact version (4), and the resulting ability to use an unfactored overlapping multiple without a divisor list.

The positive operations in Sections 1 and 4 have complete invoices. They do not establish an all-input L_N[1/4,O(1)] factoring algorithm. What remains is to acquire, on every input, a target-sized family of multiples whose common overlap satisfies (7), or a different source that bypasses that requirement. Merely knowing G|N-1 or that G is smooth does not supply this guarantee.
