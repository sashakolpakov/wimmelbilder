# Shifted common divisors and rational square-root addresses

Local static calculation, 2026-12-11. No experiments, Git operations, or publication edits. The objective is an actual all-input classical expected L_N[1/4,O(1)] factorization supplier. The following calculations give priced completions and scoped coverage estimates; they do not attain that objective.

Fix separated prime bands X<p<=5X/4 and 3X/2<q<=7X/4, with N=pq. Write L=log X and Q=L^(1/4)(log(2+L))^(3/4). The number of such prime pairs is of order X^2/L^2. The separation is essential for the rational square-root count below.

## 1. The exact shifted completion and a degenerate guaranteed gcd

Let k>=1 and a,b be written integers, and put

    d | gcd(kp-a,q-b),       Z=kbp+aq.

Then

    d | kN-ab,
    Z = kN+ab mod d^2,
    kb p^2-Zp+aN=0.                                      (1)

For kb nonzero, a supplied d permits a discriminant scan for Z in a known interval of length O((k|b|+|a|)X). Its literal cost is

    (1+(k|b|+|a|)X/d^2) poly(written bits).

Candidates are checked against N. Degenerate linear cases are checked directly. An unfactored multiple S with common overlap at least D gives the analogous linear-unknown-divisor search for Z, with window exp(2(log D)^2/log S), when log S is of the permitted written size. This is the same supplied-overlap method as the predecessor companion, applied to the product in (1); it does not acquire the overlap.

Cheap binary description alone cannot be used as a restriction on shifted-gcd existence. Choosing a=N, b=1, k=1 gives the identity

    gcd(p-N,q-1)=q-1.

Thus a very large hidden gcd exists for every input with these two written shifts. The associated public multiple kN-ab is zero, and no nonzero overlapping multiple or factor has been supplied. In contrast, a=N-1,b=1 gives a common gcd dividing one. A meaningful supplier must price acquisition, not just exhibit a formula for a large unknown gcd.

## 2. All small numerical shifts, including adaptive choices

Let 1<=k<=H and |a|,|b|<=H, with H=o(X). For fixed k,a,b and g, the positive integers kp-a and q-b are at most 3kX and 3X for large X. There are therefore at most

    floor(3kX/g) floor(3X/g) <= 9kX^2/g^2

integer pairs in the two bands with g dividing both shifted values. Summing over the actual common divisor g>=T, then over all permitted parameters, gives

    #{pairs with some such gcd >=T} << H^4 X^2/T.          (2)

This is a count of all integer pairs; restricting to primes and dividing by the prime-pair population gives proportion O(H^4 L^2/T). In particular, when H=exp(O(Q)) and T=sqrt(X)exp(-O(Q)), the fraction is

    X^(-1/2) exp(O(Q)) L^2 = N^(-1/4+o(1)).              (3)

The choices can depend arbitrarily on N and on earlier computations: the union in (2) already includes the entire parameter universe. The statement does not cover numerically larger shifts with short binary descriptions, nor does it assert that every other possible shifted readout requires this gcd threshold.

## 3. The first input-dependent Fermat shifts satisfy the same census

Now allow a shift which is numerically of size sqrt(N). Let

    A=floor(B sqrt(N))+j,     1<=B<=H,     |j|<=H,
    d=gcd(Bp-A,Bq-A),

where H=exp(O(Q)). For large X, A/B lies strictly between p and q. Write

    Bp=A-du,     Bq=A+dv,

with u,v positive integers. Uniformly on the separated bands,

    u,v=O(BX/d),
    d(v-u)=B(p+q)-2A asymp BX.

The second statement follows because p+q-2sqrt(pq) is a positive constant times X on these bands, while |A-Bsqrt(N)|<=H+1=o(BX).

Set C=d(v-u)+2j and F=d^2uv+j^2. The exact rounding condition

    0 <= B^2N-(A-j)^2 < 2(A-j)+1

is equivalent to

    0 <= A C-F < 2A-2j+1.

Since C asymp BX>2, it places A in

    F/C <= A < (F-2j+1)/(C-2).                            (4)

For every fixed B,j,d,u,v this interval has length O(1): its signed length is

    [2F-C(2j-1)]/[C(C-2)],

and F=O(B^2X^2), C asymp BX, |j|<=H=o(BX). A negative length means no candidate. Thus only O(1) integer A can occur. Reconstructing p,q from A,u,v,d,B is then unique when integral.

For fixed B,j,d there are O((BX/d)^2) possible positive u,v. Summing d>=T gives O(B^2X^2/T) pairs; summing B<=H and |j|<=H gives

    #{pairs with some such d>=T} << H^4 X^2/T.             (5)

Consequently (3) also holds for this genuinely input-dependent family. It includes A=floor(sqrt N)+j and every continued-fraction convergent A/B to sqrt N whose numerical denominator is at most H: the convergent error implies |A-Bsqrt N|<1, so j is one of two bounded choices. No assertion that A is known before N is needed in the count.

Large numerical denominators are not covered. A denominator with few binary bits can be much larger than exp(O(Q)); the bound pays the numerical B^2 inventory and cannot be extended merely by charging log B.

## 4. What a rational shift actually supplies

Suppose gcd(A,B)=1, and let d=gcd(Bp-A,Bq-A). Then

    gcd(AB,d)=1,
    d | A^2-NB^2,
    d | q-p,
    p+q = (A^2+NB^2)(AB)^(-1) mod d^2.                   (6)

For the first identity, any prime common to B and d would divide A. Any prime common to A and d would divide both Bp and Bq, hence B since p and q are distinct. Both contradict primitivity. Subtracting the two shifted values proves d divides q-p; multiplying them proves the remaining relations.

A supplied d>=N^(1/4)exp(-O(Q)) therefore factors a balanced N at target cost by the linear sum residue in (6), irrespective of the numerical height of B. The issue is obtaining that d, or obtaining a useful overlapping subproduct of the explicit norm A^2-NB^2.

In particular, norm +1 or -1 forces d=1. There is an exact invariance under multiplication by a supplied integral Pell unit, stronger than preservation of norm support. Put Delta=q-p. Primitivity gives

    d=gcd(A-Bp,Delta).

For a unit U+V sqrt(N) of norm +1 or -1, the new coordinates are A'=UA+NVB, B'=VA+UB. Their transformation matrix has determinant +1 or -1, so they remain primitive. Modulo Delta one has N=p^2 and

    A'-pB'=(U-pV)(A-pB),
    (U-pV)(U+pV)=+1 or -1 mod Delta.

The multiplier is a unit modulo Delta. Consequently gcd(B'p-A',B'q-A') equals d exactly. Arbitrary binary powers of a supplied Pell unit cannot improve this hidden shifted gcd. This does not prohibit learning the invariant by some other operation. Powers of an initial nonunit raise its norm to a power and preserve its prime support; no exact gcd invariance is claimed for them. Different large-denominator convergents with different norms remain outside this invariant and outside the census (5).

## 5. Power amplification on an existing common-one branch

For an odd prime ell dividing G=gcd(p-1,q-1), the binomial lifting identity gives, for every positive integer E,

    v_ell((p^E-1)(q^E-1))
      =v_ell((p-1)(q-1))+2 v_ell(E).                     (7)

This follows by first removing the ell-unit part of E and then iterating the ordinary odd-prime binomial lift. Thus the extra valuation on this already existing common branch is completely determined by the written exponent E.

Let P_E(S,N) be the integer power-sum polynomial, with P_0=2, P_1=S and P_E=S P_(E-1)-N P_(E-2). For S=p+q it equals p^E+q^E. The polynomial

    P_E(S,N)-N^E-1

is divisible by S-(N+1); substituting the formal roots 1,N proves this exactly. Its derivative at S=N+1 is

    E (N^E-1)/(N-1)=E(1+N+...+N^(E-1)).                 (8)

Equation (7) shows that the extra divisibility from choosing E=N-1 on the common-one branch is not itself new unknown factor-sum information after the known valuation contribution is removed. A direct application of a polynomial small-root method to P_E also has numerical degree E, even though evaluating its recurrence by powering can use a binary exponent. Neither statement excludes a different, genuinely acquired circuit contraction, or new primes that enter the common-power condition outside this old branch.

## 6. The remaining concrete test

The useful next case is a paid family of primitive rational approximants with binary-large denominators and norms carrying a useful common divisor in (6), or an acquired operation on those norms which selects it. Small-denominator continued fractions and arbitrary shifts with small numerical parameters have the uniform coverage bounds above. Arbitrary short descriptions, unchanged-norm Pell orbits, and formal high powers cannot be substituted for that missing acquisition without a new argument. No all-input target-cost source is proved here.
