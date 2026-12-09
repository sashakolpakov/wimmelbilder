# Prescribed four-square endpoints through unimodular lattice changes

9 December 2026. Reviewed publication. A primitive integer vector of odd norm can be compressed to any supplied primitive four-square representation of that norm, through a written change of integral unimodular ambient lattice that is trivial locally at the norm's prime divisors. The endpoint and its cyclic discriminant mark can therefore be prescribed before the compression. This operation does not supply an integral isometry between the original and final orthogonal complements. No arithmetic experiment was used.

Let N>1 be odd, d>=4, and v in Z^d with |v|^2=N. Let q in Z^4 be primitive with |q|^2=N, and write q0=(q,0,...,0) in Z^d. In polynomial bit work in d and logN, the algorithm either returns a verified proper divisor of N or constructs a rational orthogonal matrix R such that

    Rv=q0, and R,R^(-1) are integral over Z_p for every p|N.       (1)

It then gives an explicitly based integral unimodular lattice Lambda containing v, agrees with Z^d at every p|N, and splits off d-4 unit axes orthogonal to v. Deleting those axes leaves the supplied q in the standard Z^4. The construction after q is supplied is deterministic. A primitive q is acquired in expected polynomial bit work by [Primitive seeds and uniform four-square conditionals](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md), Section1; its deduction of primitive output from the Pollack--Trevino algorithm is part of that reviewed source.

## 1. An N-unit reflection denominator

First compute the coordinate content g of v. If g>1, then g^2 divides N and 1<g<N, so return g. We may therefore assume v primitive. Test gcd(v_i,N) and gcd(q_j,N) for each coordinate. Return any proper divisor encountered. Otherwise each such gcd is either1 orN, and there must be coordinates v_i and q_j that are units modulo N: if none existed, N would divide every coordinate of the corresponding primitive vector.

Choose a signed permutation S of d coordinates placing q_j at coordinate i of a=S q0. Let a' be obtained by changing that one coordinate's sign, and put

    b=v dot a, b'=v dot a'=b-2v_i q_j.                            (2)

Test gcd(b,N), gcd(b',N). A proper gcd is again a verified exit. If no such exit occurs, at least one of b,b' is a unit modulo N, since their difference is a unit modulo the odd integer N. Replace S,a,b by the selected choice. This uses O(d) gcd tests and two dot products; a larger O(d^2) probe inventory would also suffice.

Set u=v-a. The selected b is a unit modulo N, so b is not N and u is nonzero. The ordinary Householder reflection

    H=I-2u u^t/(u^t u),  u^t u=2(N-b),  R=S^(-1)H               (3)

satisfies Hv=a and (1). Every entry denominator of H divides N-b, which is coprime to N; the same is true of H^(-1)=H. Thus R is orthogonal and integral in both directions at every prime dividing N. The vectors have O(logN) coordinate bits and the matrix entries have polynomial bit height. No factorization of N or of N-b is needed.

## 2. The complete ambient change is explicit

Define directly

    Lambda=R^(-1) Z^d.                                          (4)

The displayed basis R^(-1) has Gram I_d, so Lambda is an integral unimodular lattice without any classification or search. It contains v because Rv=q0 is integral. Equation(1) gives Lambda_p=Z_p^d for every p|N.

For j=5,...,d let w_j=R^(-1)e_j. These are orthonormal unit vectors of Lambda and are orthogonal to v. They split off integrally. Their orthogonal complement is

    M=R^(-1)(Z^4 x {0}^{d-4}),                                  (5)

and R identifies M isometrically with Z^4, carrying v to the prescribed q. Every object in (4)--(5) has a written rational basis of polynomial bit height. In particular, this construction needs neither a large glue-label inventory nor a high-rank isometry oracle.

The adjective integral refers to the pairing on Lambda. Its displayed coordinates in the old Euclidean space need not be integers. In general Lambda is different from the original Z^d. Equation(4) is a permitted change of ambient lattice, not an assertion that R preserves the original integer lattice.

## 3. The cyclic discriminant marking is synchronized

Put K0=v^perp intersect Z^d. Primitivity of v and unimodularity give det K0=N and a cyclic discriminant group of order N. Compute z in Z^d with v dot z=1. Its canonical anti-gluing generator is

    gamma0=[z-v/N] in K0^*/K0,  (gamma0,gamma0)=-1/N modZ.        (6)

Likewise K1=v^perp intersect Lambda has order-N cyclic discriminant, and

    R K1=(q^perp intersect Z^4) orthogonal-sum Z^(d-4).            (7)

Choose zq in Z^4 with q dot zq=1 and set z1=R^(-1)(zq,0). Then z1 lies in Lambda and v dot z1=1. At every p|N, both z and z1 belong to the same local lattice Z_p^d=Lambda_p, and their difference is in the common local orthogonal complement. Consequently the local identity K0,p=K1,p takes gamma0 to gamma1=[z1-v/N]. Applying R and deleting the unimodular axes takes gamma1 to

    gammaq=[zq-q/N] in (q^perp intersect Z^4)^*/(q^perp intersect Z^4). (8)

These are explicit synchronized identifications of the entire order-N discriminant groups: there are no other primary parts. Relative to the canonical generators(6),(8), every local scalar is +1. Allowing the global replacement q by -q can only introduce the corresponding common global sign; no independent choice of signs at the primes of N is supplied.

## 4. What the endpoint comparison would still need

An integral comparison of two cyclic-discriminant complements can act by a scalar a modulo N with a^2=1, and a mixed local sign gives a factor through gcd(a-1,N). The integral comparison is an additional object. Here the known maps identify K0 with K1 only locally at p|N, and identify K1 globally with the stabilized final complement in (7). They do not give a global integral isometry from K0 to that stabilized complement. The fact that the original and new ambient lattices are both unimodular does not change this distinction. See [Components of integral frames and rational spinor norms](discriminant-components-and-rational-spinor-norms.md) for the corresponding local comparison identities.

The endpoint q may be fixed before inspecting v, or independently drawn from any already acquired primitive four-square law. Therefore reaching a small-rank norm-N vector while preserving a synchronized order-N marking is compatible with an entirely prescribed endpoint. No useful distribution of mixed discriminant signs, collision, or complement isometry follows from rank reduction alone. This calibrates precisely that implication; it is not a lower bound on other uses of the written transport or on factoring algorithms.

Review receipt: ROOT proposed the real Householder calibration; the supplier reviewer derived the two-probe construction, direct pullback lattice, and explicit marking. The author, ROOT, and the structured-frame reviewer read the complete 6970-byte draft, SHA256 `3f557a77a58939445e457a50545ab5134bdb1ce85efe506df438d98cc4c459ba`, and checked the denominator, lattice, and marking claims. Publication changes only this receipt and the status line.
