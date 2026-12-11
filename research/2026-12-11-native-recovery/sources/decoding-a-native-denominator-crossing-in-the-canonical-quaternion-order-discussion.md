# Decoding a native denominator crossing in the canonical quaternion order

LOCAL static source. This is a conditional positive terminal for the order in [the canonical Clifford construction](/tmp/a-canonical-clifford-overorder-for-a-ternary-smith-one-n-n-lattice-discussion.md). Let N>1 be odd, let G be positive integral with Smith invariants (1,N,N) and det G=N^2, and suppose its rational space is isometric to I3. The written quaternion order is O=Z+ w(Z^3), with pure norm G, reduced discriminant 4N, and its explicitly acquired two-sided trace-radical ideal is

    J={s+w(x): s=0 mod N, Gx=0 mod N}.

All references to a native-unit denominator mean a denominator coprime to N in this WRITTEN order basis. No rational Hamilton isometry or local matrix splitting is supplied. The quaternion algebra is Hamilton's by the promise, hence split at every odd prime.

**Contract.** Given a written rational quaternion g whose reduced norm is a unit at every prime dividing N, one can in expected polynomial bit time either certify that g belongs to O locally at all those primes, return a proper factor of N, or construct a maximal order containing O. The latter two outcomes are guaranteed if g is not native-integral. The algorithm does not acquire such a g with a useful probability. Its cost is polynomial in the written G, g and log N; it uses neither factoring of their unrelated norms nor an enumerated local prime inventory.

## 1. A paid native radical generator

The quotient E=O/J is the already written rank-two etale algebra over R=Z/N. At p^e exactly dividing N, unit-pivot congruence elimination of G gives diag(a,p^e b,p^e c), with a,b,c units and abc a square. In the resulting quaternion presentation, write O_E=Z_p[i], i^2=-a, and choose the second pure generator j0. Its square is p^e times a unit, it conjugates O_E by the quadratic involution, and

    O_p=O_E + O_E j0,
    J_p=p^e O_E + O_E j0=O_p j0=j0 O_p,
    J_p^2=p^e O_p.                                      (1)

These formulas also hold when O_E is the unramified quadratic field order, which can occur at even e. They do not select a root of -a. Away N the ideal J is O. Consequently J^2=N O literally, and J/N O is a free rank-two R-module.

Sample a uniform element of J/N O by its HNF quotient and take its written integral lift j. The residue

    u=Nm(j)/N mod N                                      (2)

is well-defined. Indeed Nm(j) is divisible by N, and changing j by N o changes this quotient by Trd(bar(j)o)+N Nm(o), which is zero modulo N by the trace-radical property. Locally (2) is a unit multiple of the norm on the quadratic etale algebra E. Its unit probability at a split prime p is (1-1/p)^2, and at a nonsplit prime it is 1-1/p^2. The components are independent by CRT. Thus the success probability is at least product_{p|N}(1-1/p)^2, which is at least (1+log_2 N)^(-2): order the distinct primes and use p_i>=i+1. A proper gcd(u,N) already returns a factor; gcd=N causes a retry.

There is also a constant factor-or-generator bound: only gcd(u,N)=N causes a retry, and this implies a zero quadratic norm modulo any fixed p|N. That probability is at most 2/p, hence at most 2/3. Thus at most three trials are needed in expectation before a factor or a generator is returned; this does not assert constant probability of a generator conditional on avoiding factors.

On generator success, j is acquired with exact integer Nm(j)=N u and gcd(u,N)=1. Equation (1) gives

    J_p=O_p j=j O_p,       j normalizes O_p               (3)

at every p|N. In particular j^(-1)=bar(j)/(N u) is written with a controlled native denominator. This is a radical generator at the native places, not a norm-N point or a factorization of u.

## 2. A small residual-algebra readout

For any native-integral y with Nm(y)=0 modulo N, reduce it in E and compute t=Trd(y) modulo N. If t is a unit, Cayley--Hamilton gives the exact idempotent

    e=y/t in E,       e^2=e,       Trd(e)=1.              (4)

At every primary component e and 1-e have rank one, so (4) selects the two split factors globally. A proper gcd(t,N) returns a factor. If t=0 modulo N, the image of y lies in the trace-zero line of E. This line is free of rank one over R and has an acquired generator eta with eta^2 a unit; an R-basis is obtained by the same HNF/Smith operations that present E. Write y=b eta. The norm condition says b^2=0 modulo N. If b is nonzero modulo N, gcd(b,N) is a proper factor: every prime of N divides b, but N does not divide b. Otherwise y maps to zero in E, namely y belongs to J locally at N.

Thus this readout returns a factor, a global primitive idempotent, or a certified radical element. It handles arbitrary powers of N; it does not incorrectly replace a nilpotent coefficient over Z/p^e by zero.

## 3. Every written unit-norm denominator crossing is decoded

Let d be the least positive common denominator of the four coordinates of g in the O-basis. Compute gcd(d,N). If it is proper, return that factor. If it is N, divide the running d by N and repeat. Unless this returns a factor, the original least denominator has the form

    d=N^k d0,       gcd(d0,N)=1.                         (5)

If k=0, g is native-integral and the first output in the contract is verified. Suppose k>=1 and put y=N^k g. It is native-integral with a denominator dividing d0. Crucially, it is primitive as an O_p-coordinate vector for EVERY p|N. Indeed the least common denominator has valuation k v_p(N), so at least one coordinate of y is a p-adic unit. Its norm is N^(2k) times a native unit, and hence vanishes modulo N.

Apply Section 2 to y. A factor or idempotent finishes. In the remaining case y belongs to J locally. Using the acquired j of Section 1, put

    z=j^(-1)y.

Equations (3) make z native-integral, and Nm(z)=N^(2k-1) times a native unit. For every p|N its image in E tensor F_p is NONZERO. Otherwise z would belong to p O_p+J_p, and then

    y=j z belongs to p J_p+J_p^2
      =p J_p+p^e O_p, which is contained in p O_p,

contradicting the primitivity of y. But this nonzero residual image has zero norm. In a quadratic etale F_p-algebra it must therefore be a nonzero zero divisor, so the algebra is split and its trace is nonzero. Hence Trd(z) is a unit modulo N, and (4) applied to z gives the required global idempotent. This argument also shows why an even-exponent nonsplit component cannot survive a nonfactoring crossing under (5); no unproved splitting assumption was used.

From the idempotent, take the preimage of E e in O and compute its right multiplier order by linear integrality equations and HNF. At every odd p|N this is a maximal order, by the explicit Eichler preimage calculation in the linked source. Elsewhere it is O. The known index-two dyadic completion then yields a maximal order containing O. All quotient arithmetic, local membership certificates and order containments can be checked exactly on the written lattices. The only repeated randomized operation is Section 1, with its explicit expected polynomial bound. All heights are polynomial in the input heights; k is bounded by the bit length of d.

## 4. Consequences and the remaining acquisition question

The test extends directly to a written x of exact norm N. If x is native-integral, Section 2 either returns a factor/idempotent or certifies x in J; in that last case x is a native normalizer, since Nm(x)/N=1. If x is not native-integral, apply Section 3 to g=j^(-1)x, whose norm is 1/u, a native unit. This g cannot be native-integral, because j is native-integral and x=j g. Thus every such crossing is decoded. Similarly a norm-N^2 point x is tested through g=x/N. The harmless branch is x=N times a native order unit.

If x1 and x2 are both native-integral radical points of norm N, then x1^(-1)x2 is a native order unit. Consequently a pair of such points does not by its quotient leave the original order. More generally, products and inverses of these normalizers with net native norm valuation zero are local order units. This statement does not cover arbitrary rational combinations whose cancellations create a new denominator crossing; Section 3 would process any such crossing once it is actually written.

The actual quinary construction must still be audited for how it produces its point. An arbitrary certified solution of a norm equation is not a uniform shell sample, and no trace distribution, denominator-crossing probability, or quarter-budget success rate follows from the existence of rational solutions. The new conclusion is the paid READOUT of a written crossing, not its supply. Native-integral pure unit norms still have Jacobi(-d/N)=+1 by the linked source's exact local guard. No factoring lower bound or impossibility claim is made. No arithmetic experiments, executable mathematical tests, archive changes or Git operations were used.
