# Post-affine gate excess and triangular correction bounds

This temporary note gives a finite count, its factor receiver, an exact rewrite of the saved schoolbook pattern, and a bound for a specified affine-normalization rule. No arithmetic target, fixture, or simulation is run. No all-input classical exp(O(Q_N)) factorization theorem follows, where Q_N=(log N)^(1/4)(log log N)^(3/4).

The counting sources were fully read: `/Users/sasha/rumor/marked-affine-and-errors-at-separated-nodes.md`, SHA256 7faaa7085f8d61e1d2f24db47daf228c91b45ec9efd2d82a3246dacda4cc7ac0 (5952 bytes), and `/Users/sasha/rumor/local-operand-corrections-and-syndrome-counts.md`, SHA256 aef3ef7470e21cb62f40008fd38f1d0b7c519f6a841e13a5de623972bf13684b (4745 bytes). The rewrites below preserve accepting assignments and physical fibers. They generally do NOT preserve the entire error-marked polynomial away from X=0.

## 1. A paid count on a supplied chart

Let a consistent affine chart have n free bits and g remaining errors f_i=C_i XOR(A_i AND B_i), with written affine binary forms A_i,B_i,C_i. Their zero-one values define P(X)=sum_w X^(sum_i f_i(w)). All initial affine constraints are already imposed; other constraints must be included among the supplied errors. Put e=2g-n.

Over the integers,

    X^f_i=1+(X-1)(C_i+A_i B_i-2C_i A_i B_i).

Use (X-1)A_i B_i as default. Suppose u factors instead use 1, l use (X-1)C_i, and c use the cubic term. Their scalar coefficient is (X-1)^(g-u)(-2)^c. The remaining product sums to zero if its affine tests “form=1” are inconsistent, and to 2^(n-r) otherwise. There are 2g-2u-l+c tests with multiplicity, so the term's valuation is at least max(c,n-2g+2u+l). Modulo 2^nu only c<nu and 2u+l<=e+nu-1 need be enumerated. Gaussian elimination computes each retained term without expanding dense affine operands. The whole polynomial, including X=0, costs

    (1+g)^O(1+nu+max(0,e)) poly(written size,n,g,nu).          (1)

For parity, nu=1: cubic terms vanish and only 2u+l<=e remain. If e<0, every term sums to an even integer. If n=2g, only the default survives; its parity is the determinant of the matrix of linear parts of A_1,B_1,...,A_g,B_g. Full rank gives one solution for the affine right sides; lower rank gives zero or an even number. This proves the parity operation used below without a 2^g denominator.

A second acquired algorithm uses the minimum dimension s of a subspace meeting every coset D_i=c_i+span(a_i,b_i), where a_i,b_i,c_i are the linear parts. Search by adjoining one of the at most four vectors in a missed coset; increasing depth limits find a minimum space in 4^s polynomial work. Condition on its s shared forms. If the operand map to the 2g bits (A_i,B_i)_i has rank r, its affine image has fibers of size 2^(n-s-r). When n-s-r>=nu the contribution vanishes. Otherwise an explicit syndrome table has at most 2g-n+s+nu-1 bits and counts all local operand choices with their weights. The full price, including discovery, is

    [4^s+2^(max(0,e)+2s+nu)] poly(written size,n,g,nu).        (2)

Neither algorithm supplies small arithmetic parameters.

## 2. Isolation and independent bit readings

For odd composite N, let L=bitlen(N) and p be its least prime divisor. The full dyadic band containing p has upper endpoint at most 2p<p^2. Every divisor in it is a distinct prime, so it contains between one and L proper divisors. Scan O(L) bands, or their polynomially many exact factor-length classes; any nonempty class in the qualifying band still has at most L addresses.

Assume a constructed band chart has affine readouts for the original first-factor bits and one accepting assignment per true divisor. Odd fibers exactly on the true addresses suffice instead, if proved. A conjunction of at most floor(log2 L) address literals isolates one: repeatedly keep the smaller nonempty slice of a varying coordinate. Enumerating all candidate patterns costs exp(O((log L)^2)).

For each pattern query its parity and, independently on that SAME patterned chart, the parity after pinning each address bit to one. On a singleton odd-fiber pattern these are the desired bits. Each call has at most floor(log2 L)+1 extra pins; no L-deep chain of pins is used. Verify every decoded integer by 1<d<N and d|N. Nonisolating patterns need not give valid words.

Alternatively try fresh affine hashes with lengths h=0,...,ceil(log2(2L)). For W>=2 addresses, h=ceil(log2(2W)) gives lambda=W/2^h in (1/4,1/2]. Pairwise independence yields singleton probability at least lambda-lambda^2>=3/16; use h=0 for W=1. The same independent bit readings and exact verification apply. All hash choices, bands, failed attempts and bit queries are charged. Fresh retries give a Las Vegas receiver under the affordable-chart premise; literal enumeration is deterministic.

Adding d affine pins reduces n by at most d and adds no nonlinear equation, so e grows by at most d. A meeting space in (2) projects to one of no larger dimension. For polynomial-size charts, max(0,e)log(2+g)=O(Q_N) suffices for (1) at parity precision, and max(0,e)+s=O(Q_N) suffices for (2), including the sparse pins and literal enumeration.

For an all-input claim, every applicable composite must have a qualifying nonempty band chart constructible at this budget, with correct fibers, affine physical outputs and parameter bounds after the initial constraints. Caps can skip failed or expensive charts but supply no existence or frequency theorem. All attempted constructions, patterns and calls count. No absence conclusion follows from a failed cap or a wrapped count on another band. Handle primes and even inputs first; recursive factorization needs the same guarantee on every composite cofactor.

## 3. The actual full-adder rewrite and raw counts

The saved constructor `/Users/sasha/rumor/wimmelbilder/code/boolean_linear_closure.py`, lines 217–241, writes all partial products and compresses columns. Its full adder is t=x+y, s=t+z, u=xy, v=tz, c=u+v over F2. Remove the private t,u,v, keep s=x+y+z affine, and replace the two nonlinear equations by

    c=xy+xz+yz=x+(x+y)(x+z).                                 (3)

The identity uses x^2=x. A new solution has exactly one old extension t=x+y,u=xy,v=(x+y)z, and the converse holds. The retained equation is still C+AB, with fresh output c. A half adder retains s=x+y,c=xy. This polynomial-work rewrite preserves external pins and accepting fibers, not the error count on rejected assignments.

For the untouched alpha-by-beta pattern with alpha,beta>=2, put a=min(alpha,beta), b=max(alpha,beta). Initially there are alpha beta partial-product tokens. Each full adder reduces the token count by one, each half adder preserves it, and there are alpha+beta final output tokens. Thus F=alpha beta-alpha-beta. If d_j is an initial column size and r_(j-1) the incoming carry count, r_j=floor((d_j+r_(j-1))/2). The rising sizes 1,...,a give a-1 even nontrivial column lengths, the plateau gives none, and the first descending column gives one; later lengths are odd. Hence H=a half adders occur. The final highest column has one token and no further overflow token.

After (3), before further target-dependent nonlinear simplification,

    g_0=alpha beta+F+H=2alpha beta-max(alpha,beta).             (4)

All XOR/NOT wires are affine in these outputs and u=alpha+beta inputs, as priced in `semiprime-recovery-2026-12-01/binomial-elimination-for-weighted-character-sums.md`, lines 88–90. With initial affine rank h_0, n=u+g_0-h_0 and e=g_0-u+h_0. Balanced lengths and the ordinary O(L) input/output pins give untouched e=Theta(L^2). This does not exclude later nonlinear consequences. A one-bit positive odd factor is one, so length-one cases are excluded from proper-factor search or handled directly.

Substituting all p_ij=x_i y_j is also paid in that source, but generally leaves degree-four equations. It does not retain the hypothesis of (1) or (2) automatically.

## 4. Triangular cosets before normalization

Order the original coordinates as u inputs and g_0 fresh outputs z_i. Each source C_i is z_i plus an affine form in earlier coordinates, while A_i,B_i use only earlier coordinates. This includes (3). Every vector of the original coset D_i=C_i^lin+span(A_i^lin,B_i^lin) has coefficient one on z_i and zero on later z_j. Every selection of one vector per coset is independent.

Let H be the h-dimensional span of consistent affine equations. Restriction to their chart is the dual quotient by H. Every selection in projected cosets has triangular lifts, losing rank at most h. Consequently any space meeting all projected cosets satisfies

    s>=max(0,g_0-h).                                         (5)

The offset changes constants and may shift a displayed C_i within the operand span, but does not change the coset. This includes all allowed local choices. It concerns this catalog, not every equivalent encoding.

## 5. Affine combinations with latest-pivot deletion

Begin with h_0 independent affine pins, including ALL externally added pins. On the current chart choose an F2-linear combination of ACTIVE ORIGINAL source equations whose restriction is affine. A constant-one result refutes the chart. Otherwise impose it and delete the LATEST original index j in its nonempty support. A zero restricted combination permits deletion too. Keep all other original source rows unchanged and restrict them to the new chart. This specific latest-pivot rule is part of the statement.

Discovery is polynomial: substitute the affine parametrization into the quadratic rows, compute the kernel of their quadratic coefficient matrix, and impose a resulting affine row by elimination. Every processed nonempty combination deletes a row. Its new constraint and the other rows in its support recover the deleted row on the old chart. Accepting assignments and physical fibers are preserved; the whole marked polynomial need not be.

Before restriction the selected combination is z_j+R(earlier coordinates). On the current chart R is affine and constant on fibers of projection to those earlier coordinates. It therefore descends to an affine function on that projected affine subspace, and extends affinely to the earlier ambient space by a linear solve. The imposed equation has a lift v_j=z_j+ell_j(earlier coordinates) whose linear part belongs to the FINAL affine row space. This lift need not be in j's own operand coset; its triangular pivot suffices.

After r deletions let g'=g_0-r and h be final affine rank. Lift representatives from the active projected cosets in a meeting space U, and complete them with the r deleted-pivot lifts. All g_0 vectors are triangular and independent, with the deleted lifts in H. Therefore

    s>=max(0,g_0-h)>=max(0,g'-h_0),                           (6)
    r<=h<=h_0+r,       n_final=u+g_0-h,
    g'-u<=e_final=2g'-n_final<=g'-u+h_0.                     (7)

Each deletion adds at most one affine row, giving the upper bound on h. Its r independent deleted lifts give h>=r. This covers individual source equations becoming affine and the specified affine row-span procedure. It does NOT cover arbitrary retained-equation bases, polynomial-multiple closure, higher-degree learned consequences, replacement quadratic generators, or a different circuit catalog.

For the actual arithmetic pattern, (6) requires g'<=h_0+s for a small common-correction space after THIS pass; (7) constrains its real excess. The pass and resulting parameters are computable and charged. No all-input bound on the gates left by propagation is supplied. Target constants can change that propagation, so (4) is not a claim about the final normalized core. A uniformly affordable final chart for the actual suitable factor bands remains unproved.
