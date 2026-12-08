# Random affine isolation of the actual divisor core

The divisor branch obtained by fixing the Jacobi switch has a fixed arithmetic core for each N. Resampling discarded Jacobi records does not change it. This note gives a different, fully priced randomization: add affine equations on the actual candidate bits. It proves isolation and the cost of a specified consequence computation, then states the remaining arithmetic hypothesis needed for classical expected L_N[1/4,O(1)] factorization. It does not prove that hypothesis.

Let L=ceil(log_2(N+1)) and Q_N=(log N)^(1/4)(log log N)^(3/4) for sufficiently large N. Preprocess even inputs and test primality by polynomial-bit algorithms. For an odd composite define

    S_N={c: 3<=c<N, c odd and nonsquare, c divides N}.

This set is nonempty because it contains every prime divisor of N. Write c in L bits. A fixed Boolean circuit for eligibility and N mod c=0 has polynomial size and a unique gate transcript for each accepted c. On the invalid input c=0 use a safe denominator1; the eligibility check rejects that input. Its standard equations over F_2 have degree at most two. All variables are explicitly listed; original candidate bits remain named coordinates or tracked affine readouts. No factor is supplied to this construction.

## Division states can be replaced without guessing them

There is also a polynomial-size unique-extension encoding using two L-bit operands, eligibility of c, the ranges 1<=q<2^L and 1<=c<2^L, and the exact 2L-bit product equation c*q=N. For each c in S_N the quotient q is unique. Equality of only a truncated product would be a different condition.

The two encodings have polynomial-time witness conversions. In particular, a valid product pair reconstructs every restoring-division state. For 0<=i<=L put s=L-i, N_i=floor(N/2^s), Q_i=floor(q/2^s), and

    r_i=N_i-c Q_i=floor(c*(q mod 2^s)/2^s).

Thus 0<=r_i<c, r_0=r_L=0. The recurrence r_i=2r_(i-1)+N's next bit-c*(q's next bit) is precisely restoring division: its comparison bit is uniquely determined because 0<=2r_(i-1)+N's next bit<2c. All intermediate inequalities follow from c*q=N and these ranges. This removes any need to guess a separate remainder trajectory. It does not bound the rank, inference degree, or contraction width of the resulting multiplication equations.

## A public affine hash isolates a candidate

Use one fixed-length fair-bit draw to choose the width: draw J uniformly from {0,...,2^a-1}, where a=ceil(log_2(L+1)), and abort if J>L. Otherwise set k=J+1, choose a uniform matrix A in F_2^(k by L), and an independent uniform b in F_2^k. Conditional on proceeding, k is uniform on {1,...,L+1}; the probability of proceeding is at least1/2. No rejection loop is used. Add the literal affine equations A*c=b. Their generation and representation use O(L^2) bits and polynomial work. The hash is on the candidate address, not on its possibly numerous internal wire positions. Unique auxiliary transcripts ensure that a singleton candidate is also a singleton full solution.

For any fixed nonempty S subset of F_2^L of size M, let Z be the number of its points satisfying the hash. Distinct points have independent match indicators: each row of (A,b) gives two independent uniform evaluations at two distinct addresses, and rows are independent. For a fixed k, with p=2^(-k) and lambda=M p,

    E Z=lambda,    E[Z(Z-1)]=M(M-1)p^2.

Pointwise, 1{Z=1}>=Z-Z(Z-1). Take k*=ceil(log_2 M)+1, which belongs to the sampled range even when M=2^L. Then lambda is in (1/4,1/2], so

    Pr(Z=1 | k=k*) >= lambda-lambda^2 >=3/16,
    Pr(Z=1 and the width draw proceeds) >=3/[32(L+1)].

This is the standard affine-hash isolation principle, with the constants derived here. [Valiant and Vazirani, NP is as easy as detecting unique solutions](https://ics.uci.edu/~vazirani/ValVaz.pdf)

For a distinct semiprime S_N consists of its two prime factors. At the particular width k=1, pairwise independence gives Pr(Z=1)=1/2 exactly. The general algorithm need not know that N is a semiprime: it uses the stated random width. Neither calculation locates the isolated point or proves that its defining equations are easy to solve.

## A charged consequence computation

Fix an integer d>=2 and let n be the number of variables in the chosen fixed encoding before hashing. Work in the Boolean quotient x_i^2=x_i over F_2. Let P_<=e be the multilinear polynomials of degree at most e, of dimension C_e(n)=sum_(j<=min(e,n))binom(n,j). Starting from the span V of the original quadratic equations and the affine hash rows, compute the least fixed point of

    V -> (V + sum_i x_i V) intersect P_<=d.

The ambient rows have degree at most d+1; cancellations between products from different i are retained. A degree-ordered elimination matrix and a queue of newly discovered degree-at-most-d basis rows suffice. At most C_d(n) low rows are queued, each requesting n products, with C_(d+1)(n) ambient columns. Dense elimination gives n^O(d) coefficient-bit work, including the polynomial input rows. This is the degree-d version of the existing filtered worklist proof. [Incremental quadratic saturation](external-read-snapshot-incremental-quadratic-saturation-11877-2026-12-07.md)

Extract all affine consequences, reject a contradiction, or parameterize their solution space injectively. Substitute in the retained consequence rows and the original equations, update the candidate readouts, and repeat on the new chart. Each nontrivial chart change eliminates a variable, so at most n such changes retain the n^O(d) bound. Soundness uses local multiplication and row addition. Expanded certificates in the original generators need not have degree d; no stronger polynomial-calculus convention is assumed.

Keep the restricted ORIGINAL quadratic equations for the final solution test. Derived higher-degree rows supply sound affine consequences; they are not silently treated as quadratic equations in a Gauss-sum calculation. These original equations on the resulting affine chart have exactly the original hashed solution set, because every imposed affine row is a consequence. If h free variables remain, enumerating their 2^h assignments and checking the original equations and the reconstructed divisor costs 2^h poly(n,L). Thus a public cap B gives a paid attempt of cost

    n^O(d) + 2^B poly(n,L),

which rejects if h>B and otherwise returns a verified proper divisor if found. It does not need to decide whether the hash was a singleton.

One can instead normalize the restricted original quadratic rows and test a rank cap R, as in the existing receiver. Here h is the number of free variables after this affine normalization, and r is the remaining independent quadratic coefficient-row rank. A nonempty normalized system has an indicator of Boolean degree at most2r, hence at least2^(h-2r) solutions. On a singleton hash this implies h<=2r. Therefore a small residual-rank hypothesis also yields the preceding dimension cap, with B=2R. The usual quadratic Gauss-sum method can retain its smaller 2^R invoice; no new higher-degree counting oracle is supplied here.

## The precise missing arithmetic theorem

For the explicitly chosen divider or product encoding, let I_N be the singleton event under the public hash law above, taken to be false on a width-draw abort. Suppose there are uniform public parameters d_N>=2 and B_N, computable within the stated attempt budget, with

    d_N log(n_N+1)+B_N=O(Q_N),

and, for every sufficiently large odd composite N,

    Pr(the stated consequence computation leaves h<=B_N | I_N)
       >= exp(-a Q_N)

for a fixed constant a. All encoding, normalization, readout, and validation costs are included in the attempt bound. Then one fresh attempt succeeds with probability at least

    3 exp(-a Q_N)/[32(L+1)],

and has deterministic exp(O(Q_N)) work. Independent retries therefore have expected exp(O(Q_N)) bit work. Racing with deterministic trial division handles a finite exceptional input range without knowing its boundary. Verified recursive splitting and polynomial-time primality tests give the same all-input complete-factorization bound, provided the parameters and conditional hypothesis hold uniformly at every composite recursion node. This uses a source condition on the joint event: the proved marginal isolation probability does not justify intersecting it with a separately favorable rank event.

The stronger special case that closure fixes every variable of sufficiently many isolated systems also suffices. Uniqueness alone does not imply it. A singleton Boolean solution has all coordinate equations in its full vanishing ideal, but this gives no certificate that the specified bounded-degree inference rules derive them within the charged budget.

This randomization is present in the final arithmetic core, unlike the discarded Jacobi suffix. The saving still requires a theorem about that core. Polynomial-time equivalence between division and product encodings need not preserve inference degree or quadratic rank. No uniform bound of the required form is established here, and this conditional reduction is not an achieved L_N[1/4,O(1)] algorithm.
