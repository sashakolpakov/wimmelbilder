# Source mass of reduced quadratic norm squareclasses

Let N be the product of two distinct odd primes, n its bit length, and take a finite menu of known factored, odd squarefree multipliers t coprime to N. Write d=tN, K=Q(sqrt(-d)), D for its fundamental discriminant, Δ=|D|, G=Cl(K), h=|G| and g=|G[2]|. Set M=8N times the product of the distinct auxiliary primes in the entire menu. All prices below include the bit length of M. A nonunit gcd discovered on N can exit with a factor.

## A single source for the menu

Take X=M^100. In each raw attempt sample h0 uniformly mod M and retain a unit. Draw q uniformly among the integers in (X/2,X] congruent to h0² mod M, test primality and apply the public rational tent weight used in the prime-source receipt. Redraw h0 on every retry. The aligned interval has precisely X/(2M) candidates for each residue. The public weight v(t) (t=q/X) is t(t−1/2) below 3/4 and t(1−t) above 3/4. It is bounded by 3/16. Every admissible q has equally many preimages h0, and the conditional law of h0 mod N is uniform on all four roots. Fairly choose the prime ideal orientation in each field, using only public prime-field arithmetic and coins independent of h0. The same h0 used in several fields carries one original tag.

For the analytic proof put E=Q(i,sqrt(2),sqrt(ell*) for odd ell|M), ell*=(-1)^((ell−1)/2)ell. Primes q coprime to M split in E exactly when q is a unit square mod M. Its degree is the size of the squaring kernel on units mod M. For each field let H be its Hilbert class field. Gal(H/Q) is generalized dihedral on G. Its maximal abelian subfield is H^(G²), multiquadratic and unramified outside the primes of 2d. Every quadratic subfield of this maximal abelian field lies in E, by its squarefree radicand. Conversely H∩E is abelian over Q. Hence H∩E=H^(G²), even when the menu contains auxiliary primes outside d. It follows that Gal(HE/E)=G². A split prime has a pair of inverse oriented classes, with the fair coin giving the correct weight also for self-inverse classes.

Use the project's [fixed Hecke zero-free strip](https://hexagonmath.org/pdf/2610.00200v2) and the [abelian Hecke explicit formula](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko-dyslexic.pdf). In HE/K all characters have finite conductor dividing M O_K: a character extends from the subgroup of Gal(H/K)×Gal(E/K) to the product, the H character is unramified and an E character is induced from a Dirichlet character by norm. Thus the log analytic conductor is O(log M). For each Frobenius element, character orthogonality and the fixed-strip tent estimate give the log-weighted degree-one prime-ideal count
     
    c X/[HE:K] + O(X^(31/32) polylog M + sqrt(X) polylog X),

with the same c>0 for all elements. The second term permits removing higher prime powers and higher residue degrees. The relative error tends to zero faster than 1/log X, since [HE:K]≤h [E:Q]≪M^(3/2) log M. Removing the log q weight changes relative frequencies by 1+O(1/log X) in this annulus. This uses the individual character estimate, not merely the total prime-ideal count. H, E, ideal classes, and the unknown factors of N are proof devices only. After the tent and prime gates **each oriented class in G² has probability (1+O(1/log X))/|G²|**. This is a marginal for each field; the joint field labels for the same q need not be independent.

There are (X/2)φ(M)/(M [E:Q]) candidate unit-square integers. Primality plus the public tent has conditional acceptance ≫M/(φ(M) log X); the raw unit gate has probability φ(M)/M. Thus the expected raw proposal count is O(log X). q has O(log M) bits. The policy has polynomial total cost in the written menu, with no factoring callback.

## What this supplies for one reduced norm per seed

Use the leading A of the canonical positive definite reduced norm form of the acquired ideal I_q. Put W=sqrt(Δ/3). Then A≤W and Norm(beta)=q A for the first reduced basis vector beta in I_q. Evaluation sqrt(-d)→0 mod N is legal (divide by 2 in the maximal-order odd-discriminant model). This yields A=q u² mod N with a public unit u whenever A is an N-unit. In the square case increased source window never increases the reduced coefficient bound. For menu entries with W≥N, a whole-N leading gcd is an unaccepted row, not an asserted factor. The distribution statements concern the underlying class shape before this gate. For square-key lower counting below, choose ell not dividing N.

For fixed squarefree u, classes with A=u s² are at most

    C (2^ω(u)/sqrt u) sqrt(W)(1+log W).

Indeed the middle coefficient for fixed A is restricted by B²=D mod 4A and its reduced range |B|≤A. At odd unramified primes there are at most two roots per prime power, at an odd ramified prime exponent one is the only possible positive exponent, and the dyadic contribution is bounded for the fundamental discriminant (for D divisible by 4, work with B/2). Summing O(2^ω(us²)) over s≤sqrt(W/u) gives the bound. The same count over all A gives h≪sqrtΔ logΔ. For the converse magnitude bound h≫sqrtΔ/logΔ, the fixed-strip estimate gives ≫Δ/logΔ split primes in a fixed annulus of scale Δ. Each reduced form represents O(Δ/sqrtΔ) such primes by the elementary ellipse bound in the fixed-field proof.

There are ≫Δ^(1/4)/logΔ principal-genus classes with A a square. Take split primes ell in a fixed subinterval below Δ^(1/4)/2 and prime to 2d. The centered primitive ideal P_ell² has leading A=ell²<sqrtΔ/2 and is reduced since C≥Δ/(4A)>A. Different ell give different canonical classes. The quadratic split-prime count at this scale follows from the same fixed strip. The unit gate passes for these A. Hence the direct square-key probability is between constants times

    (g/h) Δ^(1/4)/logΔ    and    (g/h) Δ^(1/4) logΔ.

This lower count is over the acquired prime source. It does not assume class-number smoothness. For fixed t the probability is Δ^(−1/4) up to powers of logΔ. Conditional on each such public key the saved root splits N with probability 1/2.

## Consequences for rational dependencies

Let p_u be the marginal probability of squarefree kernel u. The multiplicity bound gives p_u≪g(1+logΔ)^2 2^ω(u)/sqrt(Wu). Since 4^ω(u)=tau_4(u) on squarefree u and Σ_{u≤W}tau_4(u)/u≤(1+log W)^4, the probability that two independent seeds in this field have matching rational squareclasses is between 1/floor(W) and O(g²(1+logΔ)^8/sqrtΔ), before censoring rows. For independent seeds in different fields the geometric mean of the respective upper bounds follows from Cauchy-Schwarz. This establishes a rate for equality of rational squareclasses without equating entire reduced forms.

For any fixed k-dimensional rational squareclass subspace U, restrict to the positive part and choose at most k pivot prime coordinates whose joint projection is injective. Each squarefree u in U maps injectively to the product w of its pivot primes. As w|u, the nonpivot factor contributes at most 4/sqrt(6) to 2^ω(u)/sqrt u. For 0<δ≤1/2, Rankin's inequality gives

    Σ_{u∈U, u≤W} 2^ω(u)/sqrt u
      ≪ W^(1/2−δ) exp(O(k^δ/δ)).

This uses the Euler product over the pivot primes of 1+2 p^(−1+δ) and p_i≥i+1. If k≤n^(C log* n), choose δ=1/(4 max(1,C) max(1,log* n)). Also log g=O(logΔ/loglogΔ) by the ramified divisor bound g≪2^ω(2d) and the elementary factorial bound on ω. The probability that a single unpowered leading norm lies in U is at most exp(−Ω(logΔ/log* n)) for sufficiently large n.

Leaving out a seed which occurs exactly once in a putative relation now bounds this type of event even if other independent seeds supplied several rows. Their entire span, plus any fixed public helpers of the allowed rank, is independent of the omitted seed. A union bound over a target-cost menu of such unpowered leading norms is affordable. This conclusion does not price proper gcds, comparisons between methods on the same seed, powered ideal classes, or an odd product of several correlated rows from every odd-occurring seed. The 64-bit real continued-fraction rows came from a powered state and are outside this bound. A useful source mass for these live alternatives remains open.

For that conditioning step, generate each seed's candidate block from its own data and coins under a fixed public menu. An adaptive choice within the menu is covered by the union bound. If the omitted seed affects candidate generation for other blocks, an independent covering menu or a separate estimate is required.
