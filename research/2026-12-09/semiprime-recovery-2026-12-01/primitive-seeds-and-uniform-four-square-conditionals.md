# Primitive seeds and uniform four-square conditionals

For every binary integer \(n\ge0\), there is an exact uniform sampler for the finite set
\[
 \mathcal S_n=\{(x_1,x_2,x_3,x_4)\in\mathbb Z^4:
                         x_1^2+x_2^2+x_3^2+x_4^2=n\}
\]
in expected bit work polynomial in \(L=\lceil\log_2(n+2)\rceil\). Outputs are signed and ordered. No factorization is supplied, and the reference sampler does not replace a sample by a factor exit. A rare branch may perform a long trial division; its full expected cost is charged below. At \(n=0\), return the unique zero vector.

The construction strengthens the conservative seed-or-factor formulation in [the arbitrary-odd-input acquisition source](all-input-primitive-quaternion-pair-acquisition.md). It then supplies an exact four-coordinate conditional update on a sphere in any written dimension. It gives no mixing bound, independent full higher-dimensional sample, useful-frame completion, or factoring success guarantee.

## 1. A primitive seed for every odd norm

The primary is Pollack--Treviño, [*Finding the Four Squares in Lagrange's Theorem*, Section 4](https://campus.lakeforest.edu/trevino/finding4squares.pdf). Their unconditional algorithm has polynomial expected bit cost; its stated arithmetic-operation bounds convert to bit bounds as specified on printed page 2. We use its actual construction, not an assumed density of prime values.

In the main routine, printed pages 11--13, the accepted auxiliary quaternion is
\(\theta=x+yi+zj+wk\), where Lemma 5 proves \(\gcd(z,w)=1\). The symbol denoting the residual Gaussian norm need not be prime for this correctness argument. Lemma 2 gives a right gcd \(\delta\) of the target odd integer and \(\theta\), with the target norm. Although the paper states representation rather than primitive-output acquisition, the following implication is immediate and useful.

If an odd rational prime \(\ell\) divided all coordinates of an integral associate of \(\delta\), then \(\delta\in\ell\mathcal O\), where \(\mathcal O\) is the Hurwitz order. Since \(\delta\) is a right divisor of \(\theta\), this would imply \(\theta\in\ell\mathcal O\). For an integer quaternion and odd \(\ell\), that means coordinatewise divisibility by \(\ell\), contradicting \(\gcd(z,w)=1\). Multiplication by a Hurwitz unit preserves the two-sided ideal \(\ell\mathcal O\). The output norm is odd, so its integer coordinates cannot have common factor two. Thus this core output is primitive.

The preliminary reduction on printed page 9 removes full powers of the small primes \(\ell\equiv1\pmod4\), and later reinserts fixed Gaussian prime powers \((X_\ell+Y_\ell i)^{e_\ell}\). Their product \(\gamma\) is primitive: for each rational prime it uses only one of the two conjugate Gaussian primes. Its norm is coprime to the remaining target norm. At a prime of either norm, the other factor is invertible in the local quaternion algebra; their product therefore stays primitive. This proves that the reconstruction preserves the core's primitiveness.

The unspecified finite lookup for odd targets at most 20 is fixed to return primitive tuples. All such targets other than 9 are squarefree or 1, so any representation is primitive; take \(9=2^2+2^2+1^2+0^2\). This is a constant-size modification. Consequently every odd target has an unconditional expected-polynomial primitive seed, without needing the content/factor exit. This is a deduction from the primary algorithm, not a claim that its theorem explicitly states primitive output.

The inspected primary PDF has 329491 bytes and SHA256 `456e793f6f9daa09f8f723d1af95585153954daf55f579c5bf0943938b6fcb04`; a preserved read-only copy is `/tmp/rumor-pollack-trevino-finding4squares-2026-12-08-primary.pdf`.

## 2. Uniform primitive odd shells

For odd \(m\), use the acquired seed and the [uniform modular-unit/Hurwitz-gcd construction](uniform-four-square-and-orthogonal-twins.md), with the prime-power justification in the arbitrary-odd-input source. Explicitly, draw \(g\) uniformly in \(\mathcal O/m\mathcal O\) and reject until its reduced norm is a unit modulo \(m\). Starting with a primitive seed \(\alpha_0\), form
\[
             I=\mathcal O\alpha_0g+m\mathcal O.
\]
The quotient at each \(p^a\Vert m\) is the uniform primitive row line over \(\mathbb Z/p^a\mathbb Z\), with independent CRT components. The unit-draw acceptance is at least \([2(1+\log_2 m)]^{-1}\). A Hurwitz gcd gives a norm-\(m\) generator of this cyclic ideal. Choose uniformly among its eight integral-coordinate unit associates. This is exactly uniform on the primitive integer shell, whose cardinality is
\[
 r_4^{\rm prim}(m)=8\psi(m),\qquad
 \psi(1)=1,\quad \psi(p^a)=p^{a-1}(p+1)\quad(a\ge1).       \tag{1}
\]
All norm-\(m\) generators of a cyclic ideal are primitive, each ideal has eight integral generators, and the modular action has constant stabilizers. These are the equal-fiber assertions needed for uniformity. They do not identify the eight physical generators with the \(\varphi(m)\) primitive row generators. For \(m=1\), directly choose an integer quaternion unit. This entire operation costs polynomial expected bit work, with no seed exception.

## 3. Acquiring the full odd content mixture

Every point of an odd shell has a unique positive coordinate content \(d\), with \(d^2\mid n\), and after division by \(d\) is primitive of norm \(n/d^2\). Hence its content law is
\[
  \Pr(D=d)=\frac{\psi(n/d^2)}{\sum_{e^2\mid n}\psi(n/e^2)}.
                                                               \tag{2}
\]
The denominator equals \(\sigma(n)\), by multiplying the elementary prime-power sums, but neither function is evaluated by the algorithm.

For \(p^a\Vert n\), put \(r=\lfloor a/2\rfloor\). Divide its local weights by \(\psi(p^a)\). They are
\[
 w_{p,a}(j)=
 \begin{cases}
 p^{-2j},&0\le j\le r,\ a-2j\ge1,\\
 \dfrac p{p+1}p^{-a},&a=2r,\ j=r.
 \end{cases}                                                   \tag{3}
\]
For \(a=1\), the sole weight is \(w(0)=1\). Let \(Z_{p,a}=\sum_j w_{p,a}(j)\) and \(\theta_{p,a}=1-Z_{p,a}^{-1}\), the probability of positive content at \(p\). Since
\[
 Z_{p,a}\le\sum_{j\ge0}p^{-2j}=\frac1{1-p^{-2}},\qquad
                  0\le\theta_{p,a}\le p^{-2},                  \tag{4}
\]
a particularly simple proposal eliminates any need to enumerate unknown primes or evaluate the normalizer.

Draw independent uniform residues \(U,V\bmod n\), and factor only
\[
                          g=\gcd(U,V,n).                       \tag{5}
\]
For each discovered prime \(p\mid g\), obtain its full exponent \(a=v_p(n)\) by division. Independently retain it with rational probability \(p^2\theta_{p,a}\). On retention draw \(j\ge1\) directly with probabilities proportional to the positive weights in (3). All other primes have content exponent zero. If \(a=1\), reject that proposal exactly. The events \(p\mid g\) are independent over distinct primes by CRT and have probabilities exactly \(p^{-2}\); therefore this thinning and conditional valuation draw produce exactly the independent local laws in (2). Set \(D=\prod p^j\), sample a uniform primitive shell point of norm \(n/D^2\), and multiply it by \(D\). Each full shell point now has exactly the same probability.

The only potentially long operation is factoring \(g\). Ascending trial division, removing complete prime powers, costs at most
\[
       \left(1+\sum_{p\mid g}p\right)\operatorname{poly}(L)
\]
bit operations: the largest tested trial divisor is at most the largest prime divisor of \(g\), and successful divisions add at most \(L\) operations per counter. For \(g=1\), there is no search. Its expectation is bounded by
\[
 1+\sum_{p\mid n}p\Pr(p\mid g)
       =1+\sum_{p\mid n}p^{-1}\le1+L.                           \tag{6}
\]
This includes the rare event \(g=n\) and every rejected content proposal. It is an expected-work bound, not a bounded per-draw search guarantee.

The local rational sums have at most \(L+1\) entries and numerator/denominator bit sizes polynomial in \(L\). Exact rational coins and categorical draws use polynomial expected fair-bit work; no comparison with an uncomputed real constant is required. The primitive-shell call has norm at most \(n\), so its expected cost is uniformly polynomial in \(L\). This proves the full odd-shell theorem without supplied factors and without using a sample-or-factor substitution.

## 4. Every even norm, with constant-fiber maps

First acquire a uniform integer quaternion of odd norm \(m\), as above, and multiply it on the left by an independent uniform one of the twenty-four Hurwitz units. The result \(\gamma\) is uniform among all Hurwitz quaternions of norm \(m\). Every target has exactly eight preimages among integer source generators and unit choices, so this assertion uses a constant-fiber count, not an assumption of uniformity from one representative.

There are exact bijections
\[
 \gamma\longmapsto(1+i)\gamma
 \quad:\quad \{\gamma\in\mathcal O:\operatorname{Nm}\gamma=m\}
                  \longrightarrow\mathcal S_{2m},
 \qquad
 \gamma\longmapsto2\gamma
                  \longrightarrow\mathcal S_{4m}.               \tag{7}
\]
For the first map, both integral and strictly half-integral Hurwitz coordinates give integral output. Conversely a vector of norm \(2m\) has exactly two odd coordinates; multiplication by \((1-i)/2\) gives either four integers or four half-integers, so lies in \(\mathcal O\). For the second map, a vector of norm \(4m\) has either all odd or all even coordinates, so division by two lies in \(\mathcal O\). Norm multiplicativity gives the stated inverses and bijections.

If \(8\mid n\), every integer representation has all coordinates even: modulo eight, one, two, three or four odd coordinates cannot sum to zero. Division of the four coordinates by two is a bijection with \(\mathcal S_{n/4}\). Repeatedly divide the known norm by four until its 2-adic valuation is one or two, use (7), and rescale. Odd norms were already handled. The number of reductions and every output coordinate's bit length are \(O(L)\). This completes the exact full-shell sampler for all \(n\ge0\).

## 5. A paid four-coordinate Gibbs update

For written \(d\ge4\), let
\[
 \Omega_{n,d}=\{x\in\mathbb Z^d:\sum_{i=1}^d x_i^2=n\}.
\]
At a supplied state, hold all but a specified four coordinates fixed. Their residual squared norm is a known nonnegative integer \(r\le n\). Replace those four coordinates by the exact uniform draw from \(\mathcal S_r\) above. This is the full conditional under uniform measure on \(\Omega_{n,d}\); for \(r=0\), its singleton convention is essential. Computing the residual and performing the draw costs polynomial expected work in \(d,\log(n+2)\), including output bits.

A fixed block, or a state-independent random choice of blocks, gives an exact reversible heat-bath update with uniform stationary measure. No mixing time, irreducibility, or rapid useful-output conditioning is inferred. In particular, starting from a four-square representation with extra zero coordinates does not make the higher-dimensional state uniform. The acquired operations are the full four-square sampler and its conditional block kernel; the all-input classical \(L[1/4,O(1)]\) factoring goal remains open.

ROOT proposed the paired-uniform-gcd content proposal and the even-norm bijections; the analytic supplier reviewer checked the primitive consequence of the primary algorithm and the full resource integration. No arithmetic target, lattice experiment, or simulation was used.
