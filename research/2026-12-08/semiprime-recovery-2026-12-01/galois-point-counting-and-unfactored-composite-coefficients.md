# Galois point counting and unfactored composite coefficients

Prime-index Galois algorithms and finite-field point-counting algorithms provide genuine fast operations. Their stated inputs do not yet supply an unfactored composite divisor sum or integer-shell count at the all-input classical expected \(L_N[1/4,O(1)]\) cost. The distinctions below concern particular source interfaces; they are not lower bounds for arbitrary coefficient algorithms. No numerical fixture is used.

## What the positive theorems take as input

Couveignes--Edixhoven, Theorem 15.2.1, takes positive integers \(k,n\) **and the prime factorization of \(n\)**. It deterministically computes \(T_n\) in the level-one cuspidal Hecke algebra, expressed in the small standard Hecke basis. For fixed \(k\), the cost is polynomial in \(\log n\) without GRH. GRH for the relevant quotient number fields gives a bound polynomial in both \(k\) and \(\log n\). Corollary 15.2.2 additionally takes the initial coefficients of an integral level-one modular form and, under GRH, includes their bit lengths in its coefficient-computation bound. The proof first reduces to \(T_p\) at the prime divisors of \(n\); residual Galois representations compute the prime traces. Factoring the index is not included in that cost. [Primary book, §15.2](https://www.math.u-bordeaux.fr/~jcouveig/publi/book.pdf#page=397)

Pila's Theorem A takes an abelian variety over a represented finite field \(\mathbb F_q\), explicit projective equations, and addition-law charts covering the product. Its bound is \(B_1(\log q)^{B_2}\), with constants depending on dimensions, numbers of equations, and degrees. Theorem F gives such a deterministic bound for specializations outside the discriminant of a **fixed curve presentation**, with constants and algorithm depending on that presentation. Theorem G specializes this to hyperelliptic curves of fixed polynomial degree \(d\); Theorem H treats a fixed plane-curve family. These are uniform over the permitted finite-field specializations, not a stated uniform polynomial bound when the presentation, degree, or genus grows with \(N\). [Pila, Theorems A and F--H](https://arxiv.org/pdf/math/0504570)

Saxena--Venkatesh, Theorem 5.1, fixes a smooth, projective, geometrically integral surface \(\mathcal X\) over a fixed number field \(K\). It states randomized computation of its torsion cohomology and Galois action in \(\operatorname{poly}(\ell)\), and of the reduction's zeta function in \(\operatorname{poly}(\log q)\) on input a good prime ideal with residue field \(\mathbb F_q\). The fixed object includes its characteristic-zero equations, not just the numerical degree. Section 7 explicitly describes the dependence on surface degree as exponential; Appendix D describes an \(\exp(\operatorname{poly}(g))\) Jacobian construction. The statement therefore does not automatically bound a newly constructed \(\mathcal X_N\), even if a few of its dimensions remain bounded. [Primary preprint, Theorem 5.1, §7 and Appendix D](https://arxiv.org/pdf/2511.05272)

## Prime powers require symmetric powers

Let \(f=\sum a_nq^n\) be a normalized eigenform of weight \(w\) and character \(\varepsilon\). At a good prime \(p\), set \(\delta_p=\varepsilon(p)p^{w-1}\), and use the Frobenius convention with characteristic polynomial
\[
 X^2-a_pX+\delta_p=(X-\alpha_p)(X-\beta_p).
\]
The local Euler factor gives
\[
 \sum_{e\ge0}a_{p^e}T^e
 =\frac1{1-a_pT+\delta_pT^2},\qquad
 a_{p^0}=1,\quad a_{p^1}=a_p,\quad
 a_{p^e}=a_p a_{p^{e-1}}-\delta_p a_{p^{e-2}}.
 \tag{1}
\]
Consequently \(a_{p^e}=\sum_{j=0}^e\alpha_p^{e-j}\beta_p^j
=\operatorname{tr}(\operatorname{Sym}^e\rho(\operatorname{Frob}_p))\).
In contrast, the ordinary Frobenius-power trace is
\[
 \operatorname{tr}(\rho(\operatorname{Frob}_p)^e)
 =\alpha_p^e+\beta_p^e
 =a_{p^e}-\delta_p a_{p^{e-2}}\quad(e\ge2).
 \tag{2}
\]
This follows by subtracting the two finite geometric sums; it also holds with repeated eigenvalues. The recurrence can be evaluated by binary powering of a \(2\)-by-\(2\) companion matrix in \(O(\log e)\) coefficient-ring operations once the prime data and \(e\) are supplied, with bit costs charged separately. A finite-field point count over an extension supplies ordinary Frobenius-power traces; (1), not their direct identification with \(a_{p^e}\), converts local data to Hecke coefficients. At a composite index one further uses \(a_n=\prod_{p^e\parallel n}a_{p^e}\). These identities do not obtain the unknown primes.

## An explicit composite Artin trace loses the divisor terms

The distinction persists for the simplest completely explicit representation. Fix an auxiliary prime \(\ell\nmid N\) and take \(1\oplus\chi_{\mathrm{cyc}}\), where arithmetic Frobenius at \(p\ne\ell\) has eigenvalues \(1,p\). Its local inverse characteristic polynomial has coefficients
\[
 \frac1{(1-T)(1-pT)}=\sum_{e\ge0}(1+p+\cdots+p^e)T^e.
\]
Multiplying these Euler factors gives the coefficient \(\sigma(N)\). But the abelian Artin action at the ideal \((N)\) acts on cyclotomic roots by \(\zeta\mapsto\zeta^N\); its trace on this same split representation is merely \(1+N\). For distinct primes \(p,q\), the Euler coefficient is \(1+p+q+pq\), whereas the composite Artin trace is \(1+pq\). These are exact identities, also reducible modulo powers of \(\ell\); accidental congruences do not identify the two sequences. Thus even when a composite Artin action is available without ambiguity, taking its trace is not a composite-coefficient algorithm.

## Fixed genus over a finite ring is a different counting input

For \(R=\mathbb Z/N\mathbb Z\), a point of \(\mathbf P^1(R)\) is a unimodular pair modulo multiplication by a unit. Over \(R=\mathbb Z/p^e\mathbb Z\), there are \(p^{2e}-p^{2e-2}\) unimodular pairs. The unit action is free, since at least one coordinate is a unit. Dividing by \(p^e-p^{e-1}\), and then using CRT, proves
\[
 \#\mathbf P^1(\mathbb Z/N\mathbb Z)
 =\prod_{p^e\parallel N}(p^e+p^{e-1})
 =N\prod_{p\mid N}(1+1/p)=\psi(N).
 \tag{3}
\]
For squarefree \(N\), this equals \(\sigma(N)\); for a repeated prime power, its local factor omits the lower powers in \(\sigma(p^e)\). Over a finite field the count is instead \(\#\mathbf P^1(\mathbb F_q)=q+1\). There is no finite field of cardinality a non-prime-power \(N\), and \(\mathbb Z/p^e\mathbb Z\) is not \(\mathbb F_{p^e}\) for \(e>1\). Equation (3) is an exact source specification of fixed genus, not an evaluation of its finite-ring count. It matches the primitive-degree distinction in the [Hecke trace note](hecke-trace-dimension-and-universal-support.md).

Likewise, choosing a separate known prime \(r>N^2\) makes \(xy=N\pmod r\) equivalent to \(xy=N\) **inside** the integer box \(1\le x,y\le N\). Counting all finite-field points discards that box: \(xy=N\) has \(r-1\) affine solutions, independently of the nonzero value of \(N\bmod r\). The weighted integer count \(\sum_{xy=N,\ x,y>0}x=\sigma(N)\) can also be written with \(0\le z<x\), but that interval condition is still missing from the ordinary finite-field variety. This observation concerns this direct encoding only.

An actual positive reduction would construct, from unfactored \(N\), known finite fields and admissible curve or surface inputs, prove an exact recovery map for the desired count, and bound the total construction, counting, precision, and recovery cost by \(\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Fixed-presentation finite-field theorems can supply the counting step when their hypotheses really hold. They do not supply the integer-box encoding or finite-ring reduction. No such fully charged reduction was found in the primary sources checked here, and the possibility of another construction remains open.

## Smoothing does not remove the local coefficient input

Li's Theorem 1 states an exact randomized \(N^{9/28+o(1)}\)-time algorithm for \(D(N)=\sum_{n\le N}\tau(n)\), not \(\sigma(N)\). It uses width \(H=N^{9/28+o(1)}\), dual length \(M=\widetilde O(N/H^2)\), and an explicit correction
\[
 D(N)-S_N=\sum_{|n-N|\le H}\tau(n)
       \bigl(\mathbf1_{n\le N}-v_N(n)\bigr).
\]
Lemma 6 supplies these \(O(H)\) divisor counts by factoring the nearby integers. For the specified even smoothing density, \(v_N(N)=\int_0^1\eta(t)\,dt=1/2\); the correction therefore contains \(\tau(N)/2\). Differencing the two smoothed formulas for \(D(N)\) and \(D(N-1)\) retains weighted local divisor counts. It does not supply an independent recurrence evaluating them. The \(N^{o(1)}\) factorization cost can be absorbed into a fixed positive-power bound but cannot be discarded when claiming the quarter-\(L\) target. This is a check of the stated inputs and correction identity, not a verification of the entire summatory algorithm or a new lower bound. [Li, Theorem 1, §2 and Lemma 6](https://arxiv.org/pdf/2609.29949)
