# Polynomial filter degree for mixed prime-agreement Grams

For the kernel \(F=I+\mathbf1\mathbf1^\top\), one long arithmetic progression of legal second operands forces every sufficiently low-degree polynomial filter to have nonpositive signed trace. Its proof uses the multiplicities of negative eigenvalues. It applies even if the polynomial is chosen with full knowledge of the spectrum. On the broad grids specified below, a positive trace requires degree \(\Omega(L/Q_N)\), where \(L=\operatorname{bitlen}(N)\) and \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). This holds for composite \(N\) of arbitrary factorization type.

## A finite inequality

Let \(N>1\), \(L\ge2\), and let the \(W\ge1\) legal words be **distinct ordered pairs** of positive integers \(2\le x,y<N\). Fix \(t>2L\) distinct primes at most \(P\). For each word \(w=(x,y)\) let \(Z_w\) be the number of panel primes dividing \(xy-N\), and set
\[
 \tau=2L/t,\qquad \epsilon=L/(2t),\qquad d_w=Z_w/t-\tau,\qquad
 D=\operatorname{diag}(d_w),\qquad C=FDF .
\]
Let \(R\) count the legal words with \(xy=N\). At each such word \(d_w=1-\tau>0\). At a false word, \(k\ge1\) agreeing primes imply \(2\cdot3^{k-1}\le |xy-N|<2^{2L}\), hence \(k\le3L/2\). Consequently \(-\tau\le d_w\le-\epsilon\) there, including when \(k=0\).

Suppose the legal domain contains one row \((x,y_0+vi)\), \(0\le i<H\), with \(v\ne0\) and both \(x,v\) coprime to every panel prime. The rest of the domain is arbitrary. Let \(\mathcal J(t)\) be an integer such that every interval of that many consecutive integers contains one integer coprime to any product of at most \(t\) distinct primes. We may use \(\mathcal J(t)=O(t^2\log^2(2t))\). If instead a Cartesian product of progressions is given, a first-coordinate progression of at least \(\mathcal J(t)\) sites and step coprime to the panel contains a suitable \(x\). The Chinese remainder theorem translates the one forbidden index per prime into an ordinary coprimality test. [Iwaniec, *On the problem of Jacobsthal*, pp. 225–226](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/pdf?licenseType=open-access#page=2) · [Earlier progression and Gram construction](semiprime-recovery-2026-12-01/implicit-gram-mixing-and-prime-agreement-moments.md)

For an integer \(0\le k\le L\) put
\[
 m_k=\left\lfloor\frac{H}{P^k\mathcal J(t)}\right\rfloor-1 .
\]
If \(R=0\), \(C\) is negative definite and every signed trace below is nonpositive. For \(R\ge1\), assume
\[
 (W-R)\epsilon\ge 3R,\qquad
 m_k\,\frac{2L-k}{t}\ \ge\
        2R\left(\frac{(6t)^k}{k!}\right)^2.                       \tag{1}
\]
Under (1), every complex polynomial \(Q\) of degree at most \(k\) satisfies
\[
 \operatorname{tr}\!\left(C Q(C)^*Q(C)\right)\le0 .              \tag{2}
\]

**The positive spectrum.** Invertibility of \(F\) and inertia give exactly \(R\) positive eigenvalues, counted with multiplicity. Put \(\alpha=W+2\) and \(d=D\mathbf1\). Since \(F^2=I+\alpha\mathbf1\mathbf1^\top\), \(C\) is similar to \(D+\alpha d\mathbf1^\top\). A possible eigenvalue \(\lambda\ge2\) differs from all \(d_w\), so the rank-one determinant identity requires \(1=\alpha\sum_w d_w/(\lambda-d_w)\). Each positive summand is at most \(2/\lambda\). Each negative summand is at most \(-\epsilon/(\lambda+\tau)\le-2\epsilon/(3\lambda)\). The first inequality of (1) makes the sum nonpositive. Thus every positive eigenvalue is less than \(2\).

**Multiplicities in the row.** For each \(j=0,\ldots,k\) fix just one subset \(S\) of \(j\) primes with product \(M_S\le P^k\), taking \(M_\varnothing=1\). Agreements on \(S\) fix one index class mod \(M_S\). At least \(\lfloor H/M_S\rfloor\) consecutive indices remain in that progression's index coordinate. For each remaining prime, exactly one of its index residues gives an unwanted extra agreement. CRT translates avoidance of all those residues to coprimality to their product. Partition the consecutive indices into disjoint complete blocks of \(\mathcal J(t)\) sites. At least \(\lfloor H/(M_S\mathcal J(t))\rfloor\) words agree on exactly \(S\). A vector supported on the words of grade \(j\) with coordinate sum zero is fixed by \(F\), and \(D\) acts on it as the scalar \(d_j=(j-2L)/t\). Therefore \(C\) has eigenvalue \(d_j\) with multiplicity at least \(m_k\) whenever \(m_k\ge1\). Each of these grades has \(-d_j\ge(2L-k)/t\).

**Interpolation.** At any \(0<\lambda<2\), each distance \(|\lambda-d_i|\) is at most \(3\). The denominator of the \(j\)-th Lagrange basis polynomial on \(d_0,\ldots,d_k\) has absolute value \(j!(k-j)!/t^k\). Thus
\[
 |Q(\lambda)|\le \frac{(6t)^k}{k!}\max_{0\le j\le k}|Q(d_j)|.
\]
This includes \(k=0\). In the spectral expansion of the trace, the \(R\) positive terms sum to at most \(2R((6t)^k/k!)^2\max_j |Q(d_j)|^2\). One grade attaining the maximum contributes at most \(-m_k(2L-k)\max_j|Q(d_j)|^2/t\). Every remaining negative term can only decrease the trace. This proves (2).

## Uniform scale for composite inputs

Suppose that for a family of inputs and domains, \(\log H\ge c_0L\) and \(\log t,\log P\le C_0 Q_N\) for fixed positive constants, for all sufficiently large \(L\). Since \(W\ge H\), the row gives an exponential lower bound on the domain size. On every proper distinct-pair domain \(R\le\tau_{\rm div}(N)\), the number of positive divisors of \(N\). In particular \(R\le2\) for a semiprime. Uniformly for all integers \(N\), \(\log\tau_{\rm div}(N)=o(L)\). Indeed, for any fixed \(\xi>0\) and \(p\ge2^{1/\xi}\), \(v+1\le2^v\le p^{\xi v}\) for every integer \(v\ge0\). For each of the finitely many smaller primes the ratios \((v+1)p^{-\xi v}\) have a finite supremum. Multiplication gives \(\tau_{\rm div}(N)\le C_\xi N^\xi\), and \(\xi\) is arbitrary.

For \(R\ge1\), the first condition of (1) now holds for large \(L\). Choose \(c>0\) small enough in terms of \(c_0,C_0\). Uniformly for \(0\le k\le cL/Q_N\), \(\log \mathcal J(t)=O(Q_N)\), \(k\le L\), and
\[
 \log H-k\log P-\log\mathcal J(t)
       -2k\log(6t)-\log t-\log(2R)
       \ge c_0 L/2
\]
for all sufficiently large \(L\). This absorbs the floor and subtraction in \(m_k\) and proves the second condition even after replacing \(k!\) and \(2L-k\) by \(1\) on their favorable sides. A positive signed trace therefore needs degree greater than \(cL/Q_N\). This argument uses no sampled or typical distribution of factor counts.

## Every scalar odd moment

There is a stronger conclusion for the individual monomials. Put \(e=\mathbf1/\sqrt W\). Since \(Fe=(W+1)e\),
\[
 \lambda_{\min}(C)\le e^\top Ce
 \le -K,\qquad
 K=\frac{(W+1)^2}{W}\big((W-R)\epsilon-R\big).
\]
Assume \(R\ge1\), \((W-R)\epsilon\ge3R\) and \(K>2R\). For every integer \(j\ge0\), retaining this one negative term gives
\[
 \operatorname{tr}(C^{2j+1})
 \le R\,2^{2j+1}-K^{2j+1}<0 .
\]
These hypotheses hold on the asymptotic family above. The finite odd-moment argument itself needs no progression or Jacobsthal bound.

## Computational scope

The degree bound applies to a root test of the form (2) with the stipulated matrix, score and legal grid. It also applies to positive sums of such tests at the same degree, by additivity. Changing the grid by conditioning can change the row length \(H\) or remove its unit row entirely.

For this kernel the trace-and-prefix formulas reduce a degree-\(k\) filter to score moments through \(2k+1\). An explicit supplier for moments through \(b\) sums over subsets of up to \(b\) panel primes and uses at most \(P^{2j}\) pairs of residue states per size-\(j\) subset. Its stated invoice includes \(\sum_{j\le\min(b,t)}\binom tjP^{2j}\) times polynomial input and bit costs. The lower bound above concerns the degree needed for a positive trace. It leaves the optimal cost of computing moments, and access to other observables or other kernels, open. [Trace compiler, numerical state counts and signed prefix measurements](semiprime-recovery-2026-12-01/implicit-gram-mixing-and-prime-agreement-moments.md#the-actual-moment-invoice)
