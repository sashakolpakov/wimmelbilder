# A public three-square vector and a private root at half the input bit length

Let \(N=pq\) with distinct odd primes. There is an unconditional randomized procedure of expected bit cost polynomial in \(n=\lceil\log_2(24N)\rceil\) with the following outputs. It either returns a proper factor, or publishes a primitive \(t\in\mathbb Z^3\) and \(A=\|t\|^2\) satisfying
\[
 0<A\le\sqrt{8N},\qquad (A,N)=1 .
\]
On the latter branch it retains \(R\) with \(R^2=-A\bmod N\). Conditional on the public record of a returning trial, including the three coordinates of \(t\), the four choices of \(R\) have exactly equal mass. Each coordinate of \(t\) has absolute value at most \((8N)^{1/4}\). This exponent describes an integer's magnitude. The running time of a factoring algorithm still depends on the frequency of useful comparisons between independent root records.

The construction combines the prime supply from the [two-helper ternary algorithm](three-square-small-helper-unconditional.md) with binary reduction. The [earlier imaginary-form construction](alpha-priority-2026-12-02/imaginary-canonical-source-continuation.md) already uses reduction and root transport down to half the bit length. Its fixed-strip input and class-distribution conclusion are separate. Here the prime supply is unconditional, we use a negative square label, and we attach an independently computed representation of the exact label. No distribution over different labels or over the representations of an individual label is needed for the theorem.

## Prime supply

Take \(X=2^{n^3}\) throughout, including the second stage. The exceptional-term prime number theorem gives the following uniform bound for sufficiently large \(N\). There is at most one relevant primitive exceptional real character \(\chi_*\) across the moduli used, all of which are \(O(N)\). For a modulus \(q_0\) and a unit class \(b\) one has \(\gg X/(\varphi(q_0)\log X)\) primes up to \(X\) in the class whenever \(\chi_*\) fails to induce a character modulo \(q_0\), or its induced value at \(b\) is \(-1\). Indeed the exceptional term then vanishes or has favorable sign. The absolute error \(O(X e^{-c\sqrt{\log X}})\) and the prime-power contribution \(O(\sqrt X\log^2 X)\) are \(o(X/\varphi(q_0))\) throughout this range. [Drappeau and Fiorilli, Theorem 1.2 and equation (1.4)](https://arxiv.org/pdf/2003.02201)

We use this consequence repeatedly. Let \(\xi\) be a nonprincipal quadratic character modulo \(q_0\) specifying splitting in an imaginary quadratic field. Given a unit target class \(b\) with \(\xi(b)=1\), choose fairly between setting \(l=1\) and drawing one uniform integer \(2\le l\le X\). In the latter branch require a prime coprime to \(q_0\) with \(\xi(l)=1\). Draw one uniform positive integer \(P\le X\) in the class \(b/l\bmod q_0\), requiring a prime distinct from \(l\). Failure restarts the entire raw trial. Both primes in \(L=lP\) split, and their factorization is available. If \(\xi\)'s inducing primitive character differs from \(\chi_*\), the probability of success is \(\gg(\log X)^{-2}\), uniformly in \(b\). For an already favorable class, take \(l=1\) in the analysis. Otherwise one fourth of the unit classes have \(\xi(l)=1,\ \chi_*(l)=-1\). Both the first draw in their union and the second draw in its specified favorable class succeed with probability \(\gg1/\log X\). The program evaluates \(\xi\) by a Kronecker symbol and never tests for an exceptional zero. All raw draws cost expected polynomially many bit operations, including primality and modular arithmetic.

## Masking the parent and reducing its form

Handle \(3\mid N\) by trial division. Choose \(s=2N\) or \(6N\) fairly, set \(q_0=4s,\ a=2s-1\), and independently draw a private uniform unit \(h\bmod q_0\) by rejection. Use the preceding prime trial with the canonical target residue \(b=ah^2\bmod q_0\) and \(\xi\) the character of \(\mathbb Q(\sqrt{-s})\). One has \(\xi(a)=1\) by quadratic reciprocity as in the two-helper proof. The two fundamental discriminants \(-8N,-24N\) differ, so at least one helper is favorable. All real characters take value one on \(h^2\). The probability of acquiring a parent per raw trial is therefore \(\gg(\log X)^{-2}\). Only \(h^2\bmod q_0\) enters the public computation. In particular the progression is sampled using its normalized residue and fresh coins.

Using the known prime factors of \(L\), and coins independent of \(h\), compute \(T^2=-s\bmod L\), and write \(D=(T^2+s)/L\). The positive binary Gram matrix
\[
 G=\begin{pmatrix}L&T\\T&D\end{pmatrix}
\]
has determinant \(s\). Binary Gauss reduction gives a primitive shortest vector \(v=(i,j)\), with a deterministic public tie rule and \(A=v^{\mathsf T}Gv\le2\sqrt{s/3}\le\sqrt{8N}\). Both the reduction and its change of basis have polynomial bit cost. For \(C=Li+Tj\),
\[
 LA=C^2+s j^2,\qquad L=-h^2\bmod s .
\]
For \(N>8\) a nonunit \(A\) immediately gives a proper factor by gcd. Otherwise \(C\) is a unit modulo \(N\), and \(R=C/h\bmod N\) squares to \(-A\).

Given \(h^2\bmod q_0\), the private \(h\bmod N\) is uniform on the four roots of its square. Indeed the other prime-power factors of \(q_0\) are coprime to \(N\), so each CRT sign pair has the same number of lifts. Every choice after the masking step, including accepting the primes, depends on \(h\) only through this square. The map \(h\mapsto C/h\bmod N\) permutes the four possibilities. A returning raw trial and independent restarts consequently preserve exact conditional uniformity. Uninitialized or rejected private coins are not published.

## Existence of a primitive ternary witness

The binary lattice \(K\) with Gram \(G\) embeds primitively in the standard ternary integer lattice. This use of \(h\) is an existence proof. Computing a representation from that embedding and publishing it would require another check of the root law.

In the dual of \(K\), let \(w=(-T,L)/s\); then \(Gw=(0,1)^{\mathsf T}\) and \(w^2=L/s\). Enlarge \(K\perp\mathbb Ze\), with \(e^2=s\), by the vector \(w+(h/s)e\), using an integer lift of \(h\). Its pairings and its squared length \((L+h^2)/s\) are integral. The index is \(s\), since \(h\) is a unit modulo \(s\) and \(sw\in K\). The resulting positive ternary lattice has determinant one and is isometric to \(\mathbb Z^3\). Its intersection with \(K\otimes\mathbb Q\) equals \(K\) by the coefficient of \(e\). Thus \(v\) remains primitive in the enlarged lattice, proving that \(A\) has a primitive three-square representation. In particular \(A\bmod 8\) belongs to \(\{1,2,3,5,6\}\). [Pollack and Schorn, Proposition 2 and §2.2](https://www.pollack-math.net/finding3squares-6.pdf)

## Publishing a witness independently of the retained root

Use fresh coins given \(A\) alone. In the following table take \(q_1\) as modulus, \(a_1\) as the progression, and \(\xi_A\) the character induced by the primitive character of \(\mathbb Q(\sqrt{-A})\).

| \(A\bmod8\) | \(q_1\) | \(a_1\) | \(\kappa\) |
|---|---:|---:|---:|
| \(2,6\) | \(4A\) | \(2A-1\) | 1 |
| \(1\) | \(8A\) | \(6A-1\) | 1 |
| \(3\) | \(4A\) | \((5A-1)/2\) | 2 |
| \(5\) | \(4A\) | \((3A-1)/2\) | 2 |

These are the four progressions in Pollack–Schorn, §2.2. Each is a unit class with \(\xi_A(a_1)=1\), including when \(A\) has square factors. Indeed their reciprocity calculation for a prime \(P\) in the class gives \((-D'/P)=1\) with \(AD'=\kappa P+1\), which is \((-A/P)=1\). The conductor divides \(q_1\). Draw a split factored \(L'=l'P'\equiv a_1\bmod q_1\) by the one-shot prime trial. Put \(M=\kappa L'\) and \(D'=(M+1)/A\). At the odd prime divisors of \(M\), \(D'\equiv A^{-1}\); hence \(-D'\) is a square. For \(\kappa=2\) there is also the automatic square-root congruence modulo 2. CRT supplies \(u^2=-D'\bmod M\). The positive ternary matrix
\[
 B=\begin{pmatrix}(D'+u^2)/M & u&1\\u&M&0\\1&0&A\end{pmatrix}
\]
has second leading minor \(D'>0\) and determinant \(AD'-M=1\). Integral ternary reduction computes \(U\) with \(U^{\mathsf T}BU=I\). Output \(t=U^{-1}e_3\); unimodularity makes it primitive and \(t\cdot t=A\). This production uses no \(h\), \(R\), or original gluing. Its success probability is \(\gg(\log X)^{-2}\) uniformly over all \(A\) whose primitive character is different from the potential \(\chi_*\). [Pollack and Schorn, §§2.2–3, cases I–IV and the reduction algorithm](https://www.pollack-math.net/finding3squares-6.pdf#page=4)

If \(\chi_*\) exists, equality with \(\xi_A\)'s primitive character restricts \(A\) to one positive rational squareclass. Use this fact without identifying the class. On each outer trial choose fairly between the following independent procedures.

1. Acquire one masked parent (repeating raw parent trials as needed), and return any proper gcd. For a unit label make one public ternary prime trial; return its vector and the private root on success, restarting on failure.
2. Acquire two independent masked parents, returning any proper gcd. For unit labels test whether \(A_1A_2=b_0^2\) as integers. If so, compare the unit \(R_1R_2\bmod N\) with \(b_0\bmod N\) by gcd. Return a proper factor when detected; otherwise restart, discarding both records.

Let \(\mu\) be the probability of an early factor from an acquired parent. If \(\mu\ge1/4\), termination has constant probability. Otherwise let \(\rho\) be the conditional mass, among unit labels, in the exceptional squareclass, with \(\rho=0\) if it is absent. Branch 1 succeeds with probability at least \((1-\mu)(1-\rho)\,\Omega((\log X)^{-2})\). In branch 2 the two labels are both in that class with probability \((1-\mu)^2\rho^2\). Then \(b_0\) is an integer, and \(R_1R_2\) is uniform among the four roots of \(b_0^2\) conditional on both public records. Exactly half produce a proper factor. Whether \(\rho\) exceeds \(1/2\) or falls below it, these two alternatives give polynomial expected total cost. The second branch releases only a factor, so it never conditions the root on a public vector-return path. For finitely small inputs, trial division can be advanced by one step per completed failed raw or outer trial, guaranteeing termination without evaluating analytic thresholds. Its schedule depends only on trial counts. Equivalently one may handle a fixed finite range directly.

This proves a factor-or-vector result for all distinct-prime semiprimes (even or small inputs are detected first). It gives an exactly uniform conditional root attached to a public explicit three-square vector at squared length \(O(\sqrt N)\), without a hypothesis on zeros of \(L\)-functions. The label distribution may be biased. A factoring bound still needs a sufficiently frequent second-root calculation or a square relation among the actual public labels, including the work to find it.

## Composite operands and a second reduction

The procedure can take an unfactored odd composite \(m\) as its input. Test primality, perfect powers and divisibility by three first. A perfect power or a multiple of three yields a proper divisor directly. For every remaining composite, \(\omega(m)\ge2\), where \(\omega\) counts distinct prime divisors. With \(s=2m\) or \(6m\), the working modulus \(4s\) is \(8m\) or \(24m\). Its cofactor over \(m\) is coprime to \(m\). The fundamental discriminant of \(\mathbb Q(\sqrt{-s})\) is \(-4\,\mathrm{sf}(s)\), where \(\mathrm{sf}(s)\) denotes its positive squarefree part. Its conductor divides \(4s\), and the two fields are distinct since their squareclasses differ by \(3\). The program evaluates the Kronecker symbol at units using \(-4s\), without computing \(\mathrm{sf}(s)\). The same reciprocity calculation at \(a=2s-1\) applies. The expected cost of rejection sampling a uniform unit is polynomial in the bit length. For example, \(m/\varphi(m)\le \omega(m)+1\) follows by bounding the \(j\)th smallest prime divisor below by \(j+1\) in the Euler product.

Each odd prime power dividing \(m\) supplies exactly two roots of a unit square. The CRT argument therefore makes the retained root uniform on all \(2^{\omega(m)}\) possibilities conditional on the public record. The index-\(s\) gluing used only that \(h\) is a unit and that \(sw\) is integral. In the exceptional-squareclass branch, comparison with the integer root yields a proper factor unless the signs agree at every prime power or disagree at every prime power. The conditional success probability is \(1-2^{1-\omega(m)}\ge1/2\). The preceding expected polynomial bound follows with \(m\) in place of \(N\).

Every vector outcome also supplies a deterministic further congruence. Its primitive vector \(t\) has an orthogonal binary lattice \(K_t=t^\perp\cap\mathbb Z^3\) of covolume \(\sqrt A\). Indeed \(t\cdot\lambda=1\) for a computable integer vector \(\lambda\), so a basis of \(K_t\) together with \(\lambda\) spans \(\mathbb Z^3\). The perpendicular distance of \(\lambda\) to the plane is \(1/\sqrt A\). Compute a basis by integer elimination and a shortest nonzero \(\beta\in K_t\) by binary reduction. Its squared norm satisfies \(B\le 2\sqrt{A/3}\). Set \(x=t\times\beta\) and \(c=\lambda\cdot x\). Since \(t\times x=-A\beta\), the coordinate products \(t_i x_j=t_j x_i\bmod A\) hold. Multiplying by \(\lambda_i\) and summing gives \(x=c t\bmod A\), including at even or repeated prime factors. Now \(x\times\beta=-B t\), while \(x\times\beta=c x=c^2t\bmod A\). Dotting with \(\lambda\) gives
\[
 R^2=-A\bmod m,\qquad c^2=-B\bmod A,\qquad
 B\le \frac{2}{\sqrt3}(8m)^{1/4}.
\]
Both congruences are obtained with polynomial bit cost. The second is vacuous when \(A=1\). The second computation uses only the public vector, so it preserves the first root's conditional distribution. Its result is a root modulo the child \(A\). Comparing roots to factor \(m\) still requires an independent comparison modulo the parent.
