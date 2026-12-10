# A multiscale divisor cover for residue classes and logarithmic arcs

Let \(q\ge2,\ u\ge1,\ r=\lceil\log_2(2q)\rceil,\ v=r+u\), and \(\delta=2^{-u-3}\). In expected work polynomial in \(v\) one can sample a list of integers coprime to \(q\), with total bit length \(O(v\log^2(2v))\). With probability at least \(0.998\), its product \(K\) has the following property simultaneously for every unit \(a\bmod q\) and every \(\theta\in\mathbb R/\mathbb Z\). Some subset product \(D\) satisfies
\[
                D\equiv a\bmod q,\qquad
                \|\log_2 D-\theta\|_{\mathbb R/\mathbb Z}<\delta .
\]
The construction can also return the prime factorization of \(K\). Its proof uses prime counts in dyadic intervals and elementary spacing of logarithms. The one-scale construction uses a uniform zero-free half-plane for Dirichlet \(L\)-functions to give \(O(v\log(2v))\) bits, all in polynomial-sized primes. Both constructions supply the public list before the residue class and the center of the arc are specified. [One-scale cover and balancing application](divisor-residue-classes-and-logarithmic-arcs-in-one-multiplier.md) · [Multiscale cover for unit classes](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md#the-divisor-cover).

## A moment bound at each prime scale

Write \(e(x)=\exp(2\pi i x)\), set \(J=\lceil100q/\delta^2\rceil\), and let \(d=\lceil\log_2(2q(2J+1))\rceil=O(v)\). The modes are \((\chi,j)\), with \(\chi\) a unit-group character modulo \(q\) and \(-J\le j\le J\). The trivial mode is the principal character with \(j=0\).

Take \(t\) through descending powers of two starting with the largest at most \(d/(8\lceil\log_2(d+2)\rceil)\), down to 1. For all bounded \(d\) below a fixed absolute cutoff use the terminal stage alone. At stage \(t\), set \(Y=2^{\lceil d/t\rceil}\) and take \(\mathcal P_t\) to be the primes in \((Y/2,Y]\) coprime to \(q\). This choice gives \(Y^t\ge q(2J+1)\), \(\log_2(Y^t)<d+t\), and \(Y\ge(d+2)^8\). The dyadic interval contains \(\gg Y/\log Y\) primes, while at most \(\log_2 q\le d\) primes are deleted. Thus \(|\mathcal P_t|\gg Y/\log Y\) at every stage, including the largest \(t\). Uniform integers, exact primality testing and gcd rejection sample each prime in expected polynomial bit work in \(d\). [Dyadic prime estimate from the prime number theorem](https://dlmf.nist.gov/27.12.E5).

For \(p\) uniform on \(\mathcal P_t\), put \(z_t(\chi,j)=\mathbb E[\chi(p)e(j\log_2 p)]\). Let \(w_A\) be the probability that the product of \(t\) independent such primes is \(A\). Unique factorization bounds an individual product's number of ordered representations by \(t!\), so \(\sum_A w_A^2\le t!/|\mathcal P_t|^t\). We claim
\[
 \sum_{\chi,\ |j|\le J}|z_t(\chi,j)|^{2t}
 \ \ll\ t\,\big[q(2J+1)+Y^t\log(2Y^t)\big]\frac{t!}{|\mathcal P_t|^t}.       \tag{1}
\]
Indeed \(z_t^t=\sum_A w_A\chi(A)e(j\log_2 A)\). Split the range of \(\log_2 A\), of length at most \(t\), into \(O(t)\) half-open intervals of length at most \(1/2\), including the final endpoint. Apply Cauchy–Schwarz across intervals and character orthogonality inside each. This gives a factor \(O(t)\varphi(q)\) and a sum over intervals and residue classes of \(\sum_{|j|\le J}|\sum_Aw_Ae(j\log_2 A)|^2\) within each resulting group.

Distinct products in one group differ by at least \(q\). Since \(A\le Y^t\) and the logarithms lie in a single half turn, their circular separation is at least \(q/(Y^t\log 2)\). The kernel \(\sum_{|j|\le J}e(jx)\) is bounded by \(\min(2J+1,1/(2\|x\|))\) in absolute value. In each row of its matrix on these logarithms, summing neighbors in order on either side gives an absolute row sum \(O(2J+1+(Y^t/q)\log(2Y^t))\). The diagonal contributes \(2J+1\). The inequality \(2w_Aw_{A'}\le w_A^2+w_{A'}^2\) bounds the quadratic form by the row bound times \(\sum w_A^2\). Summing the groups and using \(\varphi(q)\le q\) proves (1).

Consequently the number of modes with \(|z_t|>1/2\) is at most \(B_t=(C(d+2)^3)^t\) for a fixed sufficiently large absolute integer \(C\). To see this, multiply (1) by \(4^t\), use \(q(2J+1)\le Y^t\), and use \(t!\,(\log Y)^t\le(t\log Y)^t\) with \(t\log Y=O(d)\). The remaining factor \(O(t\log(2Y^t))\) is \(O(d^2)\). Neither the characters nor the exceptional modes have to be computed.

## Terminal factors with controlled frequencies

Take \(T=C_0q(J+1)\) for an absolute positive integer \(C_0\) chosen sufficiently large. Draw an integer \(b\) in \([T,2T)\) coprime to \(q\) with weight \(1/b\). All nontrivial modes satisfy
\[
                   |\mathbb E[\chi(b)e(j\log_2 b)]|\le1/4 .                    \tag{2}
\]
For a fixed unit residue modulo \(q\), the points \(x=b/T\) form a grid with step \(q/T\) and the same offset within each of the \(T/q\) successive cells in \([1,2)\). The derivative of \(e(j\log_2 x)/x\) on \([1,2]\) has modulus \(O(1+|j|)\). Its grid sum multiplied by \(q/T\) differs from its integral by \(O((1+|j|)q/T)\), uniformly over offsets. The integral is \(\log 2\) for \(j=0\) and vanishes at all other integer \(j\). Multiplying by the common phase \(e(j\log_2 T)\), summing with the unit characters, and dividing by the positive total weight proves (2). At \(j=0\) a nonprincipal character cancels the common integral.

For an exact draw, propose a uniform integer from \(1,\ldots,2T\), keep only the specified interval and units, and use the extra retention probability \(T/b\) there. The interval has exactly \((T/q)\varphi(q)\) units. The overall acceptance is at least \(\varphi(q)/(4q)\ge1/[4(1+\log_2 q)]\), since the \(i\)-th distinct prime divisor is at least \(i+1\). To retain the complete factorization, generate the initial uniform integer together with its factors by Kalai's algorithm. The same rejection leaves both the law of \(b\) and its factorization exact. In the fair subset argument each terminal draw is one list entry even when its prime factors are also returned. [Kalai, *Generating Random Factored Numbers, Easily*](https://www.microsoft.com/en-us/research/publication/generating-random-factored-numbers-easily/).

## One list for all targets

Let \(s_0\) be the number of prime stages plus the terminal stage. At the first stage use the mode bound \(D=q(2J+1)\). At each subsequent stage use \(D=B_{t_{\rm prev}}\) from the previous prime stage. Draw \(8\lceil\log_2(10000s_0D)\rceil\) independent entries from the indicated distribution at every stage. Assign each nontrivial mode to the first stage where its single-entry mean has modulus at most \(1/2\). The terminal estimate guarantees an assignment, and the number assigned to a stage is at most its \(D\).

Let \(\mu\) be the conditional law of \((D'\bmod q,\log_2D'\bmod1)\) for a fair independent subset of the sampled list. Its Fourier coefficient is a product of factors \((1+\chi(b)e(j\log_2 b))/2\), up to conjugation. At the assigned stage each factor has expected absolute value at most \(\sqrt3/2\) by Cauchy–Schwarz. The other factors have modulus at most one. Independence and the stage sizes give expected total absolute Fourier mass at all nontrivial modes with \(|j|\le J\) at most \(1/10000\). Thus, with probability greater than \(0.998\), this total is at most \(1/4\).

On that event, test any residue and any center with the translated circle tent \((1-\|x\|/\delta)_+\). Its constant coefficient is \(\delta\), every Fourier coefficient has absolute value at most \(\delta\), and the sum of absolute values at \(|j|>J\) is at most \(2/(\pi^2\delta J)\), by the squared sinc formula. Expand the residue indicator by character orthogonality. Before the common division by \(\varphi(q)\), the trivial contribution to the tent expectation is \(\delta\), the low-mode error is at most \(\delta/4\), and the tail is at most \(2\varphi(q)/(\pi^2\delta J)<\delta/4\). This gives expectation at least \(\delta/(2\varphi(q))\), simultaneously over the continuum of centers. A contributing subset lies strictly inside the requested arc. This is a coverage guarantee for the list. Fair-subset rejection for a particular target still incurs the inverse of its hit probability.

The first nonterminal stage uses \(O(d)\) primes of \(O(\log(2d))\) bits each, since its \(t\) is within a factor two of the specified maximum. Each later prime stage uses \(O(t_{\rm prev}\log(2d))\) entries of \(O(d/t)\) bits and \(t_{\rm prev}=2t\). There are \(O(\log(2d))\) stages. The terminal stage uses \(O(\log(2d))\) entries of \(O(d)\) bits when it follows \(t=1\). Together these give the asserted \(O(v\log^2(2v))\) bound and polynomial expected bit work. For the bounded inputs with only a terminal stage, use the first-stage mode count. The conditional coverage applies to any subsequent use of the public multiplier that needs both a unit class and a fractional logarithm.
