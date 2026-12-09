# Local character bounds for public norm-two lifts

The calibrated norm-two source admits every lift of its final coefficient $w$ by a nonnegative multiple of $N$. For each fixed released record, a positive proportion of the lift residues modulo any sufficiently large good auxiliary prime rule out each given nonempty marked square product. This yields a uniform bound for random CRT lifts and for a contiguous interval of lifts. It also gives a deterministic choice of lift with a complete certificate that its marked square kernel is zero. These statements concern the actual marked kernel for these new choices of $w$. The admission of the source's canonical lift remains open.

## Keeping the calibrated map while varying the coefficient

Use the continuing branch of the [calibrated norm-two source](calibrated-dyadic-norm-source-2026-12-06/calibrated-norm-two-source.md). Fix its released square vector, hence the distinct even integer anchors $a_1,\ldots,a_s$, its evaluation point $m$, and its representative $0\le w_0<N$. Write

\[
 H(X)=\prod_{i=1}^s(X-a_i),\qquad d=2s+2,\qquad
 f_w(X)=2+H(X)^2(X^2+2w),\qquad w=w_0+Nj.
\]

Take $j\ge0$. The polynomial is still monic Eisenstein at two, positive on the real line, and of degree $d$. The identities $f_w(m)=0$ and $f_w'(m)=2$ modulo $N$ are unchanged. Every marked atom $x_i=\theta-a_i$ has norm two in $K_w=\mathbf Q[\theta]$, where $f_w(\theta)=0$. Its image under the evaluation map is the original released square. Public selection of $j$ retains the original private-root fibers. Square words can only have even size, by taking their rational norms.

## A witness at one auxiliary prime

Let $\ell$ be a prime greater than $64(s+1)^2$ and coprime to the nonzero integer

\[
 D=2N\prod_{i<k}(a_k-a_i).
\]

The kernel result below uses only simple roots of $f_w$ modulo $\ell$. For each $x\in\mathbf F_\ell$ with $H(x)\ne0$, there is exactly one $w$ residue giving $f_w(x)=0$, namely

\[
 w_{\ell}(x)=-x^2/2-H(x)^{-2}.
\]

At that residue the derivative at $x$ is $2xH(x)^2-4H'(x)/H(x)$. Thus at most $3s+1$ such $x$ have zero derivative, by the polynomial $xH(x)^3-2H'(x)$ of degree $3s+1$ and leading coefficient one.

Fix a nonempty word $E\subseteq\{1,\ldots,s\}$ and set $P_E(X)=\prod_{i\in E}(X-a_i)$. It has distinct roots over $\mathbf F_\ell$. For the quadratic character $\chi_\ell$ extended by zero, the Weil bound gives

\[
 \left|\sum_{x\in\mathbf F_\ell}\chi_\ell(P_E(x))\right|
 \le (|E|-1)\sqrt\ell.
\]

This is the odd-characteristic quadratic bound stated in Theorem 1.2 of Kopparty, Ta-Shma and Yakirevitch. [Trace Hermitian Codes Have Vanishing Bias](https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.35/LIPIcs.CCC.2026.35.html)

The number of $x$ with character $-1$ is therefore at least $(\ell-|E|-(|E|-1)\sqrt\ell)/2$. Excluding all $s$ anchors and the $3s+1$ derivative zeros still leaves at least $\ell/4$ such $x$ at the stated cutoff. For each fixed value of $w_\ell(x)$ there are at most $d$ choices of $x$, since $f_w$ is monic of degree $d$ even after reduction. Hence at least $\ell/(4d)$ residues of $w$ and the same number of residues of $j$ give a witness for $E$. The count for $j$ uses $\ell\nmid N$.

At a witness, Hensel lifting the simple root gives an embedding $K_w\hookrightarrow\mathbf Q_\ell$. In this embedding $P_E(\theta)$ is a local unit whose reduction has character $-1$. A square root in $K_w$ would give a root in $\mathbf Q_\ell$ of valuation zero and then a square root in $\mathbf F_\ell$, which is impossible. The certificate needs neither a maximal-order computation nor a restriction on other roots of $f_w$ modulo $\ell$.

## Independent CRT residues and an explicit full-rank lift

Choose $k$ distinct good primes as above, set $M$ to their product and draw $j$ uniformly from $[0,M)$. Its residues at those primes are independent uniform. For every nonempty $E$, global squareness requires avoiding all its witness residues, and has conditional probability at most $\exp(-k/(4d))$. Consequently, for every fixed released record,

\[
 \Pr_j[\text{nonzero marked square kernel}]
 \le (2^{s-1}-1)\exp(-k/(4d)).
\]

Choosing $k\ge4d(s\log 2+\log(1/\varepsilon))$ for $0<\varepsilon<1$ makes this at most $\varepsilon$. The number of distinct prime factors of $D$ is bounded by its bit length. Elementary prime counting supplies $k$ good primes below a fixed polynomial in $s,k,\log(2|D|)$, for instance by taking a sufficiently large constant times the square of $k+64(s+1)^2+\lceil\log_2(2|D|)\rceil+1$ and sieving to that cutoff. All candidates can be tested against the known $D$ without factoring it. The CRT sample, its coefficient $w$, and the polynomial $f_w$ have polynomial written cost in the source size and $\log(1/\varepsilon)$. This counts bits of $M$, without iterating through its numerical value.

A deterministic construction instead imposes one new independent character row at each of at most $s-1$ good primes. Start with the even-word subspace in $\mathbf F_2^s$. If its current subspace is nonzero, pick a nonzero $E$ in it. At a new prime, scan $x$ until it is a simple-root witness for $E$ as above. Record the full row of quadratic characters of $x-a_i$ as bits and retain the corresponding $j$ residue. The row has nonzero pairing with $E$ and reduces the dimension by one. Apply CRT after the subspace has become zero. For the output $j$ every recorded witness row is valid and every global square word must be annihilated by every row. The final marked kernel is therefore zero. The scan and arithmetic use only polynomial work in the written source and $s$, using the same numerical cutoff for the good primes with $k=s-1$.

The same lift can make an arbitrary supplied finite set of odd primes coprime to $N$ give no degree-one tests. At each supplied prime at least one $x$ has $H(x)=0$. Such $x$ can never be a root of $f_w$, and every other $x$ gives only the single residue $w_\ell(x)$. The image therefore misses a residue of $w$, even when some anchors coincide modulo this prime. Choose a missing residue by scanning $\mathbf F_\ell$ and impose its $j$ residue by CRT. Use disjoint good primes for the rank construction. The resulting polynomial has no root at any supplied prime and still has zero global marked kernel. The additional work is polynomial in the sum of the supplied primes and the written source size. This addresses degree-one tests only. It does not bound the required cutoff for higher-degree residue maps.

For the [mod-eight anchor variant](calibrated-dyadic-norm-local-law-2026-12-06/explicit-dyadic-law-and-class-quotient.md), all even marked words are square locally at the dyadic place for every lift. The proof of its selected-prime class quotient applies because $f_w$ has the same signature, dyadic prime, and simple modular map. Its dimension formula then implies that a lift with zero marked kernel has selected-prime class quotient of $2$-rank at least $s-1$. Thus the deterministic lift gives this lower bound for every fixed released record, and the same lower bound holds with probability at least $1-\varepsilon$ for the stated large CRT sample.

## A contiguous interval of public lifts

Fix any interval of $J$ consecutive nonnegative integers $j$, and any collection of $B_X>0$ good primes with $\ell\le X$. For a given nonempty even word $E$, let $S_E$ be the integers in the interval where $P_E(\theta)$ is square in $K_{w_0+Nj}$. At each of these primes $S_E$ occupies at most $\ell(1-1/(4d))$ residue classes. If $c_b$ counts its elements in class $b$, Cauchy–Schwarz and Parseval give

\[
 \sum_{t=1}^{\ell-1}\left|\sum_{j\in S_E}e^{2\pi i tj/\ell}\right|^2
 =\ell\sum_b c_b^2-|S_E|^2\ge |S_E|^2/(4d).
\]

The fractions $t/\ell$ over the chosen primes are $X^{-2}$-separated modulo one. The additive large sieve bounds the sum of the left sides by $(J-1+X^2)|S_E|$. [Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

Thus a uniformly sampled member of the interval satisfies

\[
 \Pr_j[\text{nonzero marked square kernel}]
 \le \min\!\left(1,\frac{(2^{s-1}-1)4d(J-1+X^2)}{J B_X}\right).
\]

If $X=\lfloor\sqrt J\rfloor$, and $X$ is sufficiently large that $X/2>64(s+1)^2$ and the bit length of $D$ is $o(X/\log X)$, the prime number theorem gives $B_X\gg X/\log X$ by using the primes in $(X/2,X]$ and excluding those dividing $D$. The resulting upper bound is $O(2^s d\log J/\sqrt J)$, uniformly in the left endpoint. The primes for this count are used only in the proof. Uniform binary sampling from the interval pays for the bit lengths of its endpoint and $J$, without enumerating the sieving primes.

For instance, let $Q_N=(\log N)^{1/4}(\log\log N)^{3/4}$ and use $J=2^{\lceil C(s+Q_N+1)\rceil}$ starting at zero. For any fixed $A>0$, a sufficiently large fixed $C$ makes the displayed upper bound at most $\exp(-A Q_N)$ for all sufficiently large $N$ and $s\ge1$. The required prime count is uniform since the original anchor spread gives $\log|D|=O(s^2\log(N(s+1)))$. For either $s=O(Q_N)$ or $s=\exp(O(Q_N))$, this interval is sampled with quarter-scale written work, and the bound applies before any readout. It leaves open the original canonical coefficient and deliberately selected menus of exceptional lifts. A useful positive admission argument therefore needs to identify these exceptional choices or change the source family.

One fixed larger schedule takes $\log_2 J=\lceil(s+Q_N+1)^2\rceil$. Its written cost remains within $\exp(O(Q_N))$ for both sizes of $s$, and its admission probability is at most $\exp(-\Omega((s+Q_N)^2))$. In particular, a retention event of probability at least $\exp(-O(Q_N))$ can raise that probability by at most a factor $\exp(O(Q_N))$. On balanced $N=pq$ with both factors $\gg\sqrt N$, the probability that any of the $s$ initial gcds returns a factor is at most $s(1/p+1/q)$. Including those exits, the epoch that uses this uniform lift and only the marked square reader has success at most $\exp(-\Omega(Q_N^2))$. Uniform restarts of this specified epoch therefore require $\exp(\Omega(Q_N^2))$ epochs in expectation. This estimate leaves open lift laws concentrated on deliberately chosen exceptional sets.
