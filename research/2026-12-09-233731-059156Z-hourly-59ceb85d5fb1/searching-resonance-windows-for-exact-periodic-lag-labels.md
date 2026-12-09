# Searching resonance windows for exact periodic lag labels

Let \(n=pq\) for distinct odd primes satisfying the fixed balance bound \(p<q\le Rp\). Write \(s=\lceil\sqrt n\rceil\), and take an even integer \(M\) between fixed positive multiples of \(n^{3/4}\). On a single Menon trajectory define \(X_j=\mathbf1_{\{T_j\le js,\ [T_j]_M<M/2\}}\), where \(T_j\) is the time of the \(j\)-th zero. The four equiprobable grid sizes are \(1,p-1,q-1,\varphi(n)\); words on grid \(B\) are independently zero with probability \(1/B\). For a binary upper bound \(H\), put \(K=(16nM(H+1))^8\). Choose \(D\) uniformly on a specified progression
\[
           a,\ a+g,\ \ldots,\ a+(c-1)g,\qquad 1\le a,\quad g,c\ge1,
                    \qquad a+(c-1)g\le H .
\]
The pair \((X_K,X_{K+D})\) has an exact sampler in expected bit work
\[
 \left(1+\frac{g}{n^{1/4}}+\frac{n^{1/4}}{c}
                 +\frac{\sqrt n}{gc}\right)
         \operatorname{poly}_{R}\bigl(\log(2n),\log(2H),\log(2g)\bigr).
\]
Constants also depend on the two fixed period bounds. Direct factorization gives a cap of \(n^{1/4}\) times the bit polynomial. For \(H\asymp\sqrt n\), conditioning a uniform lag in \([1,H]\) on **any prescribed residue** modulo **any** \(g=O(n^{1/4})\), \(g\le H\), costs polynomial expected work. In this case \(c\ge H/(2g)\). For powers of two the result can prescribe about one quarter of the bit length of \(n\) in low lag digits. The actual lag within the specified progression is averaged out. [Physical pair and harmonic representation](periodic-lag-labels-for-two-menon-hitting-times.md)

## An exact coin for the ideal pair

Test \(s,s+1\) for divisibility first. Choose a grid role. At size one, sample the progression index and compute the two bits. The two larger roles use the zero-pair baseline and the rare hit correction from the preceding construction in polynomial expected work. For the smaller role \(B=p-1\), first consider the ideal pair obtained by taking an independent uniform initial residue and adding the independent time \(S\) of \(D\) further successes. Its probability at \(x\in\{0,1\}^2\) is \(\nu_x=(1+\sigma_x C_a)/4\), with \(\sigma_x=1\) for equal bits and \(-1\) otherwise. To simulate it, draw one fair bit and use a second sign of mean \(C_a\) to decide equality. Draw a signed odd harmonic \(h\) with weights \(u_h=4/[M^2\sin^2(\pi h/M)]\) as in the cited sampler, and give the sign conditional mean \(\operatorname{Re} F_h(B)\), where
\[
  F_h(B)=\phi^a\frac{1-\phi^{gc}}{c(1-\phi^g)},\qquad
  \phi=\frac{\exp(i\theta)}{B-(B-1)\exp(i\theta)},\qquad
  \theta=\frac{2\pi |h|}{M}.
\]
Conjugate harmonics have the same real part. These weights sum to one, are at most \(1/|h|^2\) at centered representatives, and are sampled without listing the residues. Let \(V\) be uniform on \((-1,1)\); the desired sign is \(+1\) exactly when \(V\le\operatorname{Re}F_h(B)\). Write \(\lambda=2^{-j}\) for the lower endpoint of the dyadic band of \(|V|\), so that \(\lambda\le |V|<2\lambda\) and the band has mass \(2^{-j}\).

Any actual factor discovery permits an exact comparison to the original \(V\), using binary powering with certified enclosures. The denominator is nonzero and has a polynomial bit guard from the geometric characteristic function. Search decisions below use the band only, with no dependence on the remaining uniform bits. Thus precision beyond \(j+O(1)\) additional fractional bits has an exponentially decreasing tail for the threshold comparison. If a search certifies \(|F_h(B)|<\lambda\), the sign is \(+1\) exactly when \(V<0\). Boundary equalities of \(V\) have probability zero. [Formula, numerical guards and positive harmonic draw](periodic-lag-labels-for-two-menon-hitting-times.md#the-progression-average-of-each-harmonic)

Use the complete factorial-block search through \(\sqrt n\) if \(\lambda\le n^{-1/4}\), or if \(|h|>M/(64s)\). Together these cases cost polynomial expected work, since their probabilities are \(O(n^{-1/4})\) and \(O(s/M)\), respectively. For the remaining cases the balance bound puts \(B\) in a public integer interval \([b_-,s]\) with \(b_-\gg_R s\). For example use \(b_-=\max(2,\lfloor s/(8(\lceil R\rceil+1))\rfloor)\). Small inputs below any fixed bounds in the estimates can be factored directly.

## From a threshold to complete divisor searches

For real \(B\in[b_-,s]\) let \(\psi(B)\) be the phase of \(\phi\) continuous from \(\psi(1)=\theta\). Differentiation gives
\[
 \psi'(B)=\frac{\sin\theta}{1+2B(B-1)(1-\cos\theta)},\qquad
       \frac{|h|}{2M}\le \frac{\psi'(B)}{2\pi}\le\frac{|h|}{M}.
\]
These bounds follow from \(|h|\le M/(64s)\); they also hold down to \(B=1\). Define \(w(B)=g\psi(B)/(2\pi)\) and \(A=g|h|s/M\). The possible \(w(B)\) lie between a fixed positive multiple of \(A\) and \(A\). For \(0\le r\le1\) one has \(|1-r\exp(2\pi i y)|\ge2\|y\|\), where \(\|y\|\) is distance to the nearest integer. This follows by minimizing over the radius, using the sine bound within a quarter turn and the distance one beyond it. It follows that
\[
       |F_h(B)|\ge\lambda\quad\Longrightarrow\quad
                      \|w(B)\|\le1/(c\lambda).
\]

If \(A<1/8\), the only nearest integer is zero and \(\|w(B)\|\gg_R A\). Hence \(|F_h(B)|\le C_R M/(cg|h|s)\). Use the zero comparison if this bound is below \(\lambda\); otherwise factor directly to decide. The probability of direct factoring on these bands conditional on the harmonic is at most \(\min(1,2C_R M/(cg|h|s))\).

If \(A\ge1/8\), enumerate the integers from zero through \(\lceil A\rceil+1\). For each, enclose its inverse \(B\)-neighborhood of phase radius \(\min(1/2,1/(c\lambda))\). There are \(O(1+A)\) monotone intervals. Their total length before rounding is \(O_R(s/(c\lambda))\): each length is at most \(4M/(g|h|c\lambda)\) and \(1+A=O(A)\) in this branch. Outward integer rounding adds \(O(1+A)\). Monotone bisection with rigorous trigonometric enclosures suffices. For instance, an error in \(w\) smaller than \(g|h|/(100M)\) moves an inverse endpoint by less than one integer, by the derivative bound. Inflate the phase intervals accordingly, then round outwards. This needs precision polynomial in the written lengths and \(j\), even for phases at the ends of the domain. The expansion adds at most a constant to each interval length.

Shift each interval by one to give a candidate range for \(p\) and apply \(v\mapsto n/v\) to obtain a range for \(q\). Balance bounds the absolute derivative on the enlarged positive domain by a constant depending on \(R\); clip to the public \(p\)-range before inversion. The resulting intervals for the larger divisor can be covered by successive complete linear-polynomial lattice searches of radius \(\lfloor n^{1/4}/32\rfloor\). Their number is
\[
              O_R\left(1+A+\frac{s}{n^{1/4}c\lambda}\right).
\]
Each search lists every candidate divisor at least \(\sqrt n\) in its interval with polynomial bit work. Check candidates by division. A miss on every interval certifies the zero comparison for this band. This use of inverse phase neighborhoods is also effective for a different, signed Dirichlet sum for binomial counts. [Complete divisor windows](unwrapping-a-central-menon-phase-to-locate-the-larger-prime.md#preparing-a-public-range-of-quotas) · [Dirichlet band inverse neighborhoods](long-dirichlet-lag-bands-of-periodic-menon-correlations.md#converting-every-possible-endpoint-exception-into-a-small-divisor-window)

The harmonic mean \(\mathbb E|h|\) is \(O(1+\log M)\) by the inverse-square weight bound. Across the bands with \(\lambda>n^{-1/4}\), the mean contribution of \(1/\lambda\) is \(O(1+\log n)\) since each such band contributes one. Accounting also for the direct small-\(A\) searches gives the ideal-sampler cost, up to bit-polynomial factors,
\[
         1+\frac{gs}{M}+\frac{n^{1/4}}c
                          +\frac{n^{1/4}M}{gcs}.
\]
Using \(M\asymp n^{3/4}\) proves the displayed invoice for the ideal pair.

## Restoring both hit conditions

Couple the ideal and physical pairs with the cropped anchor flag: on a flagged anchor use its residue for the ideal pair, and otherwise draw a fresh uniform residue. The ideal pair agrees with the physical pair off an event \(E\) of probability at most \(b_0=(n+Hs)/K+4M/\sqrt K\). All coupled outputs and their exception indicators can be sampled in polynomial expected bit work with the factors known, including the unbounded increment. [Coupling and known-factor trials](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

Every ideal atom has \(\nu_x\ge1/(3M)\). To see this, separate the final geometric wait from the other waits; it is independent of their sum, including under the progression mixture because \(D\ge1\). Consecutive cyclic probabilities of this last wait satisfy \(\Pr(G\equiv j+1)\ge(1-1/B)\Pr(G\equiv j)\), including at the wrap. Convolution preserves the inequality. Thus no one residue of \(S\) has mass above \(2/3\), since it and its successor are distinct and \(1-1/B\ge1/2\). A uniform starting site changes half with probability \(2\|S/M\|\). Both its mean and its complement are at least \(2/(3M)\), using residues distinct from 0 and \(M/2\), respectively. Splitting equally between the two orientations proves the lower bound.

For each output \(x\), let \(a_x\) be the probability the actual pair equals \(x\) and the ideal pair differs from it. Let \(b_x\) be the probability the ideal pair equals \(x\) and the actual pair differs. Both are at most \(b_0\). Open an independent gate of probability \(\gamma=12Mb_0\). If it exceeds \(1/2\) one may factor directly; \(M b_0 n^{1/4}=O(1)\) with the specified \(K\). On a closed gate use the exact ideal sampler above. On opening factor directly, propose \(x\) from its ideal law with the factors, and accept with probability
\[
            \frac12\left(1+\frac{a_x-b_x}{\gamma\nu_x}\right).
\]
Each of \(a_x/(\gamma\nu_x)\) and \(b_x/(\gamma\nu_x)\) is at most \(1/4\). A fair choice between the first ratio and one minus the second implements the displayed coin. To obtain the first ratio, use a fixed-gap linear factory to scale the coupled \(a_x\)-indicator by \(1/\gamma\). Race this new coin against an independent ideal \(x\)-coin by choosing a side fairly and repeating on failure. A success on the first side has odds \(a_x/(\gamma\nu_x)\), and the fixed-gap odds factory converts these odds to the required probability. The second ratio uses fresh \(b_x\)-trials in the same way. These constructions also work when the numerator is zero. [Linear scaling and odds conversion](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)

For a proposed \(x\) the expected work of the ratio coin is \(O(1/(\gamma\nu_x))\) times the bit polynomial. Averaging over the proposal costs only \(O(4/\gamma)\) times that polynomial. The mean acceptance is \(1/2\), because \(\sum_x(a_x-b_x)=0\). Retry with a fresh proposal on rejection. The accepted open-gate weights are \(\nu_x+(a_x-b_x)/\gamma\); after mixing the branches they give the physical probabilities \(\nu_x+a_x-b_x\). The gate pays for the ratio work and the extra factorization. This proves exactness on the same physical trajectory. The search operates at the supplied stride, and there is no hypothesis that a chosen stride lies near the hidden phase.
