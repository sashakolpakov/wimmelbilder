# Three interval readings of two factor harmonics with odd strides

Let \(N=pq\) with odd primes \(p<q<2p\). Draw one odd \(j\) uniformly from \(1,\ldots,p-1\). At a public power of two \(D\), define the two addresses
\[
             X=[pj]_D,\qquad Y=[qj]_D .
\]
One query chooses an arm \(V\in\{X,Y\}\), an odd stride \(u\), an offset \(c\), and a cyclic interval \(I\subseteq\mathbb Z/D\). It reads the bit \(1_I([uV+c]_D)\). A public decision tree can request up to three such bits from the same \(j\), choosing each query from the preceding replies and independent public randomness.

Fix \(0<\delta\le 1/4\) and an integer \(R\ge 4/\delta\). Set \(H=\lceil(128/\delta)^2\rceil\). Use the largest power of two \(D\le\sqrt N/R\) whenever this bound is at least one. If \(\sqrt N<8RH\), trial division through \(\lfloor\sqrt N\rfloor\) already gives a proper factor in \(O(RH)\) divisions and covers the case in which \(D\) is undefined. Below take \(\sqrt N\ge8RH\) and \(M=D/2>2H\). All comparisons defining \(D\) can be made with integers.

There is a public procedure that either returns a verified proper factor or simulates the three replies to total variation error at most \(\delta\). For a fixed tree the procedure can first screen every path. If the screen returns no factor, the simulator samples two independent uniform odd addresses modulo \(D\) **once**, then answers from the appropriate saved address throughout the record. Its work, apart from the cost of specifying the tree, is
\[
                O\!\left(RH^3(1+\log H)\operatorname{poly}(\log N)\right)
\]
bit operations with strides and offsets reduced modulo \(D\). The proof also gives an online version for which only the queries actually asked are needed. The statement concerns the binary replies. The ideal addresses themselves need never be computed by the simulator.

The earlier rectangular-gate calculation uses Fejér smoothing and tests short additive congruences for one ordered bit. Here the two addresses share the same ordinal, and a relation between their strides gives low bits of a factor through a *quadratic* congruence. [Earlier rectangular gates](product-modulo-the-grid-and-the-ordered-fourier-bit.md)

## Passing to the full odd grid

Write \(j=1+2z\). The actual \(z\) is uniform on \(0,\ldots,T-1\), \(T=(p-1)/2\). If \(b=[T]_M\), its residue modulo \(M\) has total variation distance \(b(M-b)/(MT)\) from uniform. Each of the \(b\) heavier classes has one extra preimage. In particular the error of replacing the full transcript's one ordinal by a uniform \(z\bmod M\) is at most
\[
                  {M\over4T}={D\over4(p-1)}< {1\over R}\le{\delta\over4}.
\]
This uses \(\sqrt N<\sqrt2\,p\). There is a single such replacement per record, also for adaptive queries.

An odd address is \(1+2v\) with \(v\bmod M\). Put \(\eta=[u+c]_2\), \(\tau=(u+c-\eta)/2\), and \(J=\{w\bmod M:[2w+\eta]_D\in I\}\). The set \(J\) is a cyclic interval, possibly empty or full. The reading is \(1_J([uv+\tau]_M)\). In the uniform-ordinal experiment the two reduced coordinates are \(pz+(p-1)/2\) and \(qz+(q-1)/2\). Both are individually uniform. In the independent-address experiment the two reduced coordinates are independent uniform residues. Repeated readings on a single arm therefore have precisely the same joint law in both experiments, for arbitrary strides on that arm.

## Screening a path

Fix the query choices along one potential path, including its answer signs. A required zero just replaces its cyclic interval by its complement. At frequencies \(a_i\) with \(|a_i|<H\), form the public residues
\[
          A=\sum_{i\text{ on }X} a_i u_i\bmod M,\qquad
          B=\sum_{i\text{ on }Y} a_i u_i\bmod M .
\]
The common-ordinal average of the corresponding product of exponentials vanishes unless
\[
                         pA+qB=0\bmod M .                         \tag{1}
\]
The independent-address average vanishes unless \(A=B=0\bmod M\). In the latter case both averages agree, including the phases from all offsets. If just one of \(A,B\) is zero, (1) cannot hold, since \(p,q\) are units. Thus only combinations with *both* arm totals nonzero need screening. Individual \(a_i\)'s can vanish and two terms on one arm can cancel.

Enumerate these frequency vectors. A path using both arms has a singleton arm, since its length is at most three. A necessary condition for (1) is \(v_2(A)=v_2(B)=h\), using nonzero residues modulo \(M\). Moreover \(h=v_2(a_*)\) for the singleton coefficient, since its stride is odd and \(0<|a_*|<H<M/2\). Take ordinary representatives, put \(A'=A/2^h\), \(B'=B/2^h\), and \(M'=M/2^h\). Multiplying (1) by \(p\) and dividing by \(2^h\) gives
\[
                         p^2=-N B'(A')^{-1}\pmod {M'} .            \tag{2}
\]
Try every odd square root on the right. They can be obtained by starting modulo two and testing both lifts per surviving root at each bit. An odd square has at most four roots at each power of two. Indeed after division by one root, every solution squares to one; at modulus \(2^k,\ k\ge3\), one of the two even neighbors \(x-1,x+1\) has valuation one, so the other must be divisible by \(2^{k-1}\). The moduli two and four give the same bound directly.

From each resulting residue try every positive lift up to \(\lfloor\sqrt N\rfloor\) and verify it by gcd with \(N\). There are at most \(1+\sqrt N/M'<1+4R\,2^h\) such lifts per residue. The *smaller* factor \(p\) is in the search range, so screening (2) detects every genuine relation with nonzero arm totals. Spurious roots and congruences can only add verified factors or failed gcd tests.

For the singleton index, \(\sum_{0<|a_*|<H}2^{v_2(a_*)}\le 2H(1+\log_2 H)\), by grouping according to valuation. There are fewer than \((2H)^2\) choices on the other arm. Root lifting uses polynomial bit work in \(\log N\) per vector. There are at most eight paths in a binary tree of depth three. This proves the stated search cost. A path using only one arm requires no screen.

## Error after a clean screen

On \(\mathbb Z/M\) smooth each interval indicator by the probability kernel
\[
 F_H(w)={1\over MH}\left|\sum_{k=0}^{H-1}\exp(2\pi i k w/M)\right|^2 .
\]
Its Fourier multipliers vanish at circular frequency distances at least \(H\). A translated cyclic interval differs from the original on at most \(2d\) sites when the translation has circular distance \(d\). For \(d>0\), the geometric sum gives \(F_H(w)\le\min(H/M,M/(4Hd^2))\). Hence the normalized \(L^1\) error of smoothing any interval is at most
\[
 \sum_{1\le d\le M/2}{4d\over M}\min\!\left({H\over M},{M\over4Hd^2}\right)
       \le {4+\log H\over H}=:\epsilon_H .
\]
For the last inequality, the terms through \(M/H\) contribute at most \(2/H+2/M\), and the harmonic tail contributes at most \((1+\log H)/H\). We have \(\epsilon_H\le 2/\sqrt H\le\delta/64\).

For any fixed answer path of length \(k\le3\), its probability is the mean of the product of its \(k\) interval indicators along the corresponding queries. Replacing them by their smoothed versions costs at most \(k\epsilon_H\) under either experiment, by telescoping. Each single argument is uniform in the underlying *unconditioned* law; no uniformity given earlier answers is needed. The smoothed path probabilities agree exactly after a clean screen by the frequency calculation (1). Thus each leaf probability differs by at most \(6\epsilon_H\). With at most eight leaves the transcript distance is at most \(24\epsilon_H+D/[4(p-1)]<\delta\). Fixing the tree's random coins first and averaging afterwards preserves the bound.

For online use, screen the actual prefix, including the newly specified query, before issuing its answer. Return a verified factor immediately if the screen finds one. Compare this procedure with the same online screen using ideal replies. In the resulting stopped tree a factor leaf reached just before a query depends only on its earlier replies, all of which were screened successfully. A completed leaf also has a clean path of replies. Applying the same leaf bound to these prefixes proves the same total variation bound including factor exits. This comparison charges exceptional paths without conditioning on continuation. For several fresh records the errors add, provided each record uses a fresh ordinal in the reference and two fresh odd addresses in the simulator.

The singleton arm is the reason the loss of dyadic precision in (2) is bounded by \(\log_2 H\). With two strides on *each* arm, both arm totals could have large valuation even with coefficients of absolute value one. The three-query proof gives no guarantee for arbitrary four-query choices.

## Four readings with a separated stride pair

One can nevertheless acquire all four labeled replies for an explicit choice of geometry. Keep \(R,D,H\) as above and choose \(E\) to be the least power of two at least \(64H^3/\delta\). If \(M=D/2\le E\), trial division suffices in \(O(RE)\) tests; small \(D\) already falls under the initial trial branch. Otherwise fix two strides \(u,uV\) on the \(X\) arm, both odd. The following condition is a public test requiring \(O(H^2)\) operations. For every \(|a_1|,|a_2|<H\), if \(a_1+a_2V\) is nonzero modulo \(M\), it must be nonzero modulo \(E\).

Under this condition the two strides on the \(Y\) arm and all four cyclic intervals and offsets can be chosen arbitrarily before the fresh draw. Whenever both arm totals in (1) are nonzero, \(2^{v_2(A)}<E\). Screen the at most \((2H)^4\) frequency vectors exactly as in (2), with \(O(RE)\) candidate lifts per vector. If the screen passes, sample two independent uniform odd residues, retaining one residue throughout both readings on its arm. To bound the joint error, temporarily add an independent \(F_H\) displacement to each of the four reduced mask arguments. Conditional on the pair of addresses, a given four-bit word now has probability equal to a product of four smoothed indicators or complements. All such word probabilities agree exactly in the two full-grid experiments after the screen. The chance that any bit changed under the temporary displacements is at most \(4\epsilon_H\) in either experiment. Including the original finite-ordinal error, the transcript distance is therefore at most \(8\epsilon_H+D/[4(p-1)]\).

There are both fixed and random stride choices with this guarantee. The deterministic choice \(V=2H+1\) passes the public test for all \(M>E\). If \(a_2\ne0\), the unreduced absolute sum lies between 1 and \(2H^2-2<E\), and \(a_2=0\) is immediate. Alternatively draw \(V\) uniformly among the odd residues modulo \(D\), independently of the ordinal. For each \(a_2\ne0\), the chance of \(a_1+a_2V=0\bmod E\) is at most \(2\gcd(a_2,E)/E\le2H/E\). A union bound gives failure probability at most \(8H^3/E\le\delta/8\). On this rare stride choice emit the independent-address replies without screening. Thus the joint law **including the random stride**, with verified factor exits allowed as above, is within \(\delta\) of the reference at cost \(O(REH^4\operatorname{poly}(\log N))\). The other strides and intervals may depend on the realized \(V\) before any replies are drawn. Selecting \(V\) from many draws according to its valuation can change its law and requires its own bound.

The four masks that learn the factor ratio use a deliberately different spacing. In their \(X\)-arm pair \(1,1+D/m\), choosing coefficients \(-1,1\) leaves \(D/m\). At an intermediate dyadic scale \(4\le m\le D/E\), that residue vanishes modulo \(E\) while remaining nonzero modulo \(M\). Thus the acquisition above does not provide the four readings used by the lift. [Constant-accuracy lifting proof](four-binary-readings-of-two-factor-harmonics.md)
