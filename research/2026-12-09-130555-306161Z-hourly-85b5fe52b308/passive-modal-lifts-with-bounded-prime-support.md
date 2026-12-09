# Passive modal lifts with a bounded number of prime factors

Fix a constant \(R\). Let \(n>1\) be odd with \(\omega(n)\le R\) and put \(L=\lceil\log_2(2n)\rceil\). An independent record gives a uniform unit representative \(u\bmod n\) together with the stationary modal lift \(U_*(u)\bmod n^2\). With \(O_R(1)\) records in expectation and \(\operatorname{poly}_R(L)\) additional expected bit operations, one can split every such \(n\) having at least two distinct primes. Repeating on verified factors gives complete factoring if the source is available at each residual modulus. The prime count, sizes and exponents need not be supplied individually.

The same result holds for unrestricted uniform lows with their modal lifts. At uniform unit lows it also holds if a record gives \(u\) and one sampled common high digit from \(m=n^3L\) equal centered-norm observations at square low \(u^2\bmod n\). For a unit \(u\), the high digit \(y\) determines \(j=[(y-\lfloor u^2/n\rfloor)(2u)^{-1}]_n\), hence the lift \(u+nj\). The concentration bound makes the recovered lift modal except with probability at most \((n-1)e^{-\pi^2L}\) at each record. The representative \(u\) is part of this passive interface. The modal congruences and the two-prime precursor are in [Factoring from doubled low digits](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md) and [Factoring a semiprime from independent modal lifts](factoring-a-semiprime-from-independent-modal-lifts.md).

## Which prime powers impose short linear relations?

Write \(D_1<\cdots<D_r\) for the unknown whole prime powers of \(n\). Take a batch of \(M\) independent records, where \(c=3^{-R}\) and \(M\) is a fixed integer larger than \(10(R+1)/c\). In the proof, begin with unrestricted uniform lows. For each \(D_i\) put \(P_i=n/D_i\) and let \(r_i\in\mathbb Z^M\) be the vector of least signed residues of \(2P_i^{-2}u\bmod D_i\) across the batch. All entries are independent, each uniform on the \(D_i\) consecutive centered integers of its row. This follows from CRT and oddness. The public vector \(h\) consists of the residues \(2U_*(u)\bmod n^2\), taken with any integer representatives. The local mode identity yields
\[
                  h\equiv\sum_{i=1}^r P_i^2 r_i\pmod {n^2}.                       \tag{1}
\]
Only this congruence will be used.

Set \(x_i=\log D_i/\log n\), so \(\sum_i x_i=1\). Some \(j\) satisfies \(x_j>2\sum_{i<j}x_i+c\). Otherwise the partial sums \(s_j\) satisfy \(s_j\le3s_{j-1}+c\), giving \(s_r\le c(3^r-1)/2<1\). Denote \(k=r-j+1,\ D=D_j,\ S=\prod_{i<j}D_i,\ V=\prod_{i\ge j}D_i\), so
\[
                           D>n^c S^2,\qquad V\le n.                               \tag{2}
\]
Call rows with \(i\ge j\) large. These choices depend only on \(n\). The algorithm tries every \(k\le R\).

Form the full-rank lattice \(\Lambda=\{z\in\mathbb Z^M:h\cdot z=0\bmod n^2\}\) by integer normal forms. Its short vectors see the large rows separately. Indeed (1) gives \(D_i^2\mid r_i\cdot z\) for each \(i\) and \(z\in\Lambda\). Since \(\|r_i\|\le\sqrt M D_i/2\), every such \(z\) of length less than \(2D/\sqrt M\) is orthogonal over the integers to every large row.

Suppose the \(k\) large rows are independent. Let \(K\) be their common integral orthogonal complement. Inside \(K\), let \(T\) additionally impose \(r_i\cdot z=0\bmod D_i^2\) for each small row. This gives \(T\subseteq\Lambda\) by (1) and \([K:T]\le S^2\). In its span \(K\) has covolume at most the exterior product norm of the large rows, hence at most \(C_M V\). In fact the primitive exterior coordinate vector of the saturated row lattice is Hodge dual, up to sign, to that of \(K\). Saturation divides the exterior norm by the index. Thus \(T\) has rank \(M-k\) and covolume at most \(C_M VS^2\).

For every fixed nonzero \(z\in\mathbb Z^M\), conditioning on all but one entry of a row at a coordinate with \(z_a\ne0\) shows \(\Pr(r_i\cdot z=0)\le1/D_i\). Consequently
\[
           \Pr(K\text{ contains a nonzero vector of length }\le t)
                       \le (1+2t)^M/V.                                             \tag{3}
\]
Here \(K\) denotes the common kernel even on dependent samples. Take \(t=\varepsilon V^{1/M}\), for a small positive constant chosen below. As \(n\) grows, \(V\ge n^c\), so (3) is eventually at most \((3\varepsilon)^M\). On an independent sample outside this event, Minkowski's second theorem in rank \(M-k\) bounds the last successive minimum by
\[
        \lambda_{M-k}(T)
        \le C_M VS^2/t^{M-k-1}
        \le C_{M,\varepsilon}S^2 V^{(k+1)/M}=o(D).                                \tag{4}
\]
The last estimate is uniform by (2) and \((R+1)/M<c\). Since \(T\subseteq\Lambda\), an LLL basis of \(\Lambda\) has its first \(M-k\) lengths bounded by \(C'_M\lambda_{M-k}(T)\), using the fixed-rank successive-minimum bound for LLL. For sufficiently large \(n\) these vectors belong to \(K\) and span its real space. The earlier semiprime proof gives the elementary Gram–Schmidt justification of this LLL bound.

## A well-conditioned primitive row span

We exhibit an event of constant positive probability on which the saturation of the large-row lattice has no additional vectors. Divide each large row by its own \(D_i\). Require the first \(k\) columns of this normalized matrix to lie in a fixed small box about \((1/4)I_k\), small enough that the least singular value is at least \(1/8\). As \(D\ge n^c\) tends to infinity, independent uniform grid coordinates give this event probability at least \(\sigma_R>0\), uniformly over \(1\le k\le R\). Conditional on those columns, their integer minor \(\Delta_0\) is nonzero, with \(|\Delta_0|\le C_RV\le C_R n\). All remaining columns keep their independent coordinate laws.

Failure of primitivity is equivalent, by Smith normal form, to rank loss modulo some prime \(\ell\). The number of linear hyperplanes in \(\mathbb F_\ell^k\) is at most \(2\ell^{k-1}\). For one such hyperplane a nonzero coefficient determines a single residue for the corresponding row coordinate after the others are fixed. A uniform interval of \(D_i\) integers gives any specified residue probability at most \(1/\ell+1/D\). Therefore the probability that all \(M-k\) remaining columns lie in this hyperplane is at most \((1/\ell+1/D)^{M-k}\).

For \(\ell\le\sqrt D\), the total conditional failure probability is bounded by
\[
       2(1+D^{-1/2})^{M-k}
                  \sum_{a=2}^{\infty}a^{-(M-2k+1)} .
\]
With the stated choice of \(M\) this is less than \(1/8\) for all sufficiently large \(n\). For \(\ell>\sqrt D\) only divisors of \(\Delta_0\) matter. There are \(O_R(L)\) such primes, the number of hyperplanes at each is at most \(2(C_R n)^{k-1}\), and the per-column probability is at most \(2/\sqrt D\). The resulting bound \(O_R(L)n^{k-1}C_{M,R}D^{-(M-k)/2}\) tends to zero by (2). Thus, conditional on the box, the rows span a primitive lattice with probability at least \(3/4\) for large \(n\). Choose \(\varepsilon\) in (3) with \((3\varepsilon)^M<\sigma_R/8\). A constant positive probability, uniform in the input, now suffices for the box, primitivity and (4) simultaneously.

## Recovering a factor from the span

For a trial \(k\), compute \(W=\mathbb Z^M\cap(\operatorname{span}_{\mathbb Q}\{b_1,\ldots,b_{M-k}\})^\perp\), where \(b_i\) are the LLL vectors of \(\Lambda\). On the event just proved and at the correct \(k\), \(W\) equals the lattice generated by the large rows. For every integer combination, the box implies
\[
     \left\|\sum_{i\ge j} a_i r_i\right\|
              \ge \tfrac18\sqrt{\sum_{i\ge j} (a_i D_i)^2}.
\]
Hence \(\lambda_1(W)\ge D/8\). The particular row \(r_j\) satisfies \(\|r_j\|\le\sqrt M D/2\), so listing vectors up to \(4\sqrt M\,\lambda_1(W)\) includes it. This costs polynomial bit work even for unsuccessful samples and wrong \(k\). Compute the shortest length in fixed dimension, then enumerate within that fixed multiple. An LLL basis has every Gram–Schmidt length at least \(2^{-(k-1)/2}\lambda_1(W)\) by its consecutive-length inequalities. Backward coefficient enumeration in the ball thus takes only a constant number of steps depending on \(M\). All lattice bases, kernels and saturations in the procedure are computed with polynomial bit length by fixed-dimensional integer linear algebra.

For each listed \(w\) compute the gcd of \(n\) with all entries \(h_a w_b-h_b w_a\). At \(w=r_j\), (1) makes every minor divisible by \(D_j\). If \(k\ge2\), at the underlying prime of any other large \(D_i\) the reduction of \(h\) is a unit times \(r_i\). The large rows have full rank there by primitivity, so some minor of \(h,w\) is nonzero at that prime. The gcd is proper. If \(k=1\) and the input has at least two distinct primes, choose the prime \(\ell\) of any small \(D_i\) in the proof. Conditional on the large rows, \(r_i\bmod\ell\) is uniform on \(\mathbb F_\ell^M\) and \(w\) is nonzero modulo \(\ell\). The chance \(r_i\) lies in the line of \(w\) is \(\ell^{1-M}\). Outside this event some minor excludes \(\ell\). The small-row independence applies because the box, primitivity and minimum event all used just the large rows. Thus there is a fixed \(\delta_R>0\) lower bound for the probability of a verified split under unrestricted lows.

For unit-only records, trial divide through a fixed constant large enough that the probability of any nonunit in \(M\) unrestricted draws is at most \(MR/p_{\min}<\delta_R/4\) on remaining composites. Conditional on every draw being a unit, the success probability therefore stays bounded below. For the observable-high implementation the chance of any nonmodal word is at most \(M(n-1)e^{-\pi^2 L}\), also less than \(\delta_R/4\) for sufficiently large \(n\). Fixed small exceptions may use trial division. All constants and cutoffs can be chosen from the displayed finite box volumes, sum bounds and powers of \(n\). The algorithm tests primality and perfect powers first, accepts only verified proper divisors, and restarts on an independent batch after a miss. These bounds require fixed \(R\) and uniform returned lows. To generate the observed-high records, draw each low uniformly first and use the equality-conditioned law at that low. The separation into congruences for the smaller prime powers and integer orthogonality for the larger ones arose in the passive modal-lift discussion.
