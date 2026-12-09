# Factoring from partial conic projections at a squared modulus

Fix a bound \(R\ge2\). For any odd \(b>1\) with at most \(R\) distinct prime factors, set \(n=b^2\), \(L=\lceil\log_2(2n)\rceil\), and \(m=n^3L\). Use the conic Fourier intensity at modulus \(n^2\) for \(X^2+\lambda Y^2=1\), with any unit \(\lambda\bmod n^2\), for example \(\lambda=1\). An independent record contains a uniform unit \(u\bmod n\), its canonical low pair \(w=[u(X,\lambda Y)]_n\) for a uniform independent conic angle modulo \(n\), and one projected value. At this fixed \(w\), condition \(m\) independent high pairs on equality of the **full pairs** \(h\in(\mathbb Z/n)^2\), then return \(bh\bmod n\) from the common pair. Equality is normalized separately at each sampled low, so the prior on \((u,w)\) is preserved. The measurement matrix \(bI_2\) has determinant zero modulo \(n\). Conditioning instead on equality of the projections gives a uniform projected pair. [The two conditional experiments and their Smith projections](equality-and-two-projections-of-a-conic-fourier-frequency.md)

**At every such \(b\) with at least two distinct prime divisors, the full-pair experiment gives a verified proper divisor with \(O_R(1)\) independent records in expectation and \(\operatorname{poly}_R(\log b)\) additional expected bit work.** The sampler may return fresh random lows throughout. No factor sizes, exponents or exact prime count are auxiliary inputs. Recursion, with ordinary primality and perfect-power tests, gives complete factoring if records are available at the squared residual moduli. The bit lengths of \(n,n^2,m\) are all \(O(\log b)\), so an expected \(L_n[1/4,O(1)]\) supplier gives the same scale in \(b\). The reduction uses truncated passive modal lifts. The adaptation to squared inputs and the suffix of prime powers below arose in joint discussion with ROOT. [Passive recovery from full modal lifts with bounded prime support](passive-modal-lifts-with-bounded-prime-support.md)

## The public word modulo \(b^3\)

The output gives both coordinates of \(h\bmod b\). Recover the angle modulo \(n\) from \(u,w\), and put
\[
 c_0=(2u)^{-1}\frac{w_1^2+\lambda^{-1}w_2^2-u^2}{n}\bmod n .
\]
Here \(w,u\) are integer representatives and the chosen \(\lambda^{-1}\) is an inverse modulo \(n^2\). The numerator is divisible by \(n\). The unique square root of the dual norm of \(w+nh\) reducing to \(u\bmod n\) is \(U=u+nJ\) with \(J=c_0+Xh_1+Yh_2\bmod n\), by expanding the two squares modulo \(n^2\). At the fixed low, the single-pair stationary weight depends only on \(U\), with the same number of tangent lifts at each radial value. The full equality law raises the radial weight to power \(m\). Thus the projection supplies \(J\bmod b\), or equivalently \(U\bmod b^3\), at this powered law.

Write \(B_1<\cdots<B_r\) for the unknown whole prime powers of \(b\). The whole powers of \(n\) are \(B_i^2\). At the unique mode \(U_*\), the local cosine law gives
\[
 2U_*\equiv (b/B_i)^4 r_i(u) \pmod{B_i^4},\qquad
 r_i(u)=\text{least signed residue of }2(b/B_i)^{-4}u\pmod {B_i^2}.
\]
The probability of a nonmodal full radial word is at most \((n-1)e^{-\pi^2L}\) at every unit low. This follows from the local log-weight loss of at least \(\pi^2/(B_i^2)^3\) at a competing lift and the prescribed \(m\). [Prime-power modes and their concentration](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

Take \(M\) independent records, where \(c=4^{-R}\) and \(M>20(R+1)/c\) is a fixed integer. Let \(H\in\mathbb Z^M\) consist of arbitrary representatives of the public words \(2U\bmod b^3\), and \(r_i\in\mathbb Z^M\) the row of signed residues at \(B_i^2\). First analyze the CRT formula for unrestricted uniform lows, with the modal words defined arithmetically at every low. All entries of all rows are independent, with each entry of \(r_i\) uniform on the \(B_i^2\) consecutive centered integers. Reduction of the mode congruences gives
\[
                     H\equiv (b/B_i)^4r_i \pmod {B_i^3}
                         \qquad(1\le i\le r).                         \tag{1}
\]
We use only these public residues, without choosing any unknown lift to modulus \(b^4\).

## Short relations in the public congruence lattice

Some \(j\) has \(B_j>b^c(\prod_{i<j}B_i)^3\). Indeed, for \(x_i=\log B_i/\log b\), failure at every index would give the partial sums \(s_j\le4s_{j-1}+c\), hence \(1=s_r\le c(4^r-1)/3<1\). Put \(k=r-j+1\), \(S=\prod_{i<j}B_i\), \(V=\prod_{i\ge j}B_i\), \(D=B_j\). Form the full-rank integer lattice \(\Lambda=\{z:H\cdot z=0\bmod b^3\}\). Equation (1) gives \(B_i^3\mid r_i\cdot z\) on \(\Lambda\). Since \(\|r_i\|\le\sqrt M B_i^2/2\), every vector in \(\Lambda\) shorter than \(2D/\sqrt M\) is integrally orthogonal to the last \(k\) rows.

Let \(K\) be the common integer kernel of those rows. When they are independent, \(K\) has rank \(M-k\) and covolume at most \(C_M V^2\). The exterior product bounds the covolume of the saturated row lattice, which equals that of its integer orthogonal complement. On \(K\), the other congruences impose index at most \(S^3\), so \(T=K\cap\Lambda\) has covolume at most \(C_M V^2S^3\). For each fixed nonzero integer \(z\), fixing all but one entry in each large row gives \(\Pr(z\in K)\le V^{-2}\). In particular
\[
        \Pr[\exists\,0\ne z\in K:\|z\|\le t]\le (1+2t)^M/V^2.
\]
For \(t=\varepsilon V^{2/M}\), this is at most \((3\varepsilon)^M\) for large \(b\), since \(V\ge D>b^c\). Outside this event, on independent rows, Minkowski's second theorem on \(T\) gives
\[
 \lambda_{M-k}(T)\le C_M S^3V^2/t^{M-k-1}
             \le C_{M,\varepsilon} S^3 V^{2(k+1)/M}=o(D).
\]
This last estimate is uniform because \(D>b^cS^3\), \(V\le b\), and \(2(R+1)/M<c\). The first \(M-k\) vectors of an LLL-reduced basis of \(\Lambda\) then have lengths \(o(D)\) by the fixed-dimensional successive-minimum bound. They span the rational kernel of the large rows.

## Finding one row and verifying the split

For completeness, normalize each of the last \(k\) rows by its own \(B_i^2\). Require their first \(k\) columns to lie in a fixed small box about \(I_k/4\) with least singular value at least \(1/8\). This has probability at least \(\sigma_R>0\) for all large \(b\), uniformly in \(k\), because \(D>b^c\). Conditional on those columns, their integer minor \(\Delta\) is nonzero with \(|\Delta|\le C_R V^2\le C_R b^2\). For any prime \(\ell\), each hyperplane in \(\mathbb F_\ell^k\) contains a fresh column with probability at most \(1/\ell+1/D^2\). There are at most \(2\ell^{k-1}\) hyperplanes. Summing over primes \(\ell\le D\) and their hyperplanes, the probability that all \(M-k\) fresh columns lie in one such hyperplane is at most
\[
       2(1+1/D)^{M-k}\sum_{a\ge2}a^{-(M-2k+1)}
\]
where the displayed sum ranges over all integers. For \(\ell>D\) only prime divisors of \(\Delta\) matter. Their corresponding union bound is
\[
   O_R(\log b)(C_R b^2)^{k-1}(2/D)^{M-k}=o(1).
\]
The first bound is below \(1/8\) for large \(b\), and the second uses \(c(M-k)>2(k-1)\). Smith normal form therefore gives a primitive row lattice with conditional probability at least \(3/4\). Choose \(\varepsilon\) so that \((3\varepsilon)^M<\sigma_R/8\). The box, primitivity and short-kernel estimate hold together with probability bounded below by a positive constant depending only on \(R\).

The algorithm tries every \(1\le k\le R\). Take the saturated integer orthogonal complement \(W\) of the first \(M-k\) LLL vectors. On the stated event and at the correct \(k\), \(W\) is generated over \(\mathbb Z\) by the large rows. The box gives
\[
 \left\|\sum_{i\ge j} a_i r_i\right\|\ge
                \tfrac18\sqrt{\sum_{i\ge j}a_i^2 B_i^4}.
\]
Thus \(\lambda_1(W)\ge D^2/8\) and \(\|r_j\|\le\sqrt M D^2/2\). Compute the shortest length and list all vectors of \(W\) up to \(4\sqrt M\,\lambda_1(W)\). This includes \(r_j\) on the event. At every trial the rank is fixed. In an LLL basis each Gram–Schmidt length is at least \(2^{-(k-1)/2}\lambda_1(W)\). Enumeration up to the stated radius therefore takes boundedly many coefficient choices per level, once the shortest length has been determined by fixed-dimensional SVP.

For each listed \(v\), take the gcd of \(b\) and all minors \(H_a v_d-H_d v_a\). At \(v=r_j\), (1) includes \(B_j\) in that gcd. When \(k\ge2\), primitivity gives full row rank modulo the prime of every other large component. The reduction of \(H\) there is a unit multiple of that component's row, so some minor excludes its prime. When \(k=1\) and \(r\ge2\), fix the prime \(\ell\) of any smaller component. The row \(r_j\) is primitive. The smaller component's row modulo \(\ell\) is independently uniform in \(\mathbb F_\ell^M\) and lies in the line of \(r_j\) with probability \(\ell^{1-M}\). The events used to guarantee recovery of \(r_j\) depend only on the large rows, so a proper gcd still occurs with constant positive probability.

All returned divisors are verified. Unsuccessful batches and wrong trial ranks cost polynomial bit work in \(\log b\). Write \(\delta_R>0\) for a uniform lower bound on success at unrestricted modal words for sufficiently large \(b\). Passing to uniform unit lows costs at most \(MR/p_{\min}\) in total variation, and returning the actual projected words costs at most \(M(n-1)e^{-\pi^2 L}\). Trial divide through a fixed bound depending on \(R\) before using batches to handle small least primes or small inputs. On the remaining composites the two losses sum to less than \(\delta_R/2\). Independent restarts give the asserted expectation. This supplies a factor readout from the normalized full-first experiment. Constructing an efficient sampler for that experiment remains a separate requirement.
