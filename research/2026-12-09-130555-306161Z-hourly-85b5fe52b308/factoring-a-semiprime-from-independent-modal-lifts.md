# Factoring a semiprime from independent modal lifts

Let \(n=pq\) for distinct unknown odd primes \(p<q\), put \(L=\lceil\log_2(2n)\rceil\), and fix an integer \(M\ge7\). A source returns independent uniformly drawn low digits \(u\bmod n\) and their stationary modal lifts \(U_*(u)\bmod n^2\). A constant expected number of batches of \(M\) such samples gives a verified factor in expected \(\operatorname{poly}_M(L)\) additional bit operations. The same receiver works with uniform unit lows, and with one sampled common high digit at multiplicity \(m=n^3L\) when the low representative \(u\) is returned. All lows in a batch are passive, independent draws. The proof was developed jointly with ROOT and the companion research thread.

## The integer vector supplied by the observations

On each unit low put \(y=\lfloor [U^2]_{n^2}/n\rfloor\), where \(U=u+nj\) and \(0\le u,j<n\). From \(u,y\) recover \(j=(y-\lfloor u^2/n\rfloor)(2u)^{-1}\bmod n\) and hence the stationary word \(U\). This also applies when the experiment conditions the observable on the square low \(u^2\bmod n\), provided \(u\) is available. A proper \(\gcd(u,n)\) supplies a factor immediately. The high-digit implementation can discard a batch containing \(u=0\).

The stationary mode has \(2q^{-2}U_*(u)=r(u)\bmod p^2\) and \(2p^{-2}U_*(u)=s(u)\bmod q^2\), with \(r(u),s(u)\) the least signed representatives of \(2q^{-2}u\bmod p,\ 2p^{-2}u\bmod q\). At a unit low the common high digit from \(m=n^3L\) equal observations yields this mode except with probability at most \((n-1)e^{-\pi^2L}\), uniformly in the low. This follows from the gap between the modal local cosine weight and its nearest competitor. [Mode congruences, observable transport and concentration](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

For \(M\) samples let \(r,s\in\mathbb Z^M\) denote their signed-residue vectors. Under unrestricted independent uniform lows all coordinates of the two vectors are independent, uniform on centered intervals of \(p,q\) integers, respectively, by CRT. Form the public vector \(H\) of least signed representatives of \(2U_*\bmod n^2\). Coordinatewise one has the **integer** identity
\[
                         H=q^2 r+p^2 s.
 \tag{1}
\]
The congruences give (1) modulo \(n^2\), and the absolute value of its right side in each coordinate is less than \(n^2(1/p+1/q)/2<n^2/2\). The receiver uses the stationary lift in (1). Its interface for the squared observable includes \(u\) so the preceding inversion can be performed.

## Recovering the integer plane

Write \(K=\{z\in\mathbb Z^M:z\cdot r=z\cdot s=0\}\) and \(\Lambda_H=\{z\in\mathbb Z^M:z\cdot H=0\}\). Suppose \(r,s\) are linearly independent. In its Euclidean span \(K\) has rank \(D=M-2\) and covolume at most \(\|r\wedge s\|_2\le C_Mpq\). Indeed the saturation of \(\mathbb Zr+\mathbb Zs\) has covolume at most this wedge norm and is the integral orthogonal complement of \(K\). A primitive sublattice and its integral orthogonal complement have equal covolume, since their primitive exterior coordinate vectors are Hodge dual up to sign. For \(z\in\Lambda_H\setminus K\), (1) implies \(s\cdot z\) is a nonzero multiple of \(q^2\). Hence
\[
                       \|z\|_2\ge q^2/\|s\|_2\ge 2q/\sqrt M .
 \tag{2}
\]

For a fixed nonzero \(z\), fixing all but one \(r\)-coordinate at an index with nonzero coefficient leaves at most one solution of \(z\cdot r=0\) at that coordinate. The same applies independently to \(s\). Therefore, under unrestricted uniform lows, \(\Pr(z\in K)\le1/(pq)\). For any \(T\ge1\) the union bound gives
\[
              \Pr(\exists\,0\ne z\in K:\|z\|_\infty\le T)
                   \le (2\lfloor T\rfloor+1)^M/(pq).
 \tag{3}
\]
Take \(T=K_0p^{1/(M-3)}\) for a sufficiently large constant \(K_0=K_0(M)\). As \(p\to\infty\), (3) is \(o(1)\) uniformly in \(q>p\) since \(M/(M-3)<2\). Outside this event every Euclidean successive minimum of \(K\) exceeds \(T\). Minkowski's second theorem then gives
\[
           \lambda_D(K)\le C_Mpq/T^{M-3}=C_M q/K_0^{M-3}.
 \tag{4}
\]
Compute an integer-kernel basis for \(\Lambda_H\) and reduce it by LLL at parameter \(3/4\). Its \(i\)-th basis vector has length at most \(C'_M\lambda_i(\Lambda_H)\). In fact, among \(i\) independent vectors of length at most \(\lambda_i\), one has last nonzero reduced-basis coefficient at an index \(j\ge i\). Projection bounds the \(j\)-th Gram–Schmidt length by \(\lambda_i\). The LLL consecutive-length inequalities bound all Gram–Schmidt lengths through \(i\) by \(2^{M/2}\lambda_i\), and size reduction bounds the Euclidean length of basis vector \(i\) by \(\sqrt M\,2^{M/2}\lambda_i\). These estimates apply in the lattice's own span. [Integer orthogonal lattices, successive minima and LLL](https://perso.ens-lyon.fr/gilles.villard/BIBLIOGRAPHIE/PDF/csv18.pdf#page=2)

For \(i\le D\), \(\lambda_i(\Lambda_H)\le\lambda_D(K)\). Choose \(K_0\) so that (4) times \(C'_M\) is less than (2). The first \(D\) reduced vectors lie in \(K\) and span it over \(\mathbb Q\). Their integer orthogonal complement is the saturated plane lattice \(W=(\mathbb Q r+\mathbb Q s)\cap\mathbb Z^M\). Neither \(T\) nor \(q\) is needed in this computation.

## A primitive and well-conditioned plane occurs with positive probability

Require \(r_1,r_2\in[p/4,p/3]\) and \(\gcd(r_1,r_2)=1\). For large \(p\) this has absolute positive probability. Möbius inversion gives \((p/12)^2/\zeta(2)+O(p\log p)\) coprime pairs in the rectangle, by summing the squared counts of multiples with their \(O(1)\) endpoint errors. Independently require \(s_1\in[-q/3,-q/4]\) and \(s_2\in[q/4,q/3]\), again with positive probability. The first minor \(D_0=r_1s_2-r_2s_1\) now satisfies \(pq/8\le D_0\le pq\).

Condition on these choices and on all of \(r\). For a prime \(\ell\mid D_0\), at least one of \(r_1,r_2\) is a unit modulo \(\ell\). If all the minors \(r_i s_j-r_j s_i\) vanish modulo \(\ell\), each \(s_i\) for \(i\ge3\) must therefore take one determined residue. Independence bounds this probability by \((1/\ell+1/q)^{M-2}\). Only primes dividing \(D_0\) can divide every minor. For \(\ell\le\sqrt q\) their summed failure probability is at most \((1+1/\sqrt q)^{M-2}(\zeta(M-2)-1)\). Larger prime divisors of \(D_0\) contribute at most \(\log_2(pq)(2/\sqrt q)^{M-2}\). The combined bound is below \(1/5\) for sufficiently large \(q\) since \(M-2\ge5\). Thus with probability bounded below by a positive constant the rectangle conditions hold and the gcd of all minors is one. The Smith invariant factors of the two-column matrix \([r\ s]\) then give \(W=\mathbb Zr+\mathbb Zs\).

On this event every \(w=i r+j s\), with integers \(i,j\), satisfies \(|i|\le 8\|w\|_2/p\), \(|j|\le8\|w\|_2/q\), by inverting its first two coordinates using the displayed minor. Hence \(\lambda_1(W)\ge p/8\), while \(\|r\|_2\le\sqrt M\,p/2\). The favorable event still has constant positive probability after excluding (3), by its uniform \(o(1)\) bound. On that intersection the public orthogonal-complement computation recovers \(W\), and listing the vectors of norm at most \(4\sqrt M\,\lambda_1(W)\) includes \(r\). For each listed \(v\) compute
\[
            \gcd\!\left(n,\ \gcd_{i<j}|H_i v_j-H_j v_i|\right).
\]
At \(v=r\) the inner gcd is exactly \(p^2\) by (1) and primitivity of the minors, giving \(p\). Verify that every returned divisor is proper.

## Work on every batch and transfer to concentrated samples

If \(H=0\), discard the batch. Otherwise \(\Lambda_H\) has rank \(M-1\), so taking the first \(M-2\) reduced vectors and their integer orthogonal complement always produces a rank-two lattice. Gauss reduction gives its shortest length. In a reduced basis with first length \(\lambda_1\), the second Gram–Schmidt length is at least \(\sqrt3\,\lambda_1/2\). Inside a disk of radius \(4\sqrt M\,\lambda_1\), the second coefficient has \(O_M(1)\) possibilities, and each leaves \(O_M(1)\) possibilities for the first. This bounds enumeration even on arbitrary nonmodal or unfavorable words. Integer kernels, reduction, squared-norm comparisons and gcds on the \(O(L)\)-bit entries have polynomial bit cost for fixed \(M\). If no divisor verifies, repeat independently.

For the interface returning \(u\) and the common observed high digit, a proper gcd from any returned low ends the attempt successfully. With unrestricted uniform lows, the probability a batch contains zero is at most \(M/n\). Conditional on all lows being units, the probability of any error in the reconstructed modal words is at most \(M(n-1)e^{-\pi^2L}\). The unrestricted favorable event therefore gives success with its preceding constant lower bound minus these two vanishing losses. If the source returns uniform unit lows, its distribution of the batch of lows differs from unrestricted uniform lows by at most \(M(1/p+1/q)\) in total variation. This also preserves a constant success rate as \(p\to\infty\). Add the actual cost of acquiring the independent returned pairs.

These bounds hold for sufficiently large \(p\), uniformly in \(q>p\). To cover the remaining inputs without supplying a threshold, also try the next integer trial divisor on each new attempt, starting at two. For bounded \(p\) this finds \(p\) within a bounded number of batches. For larger \(p\), independent batches succeed with uniformly positive probability, so the trial divisions add only polynomial expected bit work. The uniform-low premise concerns the returned lows themselves. Conditioning an initially random-low experiment on a later equality event may change their distribution.
