# Exact Haar products of elliptic complements and half-size prime pairs

12 December 2026. This proof combines the project's two-circle source with a Jacobi-sum mixing bound, an exact rare-rejection correction, and a short lattice readout. The public elliptic coefficients and evaluated addresses vary with the draw. No prescribed-curve or prescribed-address conditional sampler is assumed.

Let \(N\) be odd, let \(R=\mathbb Z/N\), and put
\[
G_N=(R^\times)^2,\qquad L=\lceil\log_2(2N)\rceil,\qquad K=24.
\]
The main construction applies when every prime divisor of \(N\) is at least 53. Trial division by the fixed primes below 53 either supplies a proper factor, completes a prime-power input, or leaves such a residual. Prime and perfect-power tests may be performed first. For the asymptotic prime-pair conclusion, finitely many smaller inputs can be factored directly. No balance or squarefreeness assumption is made.

**Theorem.** There is an exact expected-polynomial-bit algorithm that draws \(K\) two-circle records with public data
\[
\mathcal P_i=(c_i,x_i,P_i),\qquad
P_i=(c_i^2x_i^2,c_i^2x_i y_i z_i)\in
E_{c_i}:V^2=U(U-1)(U-c_i^2),
\]
and privately retains \(y_i,z_i\). Every record satisfies
\[
x_i^2+y_i^2=1,\quad (c_i x_i)^2+z_i^2=1,
\quad x_i y_i c_i z_i(c_i^2-1)\in R^\times.
\tag{1}
\]
The product
\[
H=\prod_{i=1}^K(1-x_i^2)=\left(\prod_{i=1}^K y_i\right)^2
\tag{2}
\]
is exactly uniform on \(G_N\). Conditional on all the signed public points \(P_i\), the full coordinates \(x_i,c_i\), and every public selection in the construction, \(Y=\prod_i y_i\) is uniform among all square roots of \(H\).

For every sufficiently large such \(N\), further rejection in expected polynomial bit work produces distinct primes
\[
\frac T2<a<b\le T,\qquad a\equiv b\equiv3\pmod8,\qquad
T=\lfloor\sqrt N/4\rfloor,
\tag{3}
\]
with \(H=a/b\bmod N\). The private \(Z=bY\) is then uniform among all native roots of \(ab\), conditional on the complete public elliptic bank and the prime labels. The pair is uniformly distributed among the pairs in (3) that occupy the same squareclass modulo \(N\). The individual primes are not asserted to be squares modulo \(N\).

## 1. The raw two-circle law

Draw two independent uniform points
\[
(x,y),(x',z)\in\{(u,v)\in R^2:u^2+v^2=1\}.
\]
Reject unless \(x,y,x',z,x'^2-x^2\) are all units. Set \(c=x'/x\) and form the public record above. These are exactly the guards used here. Additional third- or fourth-division guards from other elliptic interfaces are not imposed in this theorem.

The circle source itself is factor-free. In the quadratic algebra \(A=R[i]\), \(i^2=-1\), draw \(w=A_0+B_0i\) uniformly, reject unless \(A_0^2+B_0^2\) is a unit, and return \(w/\overline w=x+yi\). Its kernel on \(A^\times\) is \(R^\times\). At \(p^e\parallel N\), direct counting gives image size \(p^{e-1}(p-\chi_p(-1))\), equal to the full circle size. Thus every circle point has the same number of preimages and the output is exact Haar. The unit-algebra acceptance is at least \((\varphi(N)/N)^2\).

Write \(d_p=p-\chi_p(-1)\). There are \(d_p-4\) circle points modulo \(p\) with both coordinates nonzero. For a fixed first such point, the second point has \(d_p-8\) admissible choices: in addition to its four axis points, precisely the four points \(x'=\pm x,\ z=\pm y\) are excluded. This count is independent of the first point. At \(p^e\), each allowed point has \(p^{e-1}\) lifts. The raw first circle consequently stays uniform after both guards.

The two-circle acceptance at a prime is
\[
(1-4/d_p)(1-8/d_p)\ge(1-1/p)^{16}\quad(p\ge53).
\tag{4}
\]
For example, \(\log(1-u)\ge-u/(1-u)\) bounds its logarithm below by
\(-4/(p-5)-8/(p-9)\ge-15/p\), while \(16\log(1-1/p)\le-16/p\). If the distinct prime divisors are \(p_1<\cdots<p_w\), then
\(\prod p_j/(p_j-1)\le w+1\le L+1\). Therefore these rejections have polynomial expected cost on all residual inputs. Sample each record by its own rejection loop and take \(K\) independent completed records.

At a single prime, \(u=y^2\) is uniform on
\[
S_p=\{u\in\mathbb F_p^\times:u,\ 1-u\text{ are nonzero squares}\},
\qquad |S_p|=(p-4-\chi_p(-1))/4.
\tag{5}
\]
At \(p^e\), it is uniform on the full inverse image of \(S_p\) inside the unit squares. Indeed each such \(u\) has two choices for \(y\), two for \(x\), and a constant number of admissible second-circle points. Thus all higher lifts are uniform. CRT gives independence between the native prime-power components of a raw record.

## 2. Explicit product mixing

Let \(G_p=(\mathbb F_p^\times)^2\), \(q_p=|G_p|=(p-1)/2\), and let \(\nu_p\) be uniform on \(S_p\). A nontrivial character \(\xi\) of \(G_p\) extends to a character \(\psi\) of \(\mathbb F_p^\times\) different from both \(1\) and the quadratic character \(\chi\). With all multiplicative characters extended by zero at zero,
\[
\sum_{u\in S_p}\psi(u)
=\frac{J(\psi,\chi)+J(\psi\chi,\chi)-2}{4}.
\tag{6}
\]
The subtraction removes \(u=1\). In both Jacobi sums the two characters and their product are nontrivial, so each has absolute value \(\sqrt p\). It follows that
\[
|\widehat\nu_p(\xi)|
\le\frac{2\sqrt p+2}{p-5}\le\frac3{\sqrt p}
\qquad(p\ge29).
\tag{7}
\]
The Jacobi identity and absolute-value bound follow from the Gauss-sum product formula; see [Conrad, Gauss and Jacobi sums, Theorems 2.4–2.6](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf).

Let \(\mu_p=\nu_p^{*24}\), the multiplicative convolution. Fourier inversion gives, at every \(h\in G_p\),
\[
\left|q_p\mu_p(h)-1\right|
\le(q_p-1)(3/\sqrt p)^{24}
\le \frac{3^{24}}2p^{-11}\le\frac14p^{-4},
\qquad p\ge53.
\tag{8}
\]
For the final inequality it suffices that \(p^7\ge2\cdot3^{24}\), which holds at \(p=53\) and above. In particular the product law has full support. Since the factors' higher lifts are uniform, the product law modulo \(p^e\) is uniform within each residue fiber above \(h\), with mass \(\mu_p(h)/p^{e-1}\) at each such product.

The small-prime preprocessing is substantive. For example \(S_{13}=\{4,10\}\). The product of 24 elements of this set is confined to \(\{1,3,9\}\), a proper subgroup of \(G_{13}\). No reweighting that preserves these raw records can give Haar product on all of \(G_{13}\). The theorem therefore handles those inputs by factor exits, rather than asserting an impossible conditional law.

## 3. Exact correction with independent rare prime tickets

Put
\[
\alpha_p=p^{-4},\qquad c_p=1-\alpha_p/2,\qquad
A_p(h)=\frac{c_p}{q_p\mu_p(h)}.
\tag{9}
\]
Equation (8) implies
\[
0\le1-A_p(h)\le\alpha_p .
\tag{10}
\]
Indeed if \(q_p\mu_p(h)=1+\epsilon\), \(|\epsilon|\le\alpha_p/4\), then
\[
1-A_p(h)=\frac{\alpha_p/2+\epsilon}{1+\epsilon},
\]
which lies between zero and \(\alpha_p\). To implement the local acceptance \(A_p(h)\), it therefore suffices to obtain an independent Bernoulli \(\alpha_p\) ticket, and only on that ticket reject with probability \((1-A_p(h))/\alpha_p\).

All these independent tickets can be generated without factoring \(N\) in advance. Draw one uniform integer \(U\bmod N\) independently of the bank and factor \(g=\gcd(U,N)\) by ordinary trial division. For every discovered prime \(p\mid g\), independently retain it with probability \(p^{-3}\). For each native base the initial event \(p\mid U\) has probability \(p^{-1}\), independently of the other bases, so the retained tickets are exactly independent Bernoulli \(p^{-4}\) variables.

This trial division has polynomial expected work. On a realized \(g\), the number of trial candidates is at most a constant plus \(\sum_{p\mid g}p\). Hence its expectation is at most a constant plus
\[
\sum_{p\mid N}p\,\Pr(p\mid U)=\omega(N).
\tag{11}
\]
Repeated division extracts a discovered prime's multiplicity when needed. The arithmetic has \(O(L)\)-bit inputs. Rare trials can be expensive; no uniform per-trial polynomial cap is claimed.

On a retained \(p\), enumerate \(G_p,S_p\) and compute the convolution counts by the elementary recurrence
\[
B_1(h)=\mathbf1_{S_p}(h),\qquad
B_{j+1}(h)=\sum_{u\in S_p}B_j(hu^{-1}).
\tag{12}
\]
Then \(\mu_p(h)=B_{24}(h)/|S_p|^{24}\). This costs \(O(Kp^2\operatorname{poly}(L))\) bit operations, with integers of \(O(K\log p)\) bits. It uses no discrete logarithm and no character evaluation. The exact rational rejection coin in (10) is then paid. Averaged over the tickets, this part costs at most
\[
O\left(K\operatorname{poly}(L)\sum_{p\mid N}p^{-4}p^2\right)
=\operatorname{poly}(L).
\tag{13}
\]
There is no enumeration of unknown prime-power lifts.

If any ticket rejects, discard the entire \(K\)-record bank and start afresh. Otherwise keep every record unchanged. Conditional on a raw bank, the acceptance probability is exactly
\[
\prod_{p\mid N}A_p(H\bmod p).
\tag{14}
\]
Multiplying its raw product law by (14) cancels every \(\mu_p\), leaving a constant density on \(G_N\). The average acceptance is \(\prod_{p\mid N}c_p\), bounded below by an absolute positive constant. For example it is at least \(1-\frac12\sum_{n\ge53}n^{-4}>1/2\). The full corrected sampler therefore has polynomial expected bit work.

This is rejection of whole records, not resampling or changing an elliptic point after its creation. Conditional on the resulting product \(H\), the original raw bank's conditional distribution is preserved.

## 4. Protection of the native signs

For one record, conditional on \(c,x\) and the signed ordinate \(V(P)\), the product
\[
yz=V(P)/(c^2x)
\]
is fixed. At each odd prime power, the two possible simultaneous choices are \((y,z)\) and \((-y,-z)\). Both occur equally often in the original Haar circle law. These choices are independent across the native prime powers and across records.

Every correction decision depends on \(H\bmod p\), which is computed from the public values \(y_i^2=1-x_i^2\). It does not depend on these simultaneous sign choices. Therefore, after correction and conditional on all displayed public data, the \(K\) hidden sign vectors remain independent and uniform. Their product makes \(Y\) uniform on the complete set of roots of \(H\), including when \(N\) has repeated prime powers. The raw circle-generation seeds and hidden \(y_i,z_i\) are not part of the public record.

## 5. A half-size prime-pair readout on every residual

Let \(\mathcal A\) be the primes \(a\equiv3\bmod8\) in \((T/2,T]\) that are coprime to \(N\), and put \(n=|\mathcal A|\). The prime number theorem in the fixed progression \(3\bmod8\) gives
\[
n\gg\sqrt N/\log N.
\tag{15}
\]
Removing at most \(\omega(N)\) native prime labels does not change this lower bound for sufficiently large \(N\). This uses only a fixed-modulus progression theorem, not primes in growing moduli or an input-dependent splitting class. See [Kedlaya, primes in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html).

There are \(e=2^{\omega(N)}\) squareclasses of \(R^\times\). If \(n_z\) counts the primes of \(\mathcal A\) in class \(z\), the number of eligible pairs \(a<b\) is exactly
\[
\sum_z\binom{n_z}{2}
=\frac12\left(\sum_z n_z^2-n\right)
\ge\frac12(n^2/e-n).
\tag{16}
\]
The elementary bound \(\omega(N)=O(\log N/\log\log N)\), obtained from the product of the first \(\omega(N)\) distinct primes, implies \(e=N^{o(1)}\). Thus \(n\ge2e\) for all sufficiently large inputs, and (16) is at least \(n^2/(4e)\).

For each such pair, \(a/b\) lies in \(G_N\). Distinct pairs have distinct ratios modulo \(N\): if \(ab'\equiv a'b\pmod N\), then
\[
|ab'-a'b|\le T^2<N.
\]
It is therefore zero as an integer. Reduced positive prime fractions are equal only for the same ordered pair. As \(|G_N|=\varphi(N)/e\), a uniform \(H\in G_N\) addresses an eligible pair with probability
\[
\frac{\sum_z\binom{n_z}{2}}{|G_N|}
\ge\frac{n^2}{4\varphi(N)}
\gg\frac1{\log^2N}.
\tag{17}
\]
The squareclass index cancels. This is why the argument covers unbalanced inputs and arbitrarily many repeated native powers.

To find the pair when present, Gauss-reduce the index-\(N\) lattice
\[
\Lambda_H=\{(a,b)\in\mathbb Z^2:a\equiv Hb\pmod N\}.
\]
An eligible vector is primitive and has length at most \(\sqrt2T\). Any two independent lattice vectors have determinant of magnitude at least \(N\). Hence every shorter vector must be collinear with this eligible vector, since \(2T^2<N\). Its integer primitivity then makes it the unique shortest vector up to sign. Exact two-dimensional Gauss reduction finds it in polynomial bit work. Check positivity, (3), distinctness, primality and the unit guards. If the checks fail, restart the complete corrected-bank trial. There is no search through the prime pool or inventory of all lattice points.

Each successful \(H\) has exactly one pair, so the final law is uniform on the eligible pairs. Equation (17), together with the expected cost already proved, gives polynomial expected total work. Correlation between a trial's work and its success is harmless: for independent restarted trials, the expected total work is the expected trial work divided by the success probability.

Finally \(Z=bY\) has square \(ab\), and its native sign is still uniform conditional on the whole public bank and the accepted pair, because the pair test used \(H\) only.

## 6. Acquisition scope

The construction supplies a random compatible prime pair with a protected root and a retained public bank of elliptic points. It does not sample a new root conditional on a previously prescribed pair, a previously fixed curve, or an earlier public bank. Independent repetitions give independent forward outputs. If \(\mathcal M\) is the set of eligible pairs, two independent outputs coincide with probability exactly \(1/|\mathcal M|\); (16) gives only \(O(2^{\omega(N)}\log^2N/N)\). No target-cost collision probability follows.

A supplied square shift \(v=s^2\in R^\times\), with its root \(s\) known, may replace \(H\) by \(vH\) and \(Y\) by \(sY\). Haar uniformity and the pair count are unchanged. This transports the retained mark; it does not create a second independent mark at an old target.

All calculations above are unconditional expected-time operations. They use no factoring oracle or smaller-input factoring call. A proper gcd encountered during preprocessing or computation may be returned as a verified factor exit. For the exact probability statements, one can instead run the stated rejection loops and retain the prescribed law. This theorem acquires a structured forward source; a useful independent comparison or other relation-acquisition operation is still needed for an all-input factoring algorithm at the quarter scale.
