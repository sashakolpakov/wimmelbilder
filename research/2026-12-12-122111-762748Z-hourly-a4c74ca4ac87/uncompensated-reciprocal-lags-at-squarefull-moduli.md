# Uncompensated reciprocal lags at squarefull moduli

Alexander Kolpakov — Thanksgiving 2026

Let \(n>1\) be odd and squarefull, so every prime dividing \(n\) occurs to at least the second power. For a unit \(A\bmod n\), put \(e_n(x)=\exp(2\pi i x/n)\) and let \(\chi_n\) be the Jacobi symbol. Then
\[
 R_n(A)=\sum_{\substack{z\bmod n\\(z(z-1),n)=1}}
  \chi_n(z)e_n\!\left(A(2-z-z^{-1})\right)
  =\chi_n(-1)e_n(4A)\,G_n(A),\qquad
 G_n(A)=\varepsilon_n\chi_n(A)\sqrt n. \tag{1}
\]
Here \(\varepsilon_n=1\) for \(n\equiv1\bmod4\) and \(i\) for \(n\equiv3\bmod4\). The right side gives the unnormalized sum and its uniform-residue average \(R_n(A)/n\) from the input alone. The Jacobi symbols, phase numerator and square root admit evaluation to \(b\) absolute bits in \(\operatorname{poly}(b+\log n)\) bit work. Every odd input \(m>1\) supplies a squarefull modulus \(n=m^2\) without a squarefull recognition test. At this padded modulus the sum is exactly \(m e_{m^2}(4A)\).

## The local calculation

Write \(G_Q(B)=\sum_{x\bmod Q} e_Q(Bx^2)\). For \(P=p^e\parallel n\), set \(B=A(n/P)^{-1}\bmod P\). The Chinese remainder theorem factors the original sum into the local sums with these parameters. On a residue class of units modulo \(p\), the local Jacobi symbol is constant. For \(f(z)=2-z-z^{-1}\) and \(e\ge2\), summing over \(z=z_0+jp^{e-1}\), \(0\le j<p\), gives a geometric sum with quotient \(e_p(B(-1+z_0^{-2}))\). Only the residue classes \(z\equiv\pm1\bmod p\) can contribute. The unit test on \(z-1\) removes \(+1\).

On \(z\equiv-1\bmod p\), write \(z=-v^2\) with \(v\equiv1\bmod p\). The map is bijective onto the specified residue class because its derivative is a unit at each lift. The same digit-by-digit lifting shows that \(w=v-v^{-1}\) maps \(v\equiv1\bmod p\) bijectively onto \(w\equiv0\bmod p\), since its derivative reduces to \(2\). The phase becomes \(4+w^2\), and every local Jacobi weight is \(\chi_P(-1)\). The sum of \(e_P(Bw^2)\) on \(p\mid w\) equals the full \(G_P(B)\), since summing its last digit at a unit \(w\) gives zero. Thus the negative class contributes \(\chi_P(-1)e_P(4B)G_P(B)\). On the positive class, the parametrization \(z=v^2\) gives \(2-z-z^{-1}=-(v-v^{-1})^2\) and the class contributes \(G_P(-B)\). Multiplying the negative contributions and using CRT for the ordinary quadratic Gaussian proves (1). Its classical evaluation for odd denominators fixes the square-root phase. [Broucke and Vindas, Theorem 2.2](https://backoffice.biblio.ugent.be/download/01HCVTGMV5BVBGG2VA2EZY5Z67/01HJ1755WHQ87JCMFN45M90JJS#page=4)

## The conditional mean

The reciprocal-lag experiment takes unit \(a,h\bmod n\), draws a residue \(t\) subject to \(t,1+ht\) being units, and sets \(u=t/(1+ht)\bmod n\). For \(z=1+ht\) and \(A=a^2/(4h)\), one has
\[
 \chi_n(tu)=\chi_n(z),\qquad
 (u-t)a^2/4=A(2-z-z^{-1})\pmod n .
\]
Thus (1) computes the numerator of the mean of the original signed phase. In the spatial covariance of *Shift-averaged energies of quadratic sums and factor recovery*, equation (6) multiplies that phase by a constant depending on \(a,h,n\) and the spatial lag. One can evaluate the constant by compensating a single admissible pair in its equation (5). The remaining normalization is the number \(Z\) of admissible residues, so that the conditional phase mean is \(R_n(A)/Z\).

Let \(H\) count independent uniform residues through the first admissible \(t\), including that draw. With \(\rho=Z/n=\prod_{p\mid n}(1-2/p)\), the quantity \(\widehat M=H R_n(A)/n\) is an unbiased estimator of the conditional phase mean. Its exact complex variance is
\[
 \mathbb E\left|\widehat M-R_n(A)/Z\right|^2
 =\frac{|R_n(A)|^2}{n^2}\frac{1-\rho}{\rho^2}.
 \tag{2}
\]
The expected number of gcd tests is \(O(1/\rho)\). The \(j\)-th distinct odd prime divisor is at least \(2j+1\). Telescoping gives \(\rho\ge1/(2\omega(n)+1)\), hence polynomial expected bit work per draw, even including the bit length of \(H\). Averaging \(k\) independent outputs gives relative mean-square error \((1-\rho)/k\). One can return the geometric integer and exact symbolic coefficient in (1). On a square \(n=m^2\) with \(m=pq\) a product of two distinct odd primes, the magnitude of the conditional mean equals \(1/(m-2(p+q)+4)\). Absolute error below \(1/(4m^2)\) would recover its integer reciprocal by rounding and hence \(p+q\). This distinguishes the fixed-relative-accuracy estimate (2) from a fine conditional normalizer.

## Other exclusions

For a written list of integers \(k_j\) consider the phase sum over units \(z\) for which all \(z-k_j\) are units. The empty list is allowed. For each \(\sigma=\pm1\) compute
\[
 D_\sigma=\gcd\!\left(n,\left(\prod_j(\sigma-k_j)\right)^{\lceil\log_2 n\rceil}\right)
\]
by modular arithmetic. This divisor contains the full prime power \(p^e\parallel n\) precisely when some exclusion removes the \(\sigma\) residue class at \(p\). A proper \(D_\sigma\) gives a verified coprime split. If each \(D_\sigma\) is either \(1\) or \(n\), the allowed stationary classes are the same at every prime. Removing both gives zero. Removing just \(+1\) gives (1), and removing just \(-1\) gives \(G_n(-A)\). With neither removed the formula is the product of the sums of the two local contributions. Evaluating that product from the factorization is immediate. A fast evaluation from an arbitrary unfactored input in this last case remains open here. General exclusion lists describe a phase sum on \(z\). The original experiment corresponds to the list \((1)\).

Write \(R_n^{\rm full}(A)\) for the sum over all unit \(z\). The two-class product has the exact interpretation
\[
 R_n^{\rm full}(A)=G_n(-A)
     \sum_{\substack{x\bmod n\\x^2=x}} e_n(4Ax). \tag{3}
\]
Indeed \(G_P(-B)=\chi_P(-1)G_P(B)\), so the local sum is \(G_P(-B)(1+e_P(4B))\). Its two terms select \(x=0,1\) in the local ring. The Chinese remainder theorem gives precisely all idempotents in (3). Setting \(v=2x-1\) turns the sum into \(e_n(2A)\sum_{v^2=1}e_n(2Av)\). This recovers the mixed-root Salié trace at the surviving frequencies. [Earlier idempotent Fourier calculation](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/semiprime-recovery-2026-12-01/parity-contractions-of-untagged-idempotent-sums.md)

At \(n=m^2\) the Jacobi weight on units is one. The substitution \(y=-Az\) identifies \(e_n(-2A)R_n^{\rm full}(A)\) directly with the square-modulus Kloosterman sum \(\sum_{y\ {\rm unit}}e_n(y+A^2/y)\). Multiplication by two permutes the unit parameters in the archived magnitude theorem. Consequently there are absolute constants \(\delta,\eta>0\) for which an estimate of \(|R_{m^2}^{\rm full}(A)|\) within \(\delta m\) with probability \(1-\eta\) over a uniform unit \(A\) and fresh internal randomness suffices to split every odd \(m\) with at least two prime bases. The reduction uses an expected polynomial number of calls and polynomial additional bit work in \(\log m\). A uniform \(L_m[1/4,O(1)]\) expected evaluation bound on these inputs would give the corresponding all-input factoring bound by verified recursion and perfect-power tests. This consequence uses the unrestricted magnitude. Formula (1) gives the restricted magnitude \(\sqrt n\) at every unit parameter. [Square-modulus Kloosterman magnitude theorem](https://github.com/sashakolpakov/wimmelbilder/blob/1258103dc65688c3efdaddba39904597be7c46e8/research/2026-12-09-101504-292350Z-hourly-24e88a20d4e4/factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

## A zero conditional mean on cubes

There is a second choice of the inverse lag on every odd input \(m>1\). Take \(n=m^3\), \(h=m\), and \(a\) a unit. Now \(z=1+mt\) is always a unit, and a uniform admissible \(t\) is uniform among the units modulo \(m^3\). The Jacobi weight is one because \(z\equiv1\bmod p\) for each \(p\mid m\). The phase reduces to
\[
 e_{m^2}\!\left(-\frac{a^2t^2}{4(1+mt)}\right).
\]
Modulo \(m^2\) one has \(1+mt=(1+mt/2)^2\). The substitution \(s=t/(1+mt/2)\) permutes the units modulo \(m^2\), with inverse \(t=s/(1-ms/2)\). The reductions of the original unit \(t\) are uniform there. For each unit \(s_0\bmod m\), summing \(e_{m^2}(-a^2s^2/4)\) over \(s=s_0+jm\), \(0\le j<m\), gives zero because the quotient \(e_m(-a^2s_0/2)\) is a primitive \(m\)-th root. Both the numerator and the conditional mean vanish, for every \(m\), including those with repeated prime factors. The fixed spatial multiplier in the covariance preserves this cancellation.

## Exact finite checks

The accompanying integer-arithmetic program compares phase histograms modulo the cyclotomic polynomial. It checks 95 prime-power residue classes and 320 exclusion-list cases on eight squarefull moduli. The latter include 42 with a proper saturated divisor and 95 with both stationary classes surviving at every prime. It verifies 1,662 original reciprocal substitutions and 15,980 original cube phases, including all lifts on the six prescribed cube bases. All twelve cube sums vanish exactly. Fixture factorizations serve only the independent local comparison.
