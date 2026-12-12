# Arbitrary translations in Fourier band Grams of Jacobi panels

Let \(L=\lceil\log_2(2N)\rceil\) and \(T=\lfloor\sqrt N/8\rfloor\). For a screened pairwise-coprime Jacobi panel, the normalized cross term in any rational frequency arc can be evaluated to absolute error \(2^{-b}\), for **every** relative physical shift \(h\bmod P\), in deterministic bit work
\[
       L^{O(1+b/L)}\operatorname{poly}(b,\text{written input length}).
\]
For \(b=O(L)\) this is polynomial even when the least signed residue of \(h\) has order \(P\), a period with \(O(L^2)\) bits. The result also applies to distinct unit slopes and intercepts on the two physical inputs when the frequencies use a common band.

## Normalization and the small subsets

Use \(t=O(L)\) rows \(H_i=R_i p_i q_i\). The \(3t\) components are pairwise coprime, the private primes \(p_i,q_i\) belong to \((T,2T]\), all factorizations are supplied, \(H_i\equiv1\bmod8\), and \(\omega(R_i)=O(\log(2L))\). The screened row sampler costs expected polynomial bit work and preserves the held native prime signs. Put \(m_i=\operatorname{rad}(H_i)\), \(P=2\prod_i m_i\), \(e(z)=\exp(2\pi i z)\), and
\[
 w_\eta(x)={\bf1}_{x\ {\rm odd}}\,2^{-t}\prod_i(1+\eta_i(x/H_i)).
\]
Write \(\widehat w_\eta\) for its normalized negative-exponent Fourier transform and \(E=\sum_k|\widehat w_\eta(k)|^2\). The requested scalar for the half-open arc \(B\) is
\[
 E^{-1}\sum_{k/P\in B}\widehat w_\eta(k)\overline{\widehat w_\nu(k)}e(hk/P).
 \tag{1}
\]
The arc may wrap. Empty and full arcs are permitted. All shifts may be reduced modulo \(P\).

Only equal row subsets \(S\) contribute to the two transforms in (1), since a private prime has zero frequency for an absent row and nonzero frequency for an active row. Define
\[
 \rho_i=\varphi(m_i)/m_i,\quad
 \lambda_S=\frac{\prod_{i\in S}\rho_i}{\prod_i(1+\rho_i)},\quad
 \xi_S=\prod_{i\in S}\eta_i\nu_i .
\]
Then (1) is \(\sum_S\lambda_S\xi_S\mathbb E_S[{\bf1}_B(\theta)e(h\theta)]\), with \(\sum_S\lambda_S=1\). Under the conditional power law, \(\theta\) is the sum of independent local frequency angles. The parity coordinate is fair on \(0,1/2\). With \(s=|S|\), the \(2s\) active private coordinates together give a shifted uniform unit modulo \(D_S=\prod_{i\in S}p_iq_i\). Conditional on every other coordinate, the probability of **any** half-open arc differs from its length by at most
\[
       2^{2s}/\varphi(D_S)\le\kappa^s,\qquad \kappa=4/(T-1)^2 .
       \tag{2}
\]
This follows by inclusion–exclusion for the units on one lifted real interval. For \(s\le s_0\) the sharp expectation itself is available: expand the local frequency probabilities as affine functions of prime-divisibility indicators and sum the phases on each resulting arithmetic progression by geometric doubling. The number of subset–divisor pairs is \(L^{O(1+s_0)}\). The binary cost per pair is polynomial in \(b,\log P\) and the written endpoint lengths, also when the phase ratio equals one. The local probability table and the screening argument are given in the [band-Gram construction](https://github.com/sashakolpakov/wimmelbilder/blob/0b4bb155a0ad3f87ba4a8698317207bf9885b67d/research/2026-12-12-073650-955417Z-hourly-c81cdacce3ed/fine-fourier-band-grams-for-translated-jacobi-panels.md).

## Smoothing the band before the modulation

For integer \(G\ge2\), let
\[
 K_G(u)=G^{-1}\left|\sum_{v=0}^{G-1}e(vu)\right|^2,\qquad
 g={\bf1}_B*K_G .
\]
The kernel has integral one. Under the conditional law for a nonempty subset \(S\),
\[
 \mathbb E_S|{\bf1}_B(\theta)-g(\theta)|
       \le \frac{1/2+\log G}{G}+2\kappa^s .                    \tag{3}
\]
Indeed the symmetric difference of the arc with its translate by \(u\) has length at most \(2\|u\|\) and is a union of at most two half-open arcs. By (2), its conditional mass is at most \(2\|u\|+2\kappa^s\). Integrate against \(K_G\). The bound \(K_G(u)\le\min(G,1/(4G\|u\|^2))\) and a split at \(\|u\|=1/(2G)\) give (3). Since \(|e(h\theta)|=1\), this error bound is independent of \(h\), including frequencies exactly at an arc endpoint.

Write \(g(\theta)=\sum_{|j|<G}a_je(j\theta)\). On a lift \(B=[\alpha,\beta)\), \(a_0=\beta-\alpha\), and
\[
 a_j=(1-|j|/G)\frac{e(-j\alpha)-e(-j\beta)}{2\pi i j}
 \quad(0<|j|<G).
\]
In particular \(\sum_j|a_j|\le A_G=1+2(1+\log G)/\pi\). We will compute selected coefficients from this formula without forming the list of \(2G-1\) indices.

For a present row let \(C_i(n)\) denote the characteristic function at \(n\) of all its odd local power coordinates. A prime \(\ell\mid H_i\) contributes one if \(\ell\mid n\). Otherwise an odd exponent contributes \(-1/(\ell-1)\), and a positive even exponent contributes \((\ell-2)/(\ell-1)\). These are the additive means of the local frequency law: at odd exponents the reduced frequency is uniform nonzero; at even exponents its probability at zero is \((\ell-1)/\ell\), and each nonzero residue has probability \(1/[\ell(\ell-1)]\). CRT inverse cofactors permute nonzero residues. Consequently the subset characteristic value is
\[
       C_S(n)=\mathbb E_S e(n\theta)
              ={\bf1}_{2\mid n}\prod_{i\in S}C_i(n).             \tag{4}
\]
These evaluations work at zero and at every negative integer, using ordinary divisibility.

## Listing the exceptional harmonics

Set \(G=2^{2b+12}\) for \(b\ge1\), and take \(r=1+\lceil\log_T(2G)\rceil\). Sufficiently small \(N\) can be handled directly. The integer \(r\) can be chosen by comparing powers of \(T\). List the offsets \(|j|<G\) for which at least \(r\) of the panel's \(2t\) private primes divide \(h+j\). For each \(r\)-element subset of those primes with product \(U\), solve \(j=-h\bmod U\) on \([1-G,G-1]\). There is at most one answer, since \(U>2G\). Deduplicate the answers. When \(r>2t\) the list is empty. Thus enumeration uses at most \(\binom{2t}{r}\) trials, with polynomial bit work per trial, for any binary \(h\).

At an unlisted offset, at most \(r-1\) private primes divide \(h+j\). Therefore for \(2s\ge r-1\)
\[
 |C_S(h+j)|\le (T-1)^{-(2s-r+1)} .
 \tag{5}
\]
Each missing divisibility condition at an active prime supplies one small factor in (4); the other factors have modulus at most one. Choose the smallest \(s_0\ge0\) such that at \(s=s_0+1\),
\[
  2s\ge r-1,\qquad 2\kappa^s\le2^{-b-3},\qquad
  A_G(T-1)^{-(2s-r+1)}\le2^{-b-3}.
\]
If that choice would exceed \(t\), take \(s_0=t\) and use only the sharp small-subset evaluator. Logarithms or conservative integral upper bounds in these cutoffs suffice. Since \(\log T\asymp L\), \(s_0,r=O(1+b/L)\).

At each listed \(j\), compute the characteristic sum for *all* subsets by
\[
 \sum_S\lambda_S\xi_S C_S(n)
 ={\bf1}_{2\mid n}\prod_{i=1}^t
       \frac{1+\eta_i\nu_i\rho_i C_i(n)}{1+\rho_i},
 \qquad n=h+j.                                                \tag{6}
\]
Subtract its \(s\le s_0\) summands, multiply by \(a_j\), and sum over the list. Add the previously computed sharp low-subset values. For every high subset, (3) bounds smoothing error and (5) times \(A_G\) bounds its unlisted harmonics. With the displayed \(G\), the first term in (3) is also at most \(2^{-b-3}\). Weighting these errors by \(\lambda_S\) and summing leaves a strict margin for numerical rounding, irrespective of the Walsh signs \(\xi_S\). If \(n=0\), every private prime divides it. Its contribution at any existing high subset is retained; when \(r>2t\) the chosen error cutoff can be taken to treat all subsets exactly.

The number of listed harmonics, the number of explicitly treated subsets, and their product are all \(L^{O(1+b/L)}\). The prime factors, \(\rho_i\), and local characteristic values are rational with common denominator bit lengths polynomial in \(L\). The subset-sum normalization uses \(\prod_i(1+\rho_i)\), also of polynomial bit length. One can evaluate (6) and its low-subset subtraction exactly before multiplying by the Fourier coefficient. The arc endpoints and \(h\) enter reduced rational phases, and \(\log G=O(b+1)\). Computing each \(a_j\) with \(b+O((1+s_0+r)\log(2L)+\log P)\) absolute guard bits suffices by the triangle inequality; exact rational phase reduction uses the written endpoint lengths. The same geometric doubling guard applies to the sharp low subsets. This proves the asserted bit bound without a factor proportional to \(G\), \(P\), or the numerical shift.

## Two affine inputs on the same band

Take \(f(x)=w_\eta(ax+c)\), \(g(x)=w_\nu(dx+v)\) with \(a,d\) units modulo \(P\). The normalized Fourier transform of \(f\) is \(e(k a^{-1}c/P)\widehat w_\eta(k a^{-1})\). A unit dilation preserves the zero/nonzero frequency pattern and the even-exponent factors. Each odd-exponent Legendre factor of an active row acquires the scalar \((a/\ell)\); its inverse gives the same sign. Equivalently the row sign is relabeled as \(\eta'_i=\eta_i(a/H_i)\). The parity frequencies 0 and \(P/2\) are fixed by a unit. The corresponding sign for the other input is \(\nu'_i=\nu_i(d/H_i)\). Thus the cross term of \(\widehat f,\widehat g\) on the common band is exactly (1) with signs \(\eta',\nu'\) and shift
\[
                         h=a^{-1}c-d^{-1}v\pmod P .
\]
Any additional requested relative translation adds to \(h\). Each input has the same total energy \(E\). Multiplying both original row-sign vectors coordinatewise by the same sign vector leaves all these cross terms invariant, since the two Walsh signs multiply. The claim uses a single frequency band shared by both transforms.

## Finite checks

A direct normalized FFT on a synthetic period of 92,378 was compared with full divisibility expansion and with the sparse harmonic algorithm. Five bands included an empty arc, the full circle, a singleton grid site and a wrap. Seven signed shifts included 142-bit and 128-bit integers, representatives near half the period, and zero, positive and negative retained harmonics. On 140 sign-and-band comparisons the maximum error of the exact expansion against the FFT was \(1.30\cdot10^{-13}\). The approximation with \(G=32\) and \(s_0=1\) omitted actual harmonics and had maximum error below 0.00192, always below 0.061 times the corresponding error budget. All 35 high-subset comparisons satisfied the separate smoothing and omission bounds. Fifteen direct affine-input comparisons had maximum discrepancy \(8.47\cdot10^{-17}\). The evidence retains the original six-shift protocol and a pre-comparison coverage amendment adding a shift with a negative, resonant even harmonic. These small numerical cases test formulas with explicit budgets; the precision and bit-work guarantees follow from (2)–(6).

The Fejér smoothing and private-prime divisibility argument arose in the collaborative Jacobi-panel discussion. The residue-list implementation and finite checks were developed for this addendum.
