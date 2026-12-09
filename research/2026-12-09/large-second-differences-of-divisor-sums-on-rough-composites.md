# Large second differences of divisor sums on rough composites

Let \(U\) be large, \(1\le P\le U^{1/3}\) an integer, \(D=30P\), and \(\exp(\sqrt{\log U})\le B\le2\exp(\sqrt{\log U})\). For any fixed \(0<\alpha\le1\), take an interval of starting points of length \(\asymp U^\alpha\) contained in \((U,2U-2D]\). It contains \(U^{\alpha-o(1)}\) starts \(n\) of pairwise disjoint triples \((n,n+D,n+2D)\) with
\[
 \Delta_D^2\sigma_1(n)
 :=\sigma_1(n)-2\sigma_1(n+D)+\sigma_1(n+2D)
 \ \ge\ \frac{U}{8B}.
\]
Every member is an odd composite, has no prime factor at most \(B\), and is not a perfect power. The interval condition concerns the available starts. To have all members inside a narrower prescribed subband one needs room for \(2D\) in addition to that interval. Taking \(P=1\) gives the fixed step \(30\).

## Three prescribed valuations

Put \(B'=B^3\). Choose a prime \(2B<p<4B\) coprime to \(D\), and two distinct primes \(2B'<r_1,r_2<4B'\) coprime to \(30Dp\). These choices are uniform in \(P\). The prime number theorem gives \(\gg T/\log T\) primes between \(2T\) and \(4T\), while an integer of size \(U^{O(1)}\) has at most \(O(\log U/\log T)\) prime factors there. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

Impose the congruences
\[
 n\equiv1\bmod2,\quad n\equiv p\bmod p^2,\quad
 n+D\equiv r_1\bmod r_1^2,\quad n+2D\equiv r_2\bmod r_2^2 .
\]
Their moduli are pairwise coprime. They give one class modulo \(M=2p^2r_1^2r_2^2=\exp(O(\sqrt{\log U}))\). In the given starting interval, write \(n=n_0+Mu\) with \(Y\asymp U^\alpha/M=U^{\alpha-o(1)}\) consecutive integer choices of \(u\). The three indicated prime valuations are exactly one and each indicated prime is smaller than \(U\). All three integers are consequently composite and excluded from every proper perfect power. The prime \(p\) divides neither successor since \(p\nmid2D\).

## A simultaneous finite sieve

For primes \(\ell\le B'\) with \(\ell\nmid M\), exclude each \(u\bmod\ell\) for which one of \(n,n+D,n+2D\) is divisible by \(\ell\). Let \(\rho_\ell\) be the number of excluded residues and \(a_\ell=\rho_\ell/\ell\). The linear coefficient \(M\) is invertible. There is one excluded residue when \(\ell\mid D\), including \(3,5\), and at most three otherwise. In particular \(a_\ell\le3/7\) for \(\ell\ge7\) and \(a_\ell\le1/3\) at the remaining sieved primes. The primes \(2,p\) were handled by the initial congruences, and \(r_1,r_2>B'\).

Write \(S=\sum a_\ell\). The Euler product at \(s=1+1/\log B'\) gives \(\sum_{\ell\le B'}1/\ell\le e\log\zeta(s)\le e\log(1+\log B')\), with the sum over primes. Thus \(S=O(1+\log\log B')\) and the independent survival probability \(V=\prod_\ell(1-a_\ell)\) is at least \(e^{-2S}\gg(\log B')^{-C}\) for an absolute \(C\). Take the first odd integer \(H\) above a sufficiently large fixed multiple of \(1+\log\log B'\). The independent Bonferroni lower sum through \(H\) differs from \(V\) by at most \(S^{H+1}/(H+1)!\le V/2\). For instance choose the multiple so \(H\ge20(S+1)\) and apply the factorial bound.

On an intersection indexed by a set \(T\) of sieved primes, the CRT gives exactly \(\prod_{\ell\in T}\rho_\ell\) excluded-pattern residue classes modulo \(\prod_{\ell\in T}\ell\). Their count is \(Y\prod_{\ell\in T}a_\ell+O(\prod_{\ell\in T}\rho_\ell)\). The total endpoint error in the lower sum is \(O((4B'+1)^{H+1})=U^{o(1)}\), since \(\log B'=O(\sqrt{\log U})\). Thus at least \(YV/2-U^{o(1)}=U^{\alpha-o(1)}\) choices survive. This counts actual integers and uses no independence assumption about divisibility along the progression. [Related finite stencil sieve](a-signed-complement-test-for-periodic-cusp-window-choices.md#many-inputs-surviving-trial-division-and-perfect-power-tests)

Every prime factor of \(n+D\) exceeds \(B'\), and no member has a prime factor at most \(B\). The three positions occupy distinct residues \(0,D,2D\bmod p\). Positions of the same type increase strictly with the start. Hence triples from different surviving starts are disjoint, including when \(D\) exceeds \(M\).

## Size of the difference

The divisors \(n\) and \(n/p\) give \(\sigma_1(n)\ge n+n/p\), and \(\sigma_1(n+2D)\ge n+2D\). For \(s=n+D\), the product formula gives
\[
 \frac{\sigma_1(s)}s\le\prod_{\ell\mid s,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}
 \le (1-1/B')^{-\log_2(2U)}
 =1+O(\log U/B').
\]
Therefore \(\Delta_D^2\sigma_1(n)\ge U/(4B)-O(U\log U/B^3)\ge U/(8B)\) for sufficiently large \(U\). The exact valuations and the absence of other small primes enforce this magnitude independently of the remaining factorizations.

## Consequence for the fixed-period Gaussian reading

Use one native Fourier band \(U<N\le2U\) with \(q=2^m\), \(U\asymp q/m\), and \(2U\le q/(64m)\). In the periodic Gaussian-window model, the selected denominators divide \(P\) and are at most \(\sqrt q/(512m)\). Their selection, their weights of modulus at most one, and the coefficients of any affine calibration depend only on the input residue modulo \(P\). The normalized full reading differs from \(\sigma_1(N)\) by \(o(1)\). On each residue class the windowed reading, including its affine calibration, differs by \(O(q^{-11})\) from a smooth function \(F\) with \(\sup|F''|\ll m^{3/2}/q\). [Periodic Gaussian curvature and normalization](a-signed-complement-test-for-periodic-cusp-window-choices.md#curvature-with-fixed-residue-data)

All three positions have the same residue modulo \(P\). The windowed second difference is \(O(D^2m^{3/2}/q)+o(1)=o(1)\) since \(P\le U^{1/3}\). The sum of the absolute stencil coefficients is four. On at least one site in each disjoint triple the absolute discrepancy between the full and windowed normalized readings is consequently at least \(U/(40B)\) for sufficiently large bands. One may take \(B=\exp(\sqrt{\log q})\) on these native bands since it lies in the stated range. This error scale \(U^{1-o(1)}\) exceeds every tolerance \(\exp(O((\log U)^{1/4}(\log\log U)^{3/4}))\). The count establishes existence within the specified periodic model. It does not price the search for a verified triple at that tolerance or extend the curvature estimate to choices based on the entire input.
