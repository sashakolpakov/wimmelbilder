# Factored resonances with an input-dependent even modulus

The common-modulus restriction matters for smooth resonant denominators. By choosing an even modulus from the input, one can make an entire resonant integer factored and acquire a large positive-real hard subset on every remaining sufficiently large input. This is a partial signed sum, not the complete native coefficient or a visibility theorem. The construction combines the smooth divisor bin in [the composite-row construction](../rough-denominators-and-aligned-composite-cusp-rows.md) with [the joint divisor dynamic program](../joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md). It does not contradict the [common-modulus coverage census](coverage-of-smooth-resonant-cusp-denominators.md).

Let \(N\) be an odd positive integer and \(L=\lceil\log_2(2N)\rceil\). The construction below applies for all sufficiently large \(L\). All its size and population tests are exact; their finitely many exceptions can be handled by trial division. No factoring assumption on the new modulus is made. Write \(e(z)=\exp(2\pi i z)\). Work here means deterministic bit work polynomial in \(L\).

## A completely factored resonance and an exact score family

Set \(C=1000\) and \(R=\sqrt{N/(C^2L)}\). Put \(r=\lceil12\log_2L\rceil\), and let \(P_0\) be the product of the first \(r\) primes at least five. Bertrand's bound gives \(p_r<2^{r+2}\); a sieve therefore finds these primes in polynomial work, and
\[
 \log_2P_0\le r^2+3r=O((\log L)^2).
\]
List the \(2^r\le2L^{12}\) divisors of this small known product. One dyadic bin \([Y,2Y)\) contains at least
\[
 K_0\ge\frac{2^r}{1+\lceil\log_2P_0\rceil}.
\]
Choose the largest integer \(e\ge0\) with \(2Y3^e\le R\). For all sufficiently large inputs it exists, is positive, and
\[
 R/6<3^e d\le R\quad(d\mid P_0,\ Y\le d<2Y).
 \tag{1}
\]
Comparisons use \(R^2\), which is rational. Put \(M_0=3^eP_0\). The bound on \(P_0\) gives \(M_0=N^{1/2+o(1)}\le N\). Choose the smallest \(g\ge0\) for which
\[
 128NL\le M=3^gM_0<384NL,
 \qquad q=2(N+M),\qquad m=\lceil\log_2q\rceil.
 \tag{2}
\]
Every prime power in \(M\) is known. If a known prime factor of \(M\) divides \(N\), it gives a proper factor for the sufficiently large inputs under consideration. This check also handles the case \(\gcd(M,N)=N\); one tests the known primes individually. Otherwise
\[
 \gcd(M,N)=\gcd(M,q/2)=1,
 \qquad 2N-q=-2M.
 \tag{3}
\]
Thus the *whole* resonant integer has a supplied factorization. Equations (2) imply
\[
 256NL\le q<770NL,\qquad L\le m\le2L,
 \qquad N\le q/(64m)
 \tag{4}
\]
for all sufficiently large \(L\).

The family used by the dynamic program must be an exact score family, not an unstated real interval. Let \(H=\operatorname{bitlen}(M)\le2L\), and set
\[
 w_p=\lfloor8H\log_2p\rfloor=\operatorname{bitlen}(p^{8H})-1,
 \qquad s(c)=\sum_{p^a\parallel c}aw_p.
\]
Prescribe the exponent of \(3\) in \(c\) to be exactly \(e\), and allow exponents zero or one at the primes of \(P_0\). Among the scaled divisors in (1), choose a most populated score \(s_*\). Define \(\mathcal C\) to contain **all** allowed divisors of \(M\) with this score, including any outside the original dyadic bin. The usual score bounds are
\[
 2^{s(c)/(8H)}\le c\le2^{s(c)/(8H)+1/8}.
 \tag{5}
\]
Consequently equal-score divisors differ by at most \(2^{1/8}\), so
\[
 \mathcal C\subset[R/7,2R],\qquad
 K=|\mathcal C|\ge K_0/(8H^2+1)\ge L^4
 \tag{6}
\]
for all sufficiently large \(L\). Every member is odd, composite, and coprime to \(N\). There are at most \(2^r\) allowed divisors, so the exact population comparison and choice of \(s_*\) cost polynomial work. Computing the subsequent row sum uses the joint dynamic program, not a scan of native addresses. All finite qualifications above follow from \(\log P_0=O((\log L)^2)=o(L)\); in particular the required comparisons and population inequalities hold beyond an effective absolute threshold.

## The even-modulus native identity

Put
\[
 V=2\pi m/\log2,\quad t=2\pi V/q,\quad
 A(\tau)=\sum_{n\ge1}\sigma_1(n)e^{2\pi i n\tau}.
\]
For **every even integer** \(q>2N\), finite odd-grid orthogonality gives
\[
 \mathcal H_{q,V}(N):=
 \frac{2e^{tN}}q\sum_{\substack{1\le a<q\\a\ \mathrm{odd}}}
 e(-Na/q)A((a+iV)/q)
 =\sum_{j\ge0}(-1)^j\sigma_1(N+jq/2)e^{-\pi Vj}.
 \tag{7}
\]
Indeed the inner normalized character sum is zero unless \(n-N=jq/2\), when it is \((-1)^j\); \(q>2N\) excludes negative indices \(j\). Absolute convergence justifies the interchange. No unit restriction and no factorization of \(q\) occur. If \(a_0=e^{-\pi V}\), then \(\sigma_1(n)\le n^2\) gives
\[
 |\mathcal H_{q,V}(N)-\sigma_1(N)|
 \le q^2\sum_{j\ge1}j^2a_0^j\le2q^2a_0<2^{-20L}.
 \tag{8}
\]
Here \(a_0\le2^{-40m}\), \(q\le2^m\), and \(m\ge L\). The identity alone does not acquire the complete left side.

## An acquired disjoint hard subset

For each \(c\in\mathcal C\) and reduced \(h\bmod c\), put
\[
 u=\{(q/2)h/c\},\quad z=1-2u,
 \quad a=qh/c+z=2\lfloor(q/2)h/c\rfloor+1.
\]
Retain \(0<u\le1/8\), so \(3/4\le z<1\) and \(1\le a<q\) is odd. The map \(h\mapsto(q/2)h\pmod c\) is a permutation of the units by (3), and
\[
 e(-Na/q)=e(-u)e(-Nz/q).
 \tag{9}
\]
Let \(\mathcal P(N)\) be the sum of the corresponding terms of (7), with every coefficient equal to one.

The joint divisor source extends to this even \(q\) without a new arithmetic oracle. Its only use of the dyadic assumption, besides the size bound \(q\le2^m\), was the unit permutation just checked. The modular expression remains
\[
 B_c(z)=\frac1{24}\left(1-\frac{6iq}{\pi(z+iV)}
                  -\frac{q^2}{c^2(z+iV)^2}\right).
 \tag{10}
\]
Taking its resonance \(j=1\), panel count \(T=8\), panel \(l=0\), supplied integer \(S=M\), permitted exponents and exact score \(s_*\) gives the requested elementary sum. After writing \(w=8u\), the two analytic weights are common to every denominator, with the second multiplied by \(c^{-2}\). Their degree-\(O(m+H+b)\) Taylor approximants are summed by the exact score/residue dynamic program and Faulhaber moments. The common rational denominator divides \(M^{n+2}\) at Taylor degree \(n\), so signed cancellation has polynomial bit cost. The table has \(O(H^2T)\) states per moment. Neither \(q\) addresses nor the squarefree subproducts in a Möbius expansion are enumerated. The same argument prices any of the other seven panels or their written unions.

For \(0\le b\le10L\), (4) and (6) imply
\[
 c^2\le\frac{4N}{C^2L}
 \le\frac{q/m}{340(b+m+4)}.
 \tag{11}
\]
The transformed height satisfies
\[
 Y_c=\frac{qV}{c^2(z^2+V^2)}
 \ge\frac{q/m}{17c^2}\ge20(b+m+4).
\]
The full modular remainder at one address is at most \(2q^2e^{-2\pi Y_c}\). Counting at most \(q\) addresses with multiplicity, and using \(e^{tN}\le e^{\pi/2}\), proves total normalized error below \(2^{-b-2}\). Reserving two more bits for the elementary sum therefore acquires \(\mathcal P(N)\) to absolute error \(2^{-b}\) in polynomial work. In particular \(b=10L\) is allowed. For larger requested precision the displayed dropping rule must be repriced; no unrestricted-precision assertion for this fixed family is made.

These really are distinct native addresses. Distinct reduced centers differ modulo \(q\) by at least \(q/(cc')>2\) under (11), whereas every retained address is within one unit of its center. Within a denominator there is one address per retained numerator. Thus \(\mathcal P(N)\) is an actual subset of (7), not an overlapped row sum.

## Its positive-real size and the remaining signed complement

Inclusion-exclusion counts the retained numerators as
\[
 \frac{\varphi(c)}8+O(2^{r+1})
 \ge\frac{c}{16(r+2)}
 \tag{12}
\]
for all sufficiently large inputs, since \(\varphi(c)/c\ge1/(r+2)\), \(c\ge R/7\), and \(2^r\) is polynomial in \(L\). Put \(B_*=q^2/(24c^2V^2)>0\). The double-pole term in \(B_c/B_*\) differs from one by at most \(3/V\). The simple-pole and constant ratios are at most \(6c^2V/(\pi q)\) and \(c^2V^2/q^2\), respectively. Both are small under (4) and (6). The phase in (9) has absolute argument at most \(\pi/4+2\pi N/q\). These estimates give real part at least \(B_*/2\) for the phased elementary value. The full transformed remainder divided by \(B_*\) is at most \(24\sum_{n\ge1}n^2e^{-2\pi nY_c}<1/100\). Thus each full phased value has real part at least \(B_*/3\).

The real part of each normalized row is consequently at least
\[
 \frac{q}{576cV^2(r+2)}
 \gg\frac{\sqrt N}{\sqrt L\log(L+1)}.
\]
Summing (6) yields the certified acquired quantity
\[
 \operatorname{Re}\mathcal P(N)
 \gg\frac{\sqrt N\,L^{7/2}}{\log(L+1)}.
 \tag{13}
\]
This holds for every remaining sufficiently large odd input, including primes. It is not a useful-visibility claim: the native summands are signed, and on unbalanced composites (13) need not match the proper-divisor excess. The complementary addresses can cancel substantial parts of this positive subset. The other panels of the same denominator family are priced, but their analytically weighted sum is not an exact unweighted Ramanujan value. Controlling the full complement, or deriving a factor from the acquired subset, remains a separate operation. The fixed-common-modulus census remains valid: here the modulus itself changes with \(N\).
