# Narrow prime progressions with independently signed elliptic roots

Fix an upper bound \(r\) on the number of distinct prime divisors of an odd integer \(N\). As in the norm-two elliptic source, first remove prime divisors below 53, which can also be returned as verified factors. Work on a residual \(N>1\) satisfying these guards. Let \(T\ge N\) be any supplied integer written in binary, and put
\[
 L_T=\lceil\log_2(2T)\rceil,\qquad H=L_T^{72}.
\]
For every sufficiently large \(T\) depending only on \(r\), an algorithm of expected polynomial bit cost in \(\log T+\log N\) draws exactly uniformly from the triples
\[
  T/2<b-h<b<b+h\le T,\qquad 1\le h\le H,
\]
for which the three entries are primes congruent to \(3\bmod8\), are coprime to \(N\), and \((b-h)/b,(b+h)/b\) are both unit squares modulo \(N\). It gives the complete prime factorization of \(h\) and a single signed point on a disclosed elliptic curve. Conditional on the triple and the public elliptic record, the sampler retains independently uniform square roots of the two ratios. In particular \(T=N\) gives primes of full input size with a polylogarithmic factored gap, with no balance assumption. Below we also give an injective continued-fraction readout at \(T\asymp N/(\log N)^{72}\) and an expected-polynomial procedure for repeating a gap drawn by the sampler.

## The row and its conditional signs

Write \(R=\mathbb Z/N\mathbb Z\), \(G=(R^\times)^2\) and \(\mathcal S=\{u\in G:2-u\in G\}\). Draw two independent Haar points \((x,y),(x',z)\) on \(X^2+Y^2=2\) and require \(x,y,x',z,x'^2-x^2\) to be units. To get each point take \(x+iy=(1+i)w/\bar w\) for \(w\) drawn uniformly among units of \(R[i]\). Put \(c=x'/x\) and disclose \(c\) and
\[
 P=(U,V)=(c^2x^2,c^2xyz),\qquad V^2=U(U-2)(U-2c^2).
\]
The address \(u=x^2\) is exactly uniform on \(\mathcal S\). Every allowed squared address has the same number of first points. The guard excludes four second-circle points modulo each native prime in addition to the axes, independently of which first point was chosen. All higher-digit lifts have constant multiplicity. Conditional on \(c,P\), the signs of \(x,y\) are independent at every prime power, and their product determines the sign of \(z\). The circle draws, unit guards, and restarts cost polynomial expected bit work. These facts, including the applicability at repeated prime powers, are proved in the preceding norm-two source. [Norm-two elliptic source and conditional sign proof](https://github.com/sashakolpakov/wimmelbilder/blob/5fe9d8930ac60f84e372b447541e9e9ecc45e89c/research/2026-12-12-015329-437524Z-hourly-6ea307bf1666/two-independent-square-roots-from-three-primes-in-arithmetic-progression.md)

## Counting narrow progressions uniformly in the arithmetic input

Partition the unit primes in \((T/2,T]\) congruent to \(3\bmod8\) by their Legendre symbols at the primes dividing \(N\). Two primes have the same profile precisely when their ratio is a native square, by Hensel lifting and CRT. The prime number theorem in the fixed progression gives this pool positive relative density among all primes up to \(T\). Deleting at most \(r\) native primes preserves this bound for \(T\) sufficiently large, uniformly in \(N\). One of at most \(2^r\) profiles thus contains at least \(2\delta_r\pi(T)\) primes for some \(\delta_r>0\).

Tao and Ziegler's Theorem 5 gives a progression of length three with positive step below a power of the natural logarithm of \(T\) in any subset of relative prime density at least \(\delta_r\). For ordinary length-\(k\) progressions the paragraph after the theorem explicitly states that exponent \(3k2^k\) suffices, independently of the density. Section 7 explains the independence. Its Remark 6 omits the finer exponent accounting. At \(k=3\) the stated exponent is 72. Since \(H\ge(\log T)^{72}\), the step lies in \([1,H]\). The sufficiently-large threshold may depend on \(\delta_r\). [Tao and Ziegler, *Narrow progressions in the primes*, Theorem 5 and Section 7](https://arxiv.org/pdf/1409.1327)

In the densest profile repeatedly remove all three vertices of one such progression while the remaining size is at least \(\delta_r\pi(T)\). This yields \(\gg_r T/\log T\) vertex-disjoint eligible triples, uniformly in \(N\) and \(T\) as above. This is a counting argument. The sampler computes neither the profile nor the disjoint family. Denote the total number of eligible triples by \(D\).

## An exact ticket for a full-size or larger interval

Given the row address, let \(w=[1-u]_N\in[0,N)\), \(g=\gcd(w,N)\), \(M=N/g\). A possible middle prime and gap must satisfy \(wb\equiv h\pmod N\). Draw a uniform integer \(t\in\{0,\ldots,H-1\}\). Reject if \(t\ge g\lfloor H/g\rfloor\), in particular whenever \(g>H\). Otherwise set
\[
  h=g(1+\lfloor t/g\rfloor),\qquad j=t\bmod g,\qquad
  b_0=\big[(h/g)(w/g)^{-1}\big]_M,\qquad B=b_0+jM .
\]
For \(M=1\) put \(b_0=0\), so the rule also works for \(w=0\). If \(M>1\), the displayed inverse exists. For each positive multiple \(h\le H\) of \(g\), the \(g\) choices of \(j\) give each solution \(B\bmod N\) exactly once, in its representative range \([0,N)\). All these \((h,B)\) are therefore equally likely, at mass exactly \(1/H\) each before the rejection.

Independently choose \(k\) uniform in \([0,Q)\cap\mathbb Z\) for \(Q=\lceil T/N\rceil\), and set \(b=B+kN\). Accept precisely when \(b-h,b,b+h\) are primes in the stated interval, all \(3\bmod8\) and coprime to \(N\). For every eligible triple the address necessarily equals \(u=(b-h)/b\), and its reduced middle residue is nonzero. There is a unique valid \(t\) and \(k\) at this address. Conversely every accepted triple satisfies both ratio requirements because \(x^2=u\), \(y^2=2-u\). In the possible boundary case \(T=QN\) an integer \(b=T\) is already excluded by \(b+h\le T\). Thus each eligible triple has probability per guarded-row proposal exactly \(1/(|\mathcal S|HQ)\), even when several different triples occur at the same address.

As \(Q\le2T/N\) and \(|\mathcal S|\le N\), the success probability is
\[
 \frac{D}{|\mathcal S|HQ}\gg_r \frac{1}{H\log T}.
\]
Each proposal uses modular arithmetic, uniform integer draws and primality testing on \(O(\log T+\log N)\)-bit numbers. In particular it examines one ticket even if \(g\), \(Q\), or the number of legal lifts is large. On success trial division factors the positive \(h\le H\) in at most \(O(\sqrt H)\) candidates, polynomial in \(\log T\). All gates depend on \(u\) and the fresh tickets, preserving the conditional root signs even if those tickets are disclosed. The result concerns roots of the two prime ratios. Their quotient gives the dependent root of \((b-h)/(b+h)\).

## Unique readout below the full input scale

Alternatively let \(L=\lceil\log_2(2N)\rceil\), \(H=L^{72}\), \(T=\lfloor N/(8H)\rfloor\). For all sufficiently large \(N\) we have \(T/2>H\), and the same counting argument works because \(H\ge(\log T)^{72}\). If two eligible triples give an identical \(w\), then \(N\mid hb'-h'b\) and \(|hb'-h'b|\le 2HT<N\). The fractions \(h/b,h'/b'\) are reduced since \(b,b'\) are primes exceeding \(H\). Thus \(b=b',h=h'\).

For a legal middle prime set \(m=(wb-h)/N\). The fraction \(m/b\) is reduced because \(b\mid m\) would force \(b\mid h\). Also
\[
 \left|\frac{w}{N}-\frac{m}{b}\right|=\frac{h}{Nb}<\frac1{2b^2}.
\]
The elementary continued-fraction approximation criterion makes \(m/b\) a convergent of \(w/N\). Enumerate the \(O(\log N)\) ordinary convergents, compute \(h=wb-mN\), and apply the defining tests. A valid fraction has \(b>1\), and it cannot equal the last convergent because \(h>0\). On \(w=0\) there is no valid address at this height. This reader imposes no unit condition on \(w\). An alternative is to enumerate \(h\) in multiples of \(g\) through \(H\). Since \(M=N/g>T\) whenever \(g\le H\), at most one middle integer per gap can lie in the box. The accepted probability per guarded row is \(D/|\mathcal S|\gg_r T/(N\log T)\gg_r1/(H\log N)\). Here the reconstruction is deterministic given the row, and the output remains uniform.

## Reusing a sampled factored gap

For either height regime, let \(D_h\) be the number of eligible triples with gap \(h\), and \(J=\#\{h:D_h>0\}\le H\). First draw an accepted triple by the appropriate sampler. Retain its public gap, then accept fresh independently generated triples precisely when their gap matches it. At fixed \(h\), the next output is uniform on the \(D_h\) compatible triples with its own independent protected signs. Given that the initial gap has law \(D_h/D\), the expected number of fresh accepted proposals needed per such repeat, averaged over that initial draw, is exactly \(J\). In units of raw row trials the expectation is \(J\) divided by the basic success probability. For \(m\) repeats the corresponding expectation is \(mJ\) accepted proposals. This is an averaged runtime for a sampled gap. An adversarially specified gap may have a smaller or empty class. The probability that the first repeat exactly reproduces the initial numerical triple is \(J/D\ll_r H\log T/T\). Equality of the gaps by itself gives no additional independent root on a closed triangle.

## Finite reconstruction checks

At \(N=10007\cdot10009\), a test cap \(H=96\), and \(T=\lfloor N/(8H)\rfloor=130416\), exhaustive eligibility gave eleven triples. The continued-fraction and linear-congruence readers recovered all eleven at distinct addresses. At \(N=53^2\cdot100003\), \(H=1536\), \(T=22860\), both readers recovered all 86 triples, including three with nonunit \(w\). One example is \((11467,12739,14011)\), with \(h=1272\) and \(\gcd(w,N)=53\). These smaller numerical caps exercise the reconstruction and are independent of the asymptotic exponent in the density theorem.
