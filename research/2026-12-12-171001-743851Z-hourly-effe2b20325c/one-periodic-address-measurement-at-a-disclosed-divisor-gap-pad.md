# One periodic address measurement at a disclosed divisor-gap pad

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6, \(p\) its least prime, \(q=n/p\) and \(s=(p-1)/2\). Use a public prime \(C>n\). In the common-rank divisor gaps on \(nC,3nC\), condition on the full residue \(r=0\). The native address \(v\) then has law
\[
 v=[-2p^{-1}W]_C,\qquad W=I-J,\quad
 I\sim{\rm Unif}\{0,\dots,s-2\},\quad
 J\sim{\rm Unif}\{0,\dots,s-1\},
\]
independently. For **any signed binary integer \(a\)**, chosen even after seeing \(C\), report the bin of \([av]_C/C\) in a supplied canonical interval partition. All intervals are half-open. There is an expected polynomial-bit algorithm returning either a verified proper factor of \(n\) or the label of an exact native inverse-CDF draw on its original ticket. On a semiprime it always returns the label, with the same expected bound. The input length includes the written boundaries and the binary length of \(C,a,n\). A two-bin partition can have order \(C\) transitions in the original address. [Common-rank law and the random-pad address sampler](https://github.com/sashakolpakov/wimmelbilder/blob/cb02e7807fdff80fd52364efd52998173b77bb43/research/2026-12-12-165035-739618Z-hourly-b8230773552c/address-bins-and-common-rank-row-reports-on-a-random-prime-pad.md).

## Before a resonance

Reduce \(a\) modulo \(C\) if desired. At \(C\mid a\) the output is the bin of zero. Otherwise put \(x=[-2a p^{-1}]_C/C\), so the reported angle is \(xW\bmod1\). For \(h\ge1\), write \(hx=k_h+y_h/p\) with \(k_h\) integral and \(|y_h|\le p/2\). Thus \(y_h=-2ha/C-z_h\) for an integer \(z_h\) satisfying \(p\mid 2ha+Cz_h\). The geometric sums for \(I,J\) bound the modulus of the \(h\)-th Fourier coefficient by \(\min(1,4/|y_h|^2)\), interpreting the value at zero as one.

At dyadic height \(H\), test native divisors in increasing order up to \(\min(H,\lfloor\sqrt n\rfloor)\), then test
\[
 \gcd(n,2ha+Cz),\qquad 1\le h\le H,\quad
     |2ha/C+z|\le H/h.                                      \tag{1}
\]
Read each individual gcd if necessary. There are \(O(H(1+\log H))\) tests. A cleared height means every result was one and \(p>H\).

At a cleared height the native measure differs from uniform on every circular interval by at most \(256L/H\), where \(L=1+\operatorname{bitlen}(n)\). Indeed the Erdős–Turán inequality uses the first \(H\) weighted coefficients with weights \(1/h\), plus \(O(1/H)\). One may use the explicit constants \(6/(H+1)\) and \(4/\pi\) multiplying the sum. For each sign of \(y_h\) group \((h,|y_h|)\) in dyadic rectangles \([D,2D)\times[E,2E)\). Clearance excludes \(|y_h|\le1\) for \(h\le H\). An occupied box has \(4DE>H\). Bisect dyadic sides until each subbox has area at most \(H\), with each side at least one. Two graph points in a subbox have nonzero horizontal difference \(h'\le H\). Their vertical difference is \(-2a h'/C-z'\) up to sign, with \(p\mid 2a h'+Cz'\); its product with \(h'\) is at most \(H\), which (1) excludes. Hence each subbox contains at most one point. There are at most \(\max(1,DE/H)\) subboxes, and the weighted box contribution is at most \(16/(HE)\). Summation over signs and dyadic boxes proves the claim. [Erdős–Turán interval inequality, explicit form](https://www.sciencedirect.com/science/article/pii/S0022247X24004256).

Retain a single uniform ticket. If it is farther than \(256L/H\) from all internal uniform bin boundaries at clearance, return its uniform-reference label. Otherwise continue. With \(K\) boundaries, reaching any fixed height \(H>1\) has probability \(O(KL/H)\) before the first failed test. The sum of expected first-stage expenses is polynomial. A trial hit identifies \(p\) exactly. A proper gcd exits with its verified divisor or, under the semiprime promise, gives \(p\) by comparison with its cofactor.

## The common resonance

If the first nontrivial gcd is \(n\), call the height \(H_0\) and retain its pair \((h,z)\). Now \(p>H_0\), \(y=-2ha/C-z\) and \(h+|y|\le 2H_0\). Regardless of whether \(y\) is the centered vertical representative, we have
\[
 hx=k+y/p,\qquad k\in\mathbb Z,\qquad pk\equiv z\pmod h.
\]
Indeed \(pCx=-2a+C b\) with \(b\) integral and \(pk=hb+z\). Since \(p>h\), \(g=\gcd(k,h)=\gcd(z,h)\) is public. A new reference law, entirely known from this first pair, is
\[
 V_0=\left\{R+\frac yh (U_1-U_2)\right\},                    \tag{2}
\]
where \(R\) is uniform on the subgroup of \(h/g\) points and \(U_1,U_2\) are independent uniform reals on \([0,1/2]\), independent of \(R\).

The CDFs of the true and reference angles differ by at most \(512H_0/p\) at every boundary. For details, the residues of \(I,J\) modulo \(h\) have joint total variation distance at most \(10h/p\) from two independent uniform residues (truncate the bound at one). Conditional on any occupied residue, couple its scaled integer \(I/p\) or \(J/p\) to a uniform on \([0,1/2]\) using the same quantile. The initial point and the final omitted segment cost at most \((h+2)/p\) each, and consecutive points are spaced \(h/p\) apart. In particular each distance is at most \(5h/p\); this also handles a singleton. The continuous difference has density at most two. Thus conditional interval probabilities for \(W/p\) differ from the continuous triangular ones by at most \(80h/p\), including endpoint atoms. A test of \(xW=kW/h+(y/h)(W/p)\) pulls back at each residue pair to at most \(2+|y|/h\) intervals inside \([-1/2,1/2]\). For \(y=0\) use only the subgroup. Replacing the residues by uniform ones makes the subgroup coordinate exactly uniform, proving the bound. The estimate holds for arbitrarily small nonzero \(y\). CDFs of (2) cost \(O(h+|y|)\) rational evaluations per cutoff by summing subgroup points and the preimages under the linear map, using the piecewise-quadratic triangular CDF. For \(y=0\) use the discrete subgroup with the declared endpoint convention.

Begin increasing a certified bound \(M\ge H_0\) on the least prime in dyadic stages. On a miss, \(p>M\); return the reference label if the original ticket is farther than \(512H_0/M\) from every reference cumulative boundary. To find the least prime through \(M\) or certify a miss costs \(O(\sqrt M\,\operatorname{polylog} n)\) bits of work for \(M\le2\sqrt n\). For example take \(b=\lceil\sqrt M\rceil\), form \(\prod_{i=1}^b(X+i)\) over \(\mathbb Z/n\mathbb Z\), and evaluate at \(0,b,2b,\ldots\) through the full blocks by monic product and remainder trees with fast polynomial multiplication. Scan block gcds in order, then the first hit block and the final incomplete block with ascending trial division. The first hit integer is the least prime factor, including on prime powers. This is the Pollard–Strassen bounded search. [Costa and Harvey, introduction and deterministic product algorithm](https://www.ams.org/mcom/2014-83-285/S0025-5718-2013-02707-X/S0025-5718-2013-02707-X.pdf).

The input determines the first failing height and resonance independently of the ticket. When the common resonance occurs at \(H_0\), its reference evaluation is paid by the \(O(KL/H_0)\) entrance probability. The **same** ticket can reach a later \(M\) only in the intersection of that entrance event and the previous reference collar. Its probability is at most
\[
 O\bigl(K\min\{L/H_0,\ H_0/M\}\bigr).
\]
Summing \(\sqrt M\) times this bound below and above \(H_0^2\) gives polynomial bit cost. If \(p\) is reached, the last bounded search obeys the same invoice. Actual CDFs given \(p\) must now be computed in polynomial bit time; enumerating all \(p\) offsets would lose the conclusion.

For a boundary integer \(b\) and \(d=[-2a p^{-1}]_C\), the count for \([dW]_C<b\) uses the difference of floors \(\lfloor dW/C\rfloor-\lfloor(dW-b)/C\rfloor\). The mass numerator is its sum against the weights \(s+W\) on \(1-s\le W<0\) and \(s-1-W\) on \(0\le W\le s-2\). The necessary ordinary and linearly weighted floor sums take polynomial time by Euclidean reciprocity. For clarity, after Euclidean quotient removal consider \(f_i=\lfloor(ai+b)/m\rfloor\), \(0\le i<N,\ 0\le a,b<m\). Write \(t=f_{N-1}\); for \(j=1,\ldots,t\), the count of \(f_i\ge j\) is \(N-u_{j-1}\) with \(u_{j-1}=\lceil(jm-b)/a\rceil\). Summing these counts, the sums of indices from \(u_{j-1}\) through \(N-1\), and \((2j-1)(N-u_{j-1})\), gives \(\sum f_i,\sum i f_i,\sum f_i^2\) from the same three moments of \(u\), with smaller denominator \(a\). When \(a=0\) or \(t=0\) the reduced sums vanish. Round a rational interval endpoint by ceiling on the \(C\)-grid. Compare all exact CDF values with the original ticket. A starting ticket enclosure of width at most \(1/(64n(K+1))\) adds \(O(1/n)\) to the stage probabilities; exact rational endpoint comparisons have geometric refinement tails. This completes both contracts.

## A genuine sampler with a fresh pad

For all these native composites the label alone can be sampled if a frequency \(a\) coprime to \(n\) is committed *before* a fresh uniform prime \(C\in[B,2B]\), with \(B=n^3\), \(|a|\le B^2/n\). Here any address residue \(r\) may be prescribed after seeing \(C\). Multiplying the projected step distribution by the corresponding circle translation changes only the phases of its Fourier coefficients. At the first failed test in (1), find \(p\) by ascending trial division and finish the true inverse CDF as above, inserting the additive shift \(a p^{-1}r\bmod C\).

At \(H<p\) partition the ambient interval of candidate pads into blocks of \(\ell\) consecutive integers for each native prime \(\ell\). Within a block the center \(-2ha/C\) varies by at most \(2h|a|\ell/B^2\). At most \(1+2H/h+2h|a|\ell/B^2\) integers \(z\) can qualify for this \(h\). Since \(\ell\nmid 2ha\), each eligible \(z\) selects at most one pad residue in the block. After summing \(h\), the ambient density is \(O(H(1+\log H)/\ell+H^2|a|/B^2)\); the latter term is at most \(H/p\) since \(Hp\le n\). Conditioning on a prime costs \(O(\log B)\), by the prime number theorem in a dyadic interval. Summing over native bases and multiplying by the pad-uniform ticket entrance bound pays even the \(O(p)\)-times-polynomial repair. The case \(C\mid a\) is public. A longer prime interval can accommodate any prespecified binary frequency, with its bit length charged. This version also permits the previous bank of written unit-row labels on the same draw: their public common-angle comparison has boundary probability \(O(K/\sqrt n)\); on repair, order the true offsets by the projected address, breaking ties by native address, and retain both tickets as in the earlier construction.

For one such committed frequency the true joint law and the public Haar-address and common-angle reference (using the constant zero address label in the publicly recognizable case \(C\mid a\)) have total variation distance \(O(K\,\operatorname{polylog}(n)/\sqrt p)\) after averaging the disclosed prime: take \(H\) dyadic of order \(\sqrt p\) and combine the failed-certificate probability with the interval discrepancy and the bank collar. This comparison extends by telescoping to successive fresh pads and ranks when the next frequency may use the previous history. Requests for several hard frequencies of a single unknown address have different dependence.

## Executable controls

The fixed-pad implementation uses a composite-ring polynomial product and multipoint evaluation to find the least native factor through each bound used after the switch. Its finite suite verified 4,411 bounded searches against ascending trial division, 336 CDF values against direct triangular enumeration, 393 exact small ticket labels and 153 verified proper-factor exits. It checked 174 common subgroup identities and additionally ran eight common-reference clearances at 40 and 239 bits, including drift of order \(n/C\), with exact factor-assisted CDF grading. None of those eight executions opened the factorization repair. The finite comparator uses rational subgroup and triangle probabilities, including zero drift at an atom.

A separate registered implementation of the committed-frequency result checked 72 small calls and 9,009 complete-block incidence bounds. At a 40-bit native input a high-frequency call used the gcd repair after 157,103 tested pairs. At a 239-bit input the committed frequency was \(n^5-1\); its hard address bin and all bank labels cleared publicly after 14,414,770 candidate pairs and matched the independent native-factor grader on both tickets. The finite harness imposes explicit work caps; both larger operations finished within them. These are single-frequency measurements at a common address within each draw. The known native factors enter only the forward grading or an explicitly paid native repair.
