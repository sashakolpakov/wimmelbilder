# Many centered Poisson marks with a supplied prime count

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and suppose the single integer \(h=\omega(n)\) is supplied. No prime bases or exponents are supplied. Fix a constant \(\Lambda\), let \(0\le\lambda\le\Lambda\) be rational, and write \(j\ge1\) coordinate marks explicitly. The output is \((w,w+d_1,\ldots,w+d_j)\bmod n\), with density relative to uniform coordinates proportional to
\[
 \prod_{i=1}^j f_i(d_i)\;
 \prod_{p\mid n}\left(1+\lambda\,
       \mathbf1_{p\mid d_1,\ldots,d_j}\mathbf1_{w\ne1\bmod p}\right),
 \qquad
 f_i(d)=\left(\frac{(1-r_i)^2}
 {(1-r_i)^2+4r_i\sin^2(\pi d/n)}\right)^{m_i}.
 \tag{1}
\]
Here \(0\le r_i<1\) is rational and \(m_i\ge1\) is binary. Thus \(f_i(0)=1\); these are centered Poisson marks divided by their values at zero. There is an **exact sampler for the entire observed vector** with expected bit cost polynomial in the total written input length and in the numerical number \(j\), with constants depending only on \(\Lambda\). It works at every positive width, for binary mark powers, and for all prime powers in \(n\).

For the shared-coordinate projection experiment with menu \(k=1\), one local word fiber has relative multiplicity two precisely when all outputs agree outside the residue \(1\). Conditioning \(b\) independent records on equality of their output vectors gives (1) with \(\lambda=2^b-1\). Hence fixed \(b\) is covered, with a growing explicitly listed number of outputs. The theorem concerns the observed words; it does not require or return a selected prime label on the all-equal branch. [Local shared-coordinate fibers](coupled-projections-of-modular-lines-with-a-common-coordinate.md#local-fibers-and-exact-sampling)

## One reference divisor for all coordinates

Put \(v_p=\lambda(1-1/p)\), and for squarefree \(S\mid n\) put \(v_S=\prod_{p\mid S}v_p\), with \(v_1=1\). Integrating the last product in (1) over uniform \(w\) gives
\[
 G(d)=\sum_{S\mid\gcd(n,d_1,\ldots,d_j),\ S\text{ squarefree}}v_S,
 \quad
 Z_{\rm ref}=\sum_S\frac{v_S}{S}=\prod_{p\mid n}(1+v_p/p),
 \quad Z_1=G(0)=\prod_{p\mid n}(1+v_p).
 \tag{2}
\]
The reference law \(\Pr(S)=v_S/(S Z_{\rm ref})\), including a factorization of \(S\), is acquired in polynomial expected work without evaluating \(Z_{\rm ref}\). Take \(R=\max(1,\lceil\Lambda\rceil)\) independent uniform residues modulo \(n\), factor each gcd with \(n\) by trial division, and take the union of its prime bases. A prime appears with probability \(\pi_p=1-(1-1/p)^R\), independently across distinct primes. Retain each appeared prime with probability
\[
 \frac{v_p}{(p+v_p)\pi_p}\le1.
 \tag{3}
\]
Indeed \((1-1/p)^{-R}\ge1+R/p\ge1+v_p/p\). Trial division of a uniform gcd has numerical work at most a constant plus the sum of its prime bases, up to polynomial bit factors; the expectation of that sum is \(\sum_{p\mid n}p/p=h\). No conditioned rare gcd is supplied for free. Also
\[
 1\le Z_{\rm ref}\le\prod_{p\mid n}(1-1/p)^{-R}
       \le(h+1)^R.
 \tag{4}
\]
For the last inequality order the distinct primes and use \(p_i\ge i+1\). This is the reference source from the [centered one-mark construction](centered-poisson-marks-of-shared-coordinate-projections.md#the-divisor-and-difference-in-one-rejection-step).

## A product envelope with constant total loss

Use signed distances \(0\), \(1,\ldots,\lfloor n/2\rfloor\), and \(-1,\ldots,-\lfloor(n-1)/2\rfloor\), so the even midpoint occurs once. Each \(f_i\) is nonincreasing on either positive-distance half. Write \(F_i=\sum_{d\bmod n}f_i(d)\ge1\). Partition a half \(1,\ldots,H\) into consecutive buckets starting at \(a\) and ending at \(\min(H,\lfloor(1+1/j)a\rfloor)\); the next bucket starts immediately afterward. Give this bucket the constant envelope height \(f_i(\pm a)\), and give zero its exact height one. There are \(O(j\log(2n))\) buckets per coordinate, including the initial singleton buckets.

Let \(u_i\) be this envelope and \(E_i=\sum_d u_i(d)\). For every height level, the positive-distance superlevel set of the true mark is a prefix of length \(q\). The envelope superlevel set extends at most to the end of the bucket containing its last site, hence has length at most \((1+1/j)q\); if the true prefix is empty the envelope prefix is empty. Integrating this inequality over levels, on both signed halves, yields
\[
 u_i\ge f_i,\quad u_i(0)=1,\quad
 E_i\le(1+1/j)F_i,
 \qquad E:=\prod_i E_i\le e\prod_iF_i.
 \tag{5}
\]
A draw from the product envelope uses independent coordinates: select a signed bucket with weight its length times its height, then a uniform site within it. No Cartesian list of buckets is formed. The computable real numbers \(E_i\) and \(E\) need only absolute enclosures, as detailed below.

## The sampler and its common normalization

Put \(U=(1+\lambda)^h\) and \(t=(1+\lambda)^{-1}\). One attempt is as follows. Every stated rejection restarts the entire attempt.

1. Draw from the product step envelope, with its all-zero atom increased from weight \(1\) to weight \(U\). Implement this as a mixture of the product envelope of total weight \(E\) and one extra zero atom of weight \(U-1\); the total is \(C=E+U-1\). At a nonzero vector \(a\), accept the preliminary mark correction \(\prod_i f_i(a_i)/u_i(a_i)\), using separate coordinate coins if desired. At zero no correction is needed. Independently draw the reference divisor \(S\).
2. If \(a\ne0\), let \(i\) be its first nonzero coordinate. Keep its sign and round its positive distance \(s\) upward to \(z=S\lceil s/S\rceil\). Reject if \(z\) leaves that signed half. Otherwise accept with probability \(f_i(\pm z)/f_i(\pm s)\). Set \(d_i=\pm z\) and \(d_\ell=a_\ell\) for \(\ell\ne i\), and require \(S\mid d_\ell\) for every other coordinate. Given success, choose \(w\bmod p\) independently and uniformly outside \(1\) at each selected \(p\mid S\). Combine modulo \(S\), add a uniform multiple of \(S\) modulo \(n\), and return the vector in (1).
3. If \(a=0\), require \(S=1\). Propose an independent uniform \(w\bmod n\), factor \(\gcd(w-1,n)\) by trial division, and accept with probability \(t^{\omega(\gcd(w-1,n))}\). Return the equal vector on success. The gcd comes from an independently uniform word, so its expected factoring charge is polynomial by the reference-ticket bound.

At a nonzero output \(d\), its first nonzero coordinate is unchanged by rounding. For each \(S\) dividing all \(d_i\), its pivot has exactly \(S\) antecedents ending at the pivot distance; all remain in the same signed half. After the two mark corrections each antecedent contributes \(\prod_i f_i(d_i)/C\). The factor \(S\) cancels the reference factor \(1/S\), giving joint \((S,d)\) probability
\[
                 \frac{v_S\prod_i f_i(d_i)}{C Z_{\rm ref}}.
 \tag{6}
\]
The prescribed distribution of \(w\) has density \(\prod_{p\mid S}(1-1/p)^{-1}\mathbf1_{w\ne1\bmod p}\) relative to uniform \(w\). It cancels the factors \(1-1/p\) in \(v_S\). Summing over \(S\) gives (1), with common multiplier \(1/(n C Z_{\rm ref})\) relative to its unnormalized point weights. No additional factorization of the primes shared by the actual differences is required.

At zero the envelope weight is \(U/C\), the reference-empty probability is \(1/Z_{\rm ref}\), and the proposed word is uniform. For every \(w\),
\[
 U t^{\omega(\gcd(w-1,n))}
       =\prod_{p\mid n}(1+\lambda\mathbf1_{w\ne1\bmod p}).
 \tag{7}
\]
This branch therefore has exactly the same multiplier as (6). There is no mixture probability involving an unknown normalizer.

## Acceptance, precision, and scope

Let \(Z=\sum_d\prod_i f_i(d_i)G(d)\). Since \(G(d)\ge1\) and the zero base weight is one,
\[
 Z\ge\prod_i F_i+Z_1-1,
 \qquad
 \frac{Z_1}{U}=\prod_{p\mid n}\left(1-\frac{1-t}{p}\right)
       \ge\frac{\varphi(n)}n\ge\frac1{h+1}.
 \tag{8}
\]
Using (5), \(U\le(h+1)Z_1\), and \(\prod_iF_i,Z_1\ge1\), we obtain \(C\le(e+h+1)Z\). The success probability of one attempt is exactly \(Z/(C Z_{\rm ref})\), hence the expected number of attempts is at most \((e+h+1)(h+1)^R\). This includes all mark, divisibility, and zero-word rejections. Independent attempts have polynomial expected total work, even though a particular uniform gcd may be expensive.

An absolute enclosure of \(f_i(s)\), or of an outward ratio \(f_i(z)/f_i(s)\), to error \(2^{-b}\) costs polynomial in \(b,L,\log(2m_i)\) and the rational bit height of \(r_i\). Compute the corresponding squared-sine base ratio, whose denominator is at least \((1-r_i)^2\), and use clipped binary powering; \(O(\log(2m_i))\) extra absolute guard bits suffice. For the preliminary mark correction the bucket begins no farther from zero than its proposed site, so the same direct ratio calculation applies. One never obtains these ratios by dividing tiny approximations of the already powered marks. [Pointwise precision and lazy comparisons](centered-poisson-marks-of-shared-coordinate-projections.md#one-dimensional-sampling-and-precision)

All bucket heights lie in \([0,1]\), \(1\le E_i\le n\), \(E\le n^j\), \(U\le(1+\Lambda)^L\), and \(C\ge1\). Bucket sums, product sums, and mixture probabilities therefore admit absolute enclosures at precision \(b\) using \(O(b+jL+L\log(2+\Lambda)+\log(2j))\) output guard bits, besides the pointwise input guards. The product component is chosen with probability \(E/C\); its independent coordinate categorical laws have denominators \(E_i\ge1\). Neither \(E-1\) nor the nonzero mass is used as a denominator. Thus an astronomically small nonzero sector does not require relative precision or numerical \(m_i\) work.

Categorical choices and acceptance coins use fresh uniform binary tapes and refining certified absolute enclosures. There are only polynomially many categorical boundaries per attempt, and each comparison has a geometrically decaying refinement tail; the pointwise polynomial cost in precision gives polynomial expected bit work. The products in the preliminary correction may be tested by one independent coin per coordinate. Reference choices are rational, \(U,t\) are rational with polynomial bit lengths, and CRT and uniform modular lifts use polynomial arithmetic. These observations complete the exact-bit invoice without a supplied fine scalar reading.

Only prime bases occur in (1). The uniform lift modulo \(n/S\) preserves every higher prime-power digit. All \(j\) coordinates and their marks are written inputs; the bound is polynomial in their number, not in a binary description of an exponentially long list. The result acquires normalized samples, not \(Z\), and it uses the correct supplied count \(h\). Acquiring that count is a separate interface. [Prime-count information in centered zero bits](counting-prime-bases-from-poisson-marked-zero-differences.md)

At bounded \(\lambda\), this source supplies no proved all-input large-prime selection rule. The large-menu factor receiver uses a different \(\lambda\)-scale. Arbitrary shifted centers are also outside this construction: its common zero and outward monotonicity are used in the pivot cancellation. Thus the full centered network operation is acquired, while the target factoring bound remains unresolved. [The large-menu marked-triple receiver](factoring-from-poisson-marked-differences-of-three-projections.md)

The common-reference and all-zero mixture were developed jointly with ROOT. The biased-conic branch supplied the growing-coordinate layer-cake envelope and an independent normalization audit.
