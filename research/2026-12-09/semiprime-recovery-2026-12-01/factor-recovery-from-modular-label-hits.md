# Factor recovery from modular label hits

Let \(N>1\) be odd, \(L=\operatorname{bitlen}N\), and \(M=2^m\) for an integer \(m\ge1\). Supply fixed integer slopes \(\beta_0,\ldots,\beta_{k-1}\), with \(k\ge1\). A modular label is a tuple
\[
 c_i\equiv x+\beta_i y\pmod M,\qquad 0\le i<k.                 \tag{1}
\]
Call a label **successful** if some proper positive integer pair \(pq=N\), \(1<p,q<N\), has all the labels (1). This definition does not require \(p,q<M\). In particular, a successful label need not contain any exact product word in the canonical inverse graph
\[
 \Gamma_{N,M}=\{(x,[Nx^{-1}]_M):1\le x<M,\ x\text{ odd}\}.
\]
The distinction is useful when a paid law samples labels, possibly followed by a uniform canonical word in their fiber. One should complete the label before discarding it because that sampled word is false.

This note supplies the completion and its work bound. It also removes large odd-slope fiber multiplicities by a public critical-congruence pretest. It does not construct an all-input law with useful successful-label mass. The roots and affine fibers themselves are already available in the [dyadic feature source](affine-feature-heat-bath-on-a-dyadic-product-guard.md); the arithmetic completion used here is the [unfactored-period lattice receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md). The [global folded-bank source](global-polynomial-banks-on-folded-inverse-sums.md) supplies an actual family of normalized label laws to which the new criterion applies.

## Completing one supplied label

Write \(A=N^{1/4}\). All displayed work bounds are multiplied by a polynomial in the written bit lengths, including \(L,m,k\) and the full slope and label lengths. For a residue class \(y=r\bmod S\), the lattice receiver with coordinates \((y,x)\), row period \(a=S\), and vertical period \(B=1\), finds a proper divisor in that class if one exists, at bit cost
\[
                         (1+A/S)\operatorname{poly}.           \tag{2}
\]
It checks every proper divisor-length band. Thus (2) also covers a divisor larger than \(\sqrt N\), a divisor larger than \(M\), and a residue class represented by zero. Every returned candidate is verified by exact division and properness. No factorization of a period is assumed.

The primary label forces
\[
               \beta_0 y^2-c_0y+N\equiv0\pmod M.               \tag{3}
\]
If \(\beta_0\) is even, an occupied label has \(c_0\) odd. Equation (3) has exactly one odd root modulo two, and its derivative \(2\beta_0y-c_0\) is odd. Successive one-bit lifting therefore gives exactly one root modulo \(M\), in polynomial bit work. Set \(R=M\).

If \(\beta_0\) is odd, an occupied label has \(c_0\) even. For the chosen even representative put \(u=c_0/2\). Multiplication by \(\beta_0\) turns (3) into
\[
                  (\beta_0y-u)^2\equiv u^2-\beta_0N\pmod M.    \tag{4}
\]
The standard dyadic square-root compression gives either no roots or \(\nu\le2\) disjoint arithmetic progressions, all of a common period \(R\), with
\[
 R\ge2^{\lceil m/2\rceil},\qquad
 n(c_0)=\nu M/R,\qquad M/n(c_0)\le R\le2M/n(c_0).              \tag{5}
\]
Here \(n(c_0)\) counts all canonical inverse-graph words with the primary label. For completeness, zero discriminant gives one class modulo \(2^{\lceil m/2\rceil}\). If its nonzero valuation is \(2v<m\), divide by \(2^{2v}\); a soluble unit-square equation at exponent \(m-2v\le2\) gives one class after compression, while exponent at least three gives two classes modulo \(2^{m-v-1}\). Odd valuations are insoluble. Mapping back by the odd unit \(\beta_0\) retains these periods. Parity in (4) forces the resulting \(y\)'s to be odd. The cases \(m\le2\) can instead be checked directly; all bounds below absorb their constant cost.

The remaining labels give linear congruences
\[
        (\beta_i-\beta_0)y\equiv c_i-c_0\pmod M.                \tag{6}
\]
For each, check divisibility by \(g_i=\gcd(\beta_i-\beta_0,M)\); if compatible, invert the remaining odd coefficient to obtain a class modulo \(M/g_i\). These are nested dyadic moduli. Their intersection is empty or one class modulo
\[
 D=\frac{M}{\gcd(M,\beta_1-\beta_0,\ldots,\beta_{k-1}-\beta_0)},\tag{7}
\]
where \(D=1\) for one label. Intersecting (6) with the at most two classes from (3) gives at most two classes of period
\[
                              S=\max(R,D).                    \tag{8}
\]
Each intersection and every incompatibility test costs polynomial bit work, without listing its members. Run (2) on the surviving classes. At an actual divisor \(p=y\), division gives \(q=N/p\); multiplying (3) by the inverse of \(p\bmod M\) proves \(q+\beta_0p=c_0\), and (6) supplies all other labels. Thus the complete deterministic label decoder has cost
\[
                       (1+A/\max(R,D))\operatorname{poly}.     \tag{9}
\]
A decoder may stop on any verified incidental divisor; its guaranteed success claim only needs actual membership in the supplied label.

Even primary slopes give polynomial completion as soon as \(M\ge N^{1/4}\). Odd primary slopes give polynomial completion whenever \(\max(D,M/n(c_0))\ge N^{1/4}\); in particular \(M\ge\sqrt N\) suffices uniformly by (5). There is also a direct affine-lattice proof of the latter scale: (1) alone has HNF \(y=z,\ x=c_0-\beta_0z+Mw\), hence cost \((1+A/\sqrt M)\operatorname{poly}\). With (7), its row period is \(D\), giving \((1+A/\max(D,\sqrt M))\operatorname{poly}\). The explicit dyadic roots can improve this generic affine bound substantially.

## A public pretest for singular odd-slope labels

Assume the fixed primary slope \(\beta=\beta_0\) is odd. At any proper pair \(pq=N\), where \(p\) is the second coordinate in (1), put
\[
 t=\nu_2(\beta p-q)=\nu_2(\beta p^2-N),                         \tag{10}
\]
with the usual value \(+\infty\) at zero. The equality uses that \(p\) is odd. Its primary label satisfies
\[
                              n(c_0)\le2^{t+1}.                \tag{11}
\]
Indeed \(t\ge1\). The discriminant in (4) is congruent to \(((q-\beta p)/2)^2\bmod M\): replacing the even actual sum by its canonical representative changes its squared half by a multiple of \(M\) when \(m\ge2\). If \(2(t-1)<m\), the root count is \(2^{t-1}\) times respectively \(1,2,4\) according as the residual unit-square modulus has exponent \(1,2,\ge3\). If \(2(t-1)\ge m\), the discriminant is zero and there are \(2^{\lfloor m/2\rfloor}\) roots. Both cases imply (11); the small moduli can be checked directly.

Choose a dyadic threshold \(H=2^s\), \(1\le s\le m\). Before using the sampled labels, solve the public congruence
\[
                              \beta p^2=N\pmod {2^s}.          \tag{12}
\]
Since its right side and \(\beta\) are odd, its roots compress to at most two classes with period at least \(2^{s-1}\), including the elementary small-\(s\) cases. Apply (2) to each class, across all proper divisor lengths. This complete pretest costs
\[
                              (1+A/H)\operatorname{poly}.      \tag{13}
\]
If it fails to return a factor, every proper divisor has the finite valuation \(t<s\). Consequently every successful primary label has \(n(c_0)\le H\), by (11). Sampled labels with larger multiplicity may now be rejected immediately, without losing any successful-label probability. This is a test on the exact polynomial-bit root count; the roots are not enumerated.

Every remaining label has \(R\ge M/H\). Its decoder therefore costs
\[
                  (1+A/\max(D,M/H))\operatorname{poly}.        \tag{14}
\]
This proves a concrete way to charge the singular fibers. It does not assume that the unknown proper pair has a favorable derivative or that a large-multiplicity label can be recognized as successful.

## Source preparation, sampling, and total work

Supply an actually acquired law \(\Pi\) on the label tuples for these fixed slopes. Its preparation costs \(\Gamma\), and each independent sample costs at most \(C_s\) in expected bit work. Let its successful-label mass be at least a supplied rational \(\delta\in(0,1]\). These are source hypotheses, not conclusions of the decoder. A bounded-work sampler within total variation \(\delta/2\) of \(\Pi\) also suffices, with its actual cost substituted for \(C_s\); its successful-label probability is then at least \(\delta/2\). All precision requests and source normalizations are included in \(\Gamma,C_s\).

For even primary slope, direct repeated completion gives expected work
\[
 \Gamma+O(C_s/\delta)
       +(1+A/M)\delta^{-1}\operatorname{poly}.                 \tag{15}
\]
For odd primary slope, perform (12), then sample, reject the multiplicities exceeding \(H\), and complete all others. If the pretest has not already succeeded, the original successful-label mass is unchanged. The resulting expected work is
\[
 \Gamma+O(C_s/\delta)
 +\left(1+\frac A H+
       \frac{1+A/\max(D,M/H)}\delta\right)\operatorname{poly}.  \tag{16}
\]
Verification makes every returned factor correct. Independent trials also give failure probability at most \(\varepsilon\) after \(O(\delta^{-1}\log(1/\varepsilon))\) samples; expected-work exact sampling and bounded-work approximate sampling remain distinct guarantees. The polynomial in (15)–(16) includes \(\log(1/\delta)\) and all written source-independent decoder data. In particular a numerical cost of constructing a digit chart or selecting its parameters must remain in \(\Gamma\) or \(C_s\), rather than being renamed polynomial in \(L\).

Dropping the possible improvement from \(D\), choose a dyadic \(H\) within a factor two of \(\sqrt{M\delta}\). When \(M\delta\ge1\), take the smallest such power of two not below that square root. If this gives \(H=1\), use the unconditional known-residue search instead; its \(O((1+A)\operatorname{poly})\) work is within the following bound. For \(M\ge4\), all other selected thresholds obey \(2\le H\le M\). If \(M\delta<1\), the same unconditional search suffices because \(A/\sqrt{M\delta}>A\). Small \(M\) is absorbed by this branch. Comparing squared rational quantities chooses the dyadic threshold in polynomial bit work. Thus (16) implies
\[
 \boxed{\quad\Gamma+O(C_s/\delta)+
   \left(\frac1\delta+\frac{N^{1/4}}{\sqrt{M\delta}}\right)
             \operatorname{poly}.\quad}                      \tag{17}
\]
For example, modulus \(M\ge\sqrt N/\delta\) makes the second term at most one; at the quarter target scale it is enough that this term, the sampling invoice, and the preparation are all \(\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) for sufficiently large \(N\). This is a conditional receiver, not an acquisition of the needed probability. The fixed-slope assumption matters: choosing a fresh slope on every trial requires paying its own critical pretest or proving another valid aggregate of those pretests.

## Applying a globally acquired folded bank

The published [folded polynomial bank](global-polynomial-banks-on-folded-inverse-sums.md) gives a genuine global label law for one supplied slope \(\beta\), a common positive univariate weight \(w(c)\), and a supplied ordinary polynomial feature row \(v(c)\). It includes signed binary polynomial powers in the common weight, stable finite-precision Grams, an exact expected-polynomial-work leverage sampler, and a bounded-work total-variation alternative. The corresponding source costs can therefore be substituted explicitly in (15) or (17).

Let \(\mathcal C_*\) be the successful labels as defined above. If some coefficient direction of the supplied bank gives the union of their entire canonical fibers energy fraction at least \(\eta\), the leverage law hits \(\mathcal C_*\) with probability at least \(\eta/r\), where \(r\) is the actual bank rank. The relevant numerator Gram is
\[
          G_{\rm hit}=\sum_{c\in\mathcal C_*}
                         n(c)w(c)v(c)^*v(c).                  \tag{18}
\]
This follows by applying the existing trace/leverage inequality to \(T=\pi^{-1}(\mathcal C_*)\subseteq\Gamma_{N,M}\). Neither \(\mathcal C_*\), (18), nor the successful coefficients need to be supplied to execute the sampler and label decoder. Their energy inequality is the necessary visibility premise; it is not a paid test. Substitute \(\delta=\eta/r\) in the preceding invoices.

Equation (18) can be much larger than the Gram on exact canonical product words. It retains all \(n(c)\) words of a successful label even if only one physical lift has product \(N\), and it remains meaningful if neither proper operand lies below \(M\). Conversely, separate scalar histograms or separate leverage samplers for different slopes do not supply their joint law or mixed Grams. A joint-label application of (9) or (16) must pay its own joint source.

Primality and perfect-power preprocessing followed by recursive verified splitting gives complete factoring if suitable source laws, preparation bounds, and successful-label probabilities are available on every required composite input. No such all-input selection theorem is inferred here. Near-congruent odd-slope targets are handled by the explicit pretest rather than counted as an unpriced advantage of their singular fibers. Full-input parameter selection and other arithmetic exits remain separate questions.

## Limited product keys and the charged progression-completion invoice

This census concerns a specified information model. Let R=2^n and let P_R be the H odd primes in [R,2R), with H≥2. Inputs are the semiprimes N=pq with distinct p,q in P_R. Fix a dyadic modulus 2≤M≤R. A selector may use T=N mod M and at most b additional advice bits; the advice may be chosen with complete knowledge of N. Conditional on that key and an input-independent random tape, a query specifies a modular fiber whose possible first coordinates lie in at most c_0 residue classes modulo a dyadic rho dividing M, where c_0 is an absolute constant. The coordinate orientation may be swapped. The compact quadratic normalization of a dyadic affine fiber gives c_0≤2; alternatively the classes can be supplied directly.

Charge that query the progression-completion invoice
\[
                   1+\sqrt R/\rho.                           \tag{A1}
\]
This is the search scale for a supplied divisor residue class when N is of order R². It is a charge for the specified completion procedure, not a lower bound on every possible algorithm for the fiber. Count success only when an actual ordered pair (p,q) or (q,p) belongs to a queried fiber. Additional factor exits outside the queried fiber are not covered. [Unfactored-period completion](../divisor-search-in-an-affine-lattice-with-unfactored-period.md) · [Compact dyadic root classes](../normalizing-lattice-periods-for-coherent-divisor-windows.md)

For every key and tape, stop the all-failure query sequence when its cumulative invoice would exceed C. The fraction of distinct input semiprimes with a proper modular hit before that cap is at most
\[
 \min\left\{1,
 \frac{4c_0\,2^b C R^{3/2}}{H(H-1)}\right\}
 =O\left(\min\{1,2^b C(\log R)^2/\sqrt R\}\right)             \tag{A2}
\]
for the full prime pool and sufficiently large R. The same bound holds for the probability of a hit averaged over that pool and the independent random tape. The last estimate uses H asymptotic to R/log R. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

To prove it, fix an odd T and one class p=r mod rho. There are at most 1+R/rho possible integers p in the box. Each odd p fixes q=T p^(-1) mod M, hence at most 1+R/M integers q. Since rho≤M≤R, the number of ordered prime pairs is bounded by
\[
             (1+R/\rho)(1+R/M)\le4R^2/(M\rho).               \tag{A3}
\]
This deliberately counts integers rather than invoking a theorem about primes in progressions. If the query strides are rho_j, (A1) gives sum_j rho_j^(-1)≤C/sqrt R. Sum (A3) over at most c_0 classes per query, the M/2 odd keys, and 2^b advice strings. This gives at most 2c_0 2^b C R^(3/2) ordered hits. Divide by binom(H,2); unique factorization identifies the unordered prime pairs with distinct inputs. This proves the finite bound in (A2).

Random tapes are fixed before this counting argument and averaged afterward. Before the first hit, an adaptive selector receiving only the identical response FAIL follows one common all-failure transcript for each key and tape. Thus the same argument covers such adaptation. Computing the completion may use the full N, but revealing N-dependent coordinates, discriminants, root data, or any additional miss information to the next selector changes the model. An uncapped expected-running-time assertion needs its own truncation or uniform expected-invoice argument; (A2) itself is a capped-invoice statement.

This extends the limited-key argument for exact integer-line menus to compact modular root progressions with their actual completion charge. The earlier line-menu headline bound does not itself account for this cheaper progression completion. [Truncated-product line census and its information-model qualifications](../factor-pair-coverage-of-lines-from-truncated-products.md)

For b=O(Q_N) and C=exp(O(Q_N)), (A2) tends to zero exponentially in log R, where Q_N=(log N)^(1/4)(log log N)^(3/4). This excludes an all-input constant-success claim for this specified low-key, faithful-hit source at that invoice. It does not restrict a selector genuinely using the high bits of N, arbitrary additional information from failures, or other factor exits. Reading those high bits is cheap; acquiring an effective high-bit-dependent bias remains the arithmetic question.
