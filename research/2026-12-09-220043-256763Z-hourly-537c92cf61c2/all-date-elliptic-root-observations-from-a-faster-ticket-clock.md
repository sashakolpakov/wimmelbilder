# All-date elliptic root observations from a faster ticket clock

One ordinary integer trial can dominate the match rates of both an elliptic witness address and eight uniform residues. Given a normalized observation oracle for this faster trial, we can supply either model on the same trajectory at arbitrarily many written dates. We also give direct transfers between the original models through a horizon \(H\) with an additional expected-work factor \(O(1+H^{1/3})\). The ordinary integer trial is unconditional. Drawing its normalized flag at a binary date is an additional source assumption.

Use an eligible odd modulus \(n\), one seed and the same local root lists throughout. Write \(L=\lceil\log_2(2n)\rceil\). At \(p^e\parallel n\) put \(\beta=k_p/b\), the number of extra roots divided by the number of baseline roots, so \(0\le\beta\le16\). Take a geometric count \(N\) with mass \((1+\beta)^{-1}(\beta/(1+\beta))^l\) at \(l\ge0\). At rate \(x\) the flag first becomes one at the minimum of \(N\) independent geometric waiting times of rate \(x\), with infinity for the empty bank. At a finite birth use one independent uniform local extra root then and subsequently. Prime powers are independent. Observations may use these flags and rooted words. [Local clocks and arithmetic](elliptic-root-flags-and-first-hits-of-uniform-residues.md#local-laws) · [One-date bit transfer](exact-transfer-of-elliptic-root-observations-from-uniform-tickets.md)

## One replacement valid at every date

Let \(P_x\) be the local birth law and \(A_x(t)=1+\beta(1-(1-x)^t)\). Survival through date \(t\) has probability \(1/A_x(t)\), giving
\[
 P_x(t)=\frac{\beta x(1-x)^{t-1}}{A_x(t-1)A_x(t)}\quad(t\ge1),
 \qquad P_x(\infty)=\frac1{1+\beta}.
\]
At \(\beta=0\) all models are inactive. For \(0<s\le f<1\), the finite-atom formula gives \(P_f(t)/P_s(t)\le f/s\), also an upper bound at infinity. Hence \(P_s=rP_f+(1-r)R\) with \(r=s/f\). The independent root-label law is identical at finite births, so this identity holds for the labelled trajectories.

To sample \(R\) for \(s<f\), draw the ordinary \(N\), returning infinity at zero. Otherwise put \(F=1-(1-f)^N,\ T=1-(1-s)^N,\ r_N=T/F\ge r\) by concavity. Write \(G(x)\) for a geometric waiting time on the positive integers. With probability \((r_N-r)/(1-r)\) return \(G(F)\). Otherwise return \(G(F)+G(T)\) with independent summands. Indeed thinning successes of rate \(F\) by retention \(T/F\) gives successes of rate \(T\). A discarded first success adds an independent \(G(T)\) wait. Subtracting \(r\) times the faster law proves the formula conditional on \(N\), including the shared infinity atom at \(N=0\). Draw a fresh uniform extra root at finite birth.

The rates below have polynomial rational bit length at a named prime. Powers of exponent \(N\) use polynomial work in \(N,L\), and \(N\) has an absolute geometric tail. All the positive rates above are at least \(1/p\). To draw an uncensored geometric time, test blocks of \(p\) trials until the first successful block, then binary-search its conditional cumulative probabilities by repeated squaring. Each block succeeds with probability at least \(1-e^{-1}\). Comparing a uniform bit tape against at most \(p\) endpoints takes polynomial expected precision. Thus even an uncensored residual has polynomial expected work and output length. [Times and root lifts](elliptic-root-flags-and-first-hits-of-uniform-residues.md#an-exact-list-valid-at-all-dates)

## A faster ordinary integer trial

Strip the complete powers of primes through 4096 in addition to the shared-root preprocessing. They can alternatively be sampled as named components whenever the original seed and root lists are eligible there. At a remaining base let \(s_1=1/D_p\) be the elliptic rate and \(s_2=1-(1-1/p)^8\) the eight-ticket rate. Draw the eight ordinary residues and an independent ninth uniform residue \(w\bmod n\). Factor \(\gcd(w,n)\) by trial division and keep each hit prime independently with probability
\[
                   d_p=32\,2^{-\lfloor(\log_2 p)/2\rfloor}.
\]
Multiply the eight residues by the product of the kept primes. Divisibility of the result by \(p\) gives the new match, of rate \(f=s_2+(1-1/p)^8d_p/p\), independently across bases by CRT. The ninth-ticket search costs at most \((1+\sum_{p\mid\gcd(w,n)}p)\operatorname{poly}(L)\), of polynomial expectation since every inclusion has probability \(1/p\).

Here \(32/\sqrt p\le d_p\le64/\sqrt p\) and \(d_p\le1/2\). Hasse's bound and the deletion of at most four two-torsion points give \(p-2\sqrt p-15\le8D_p\le p+1+2\sqrt p\), so \(s_1\le8/p+20/p^{3/2}\) for \(p>4096\). Bonferroni gives \(8/p-28/p^2\le s_2\le8/p\) and \((1-1/p)^8>.99\). It follows that \(f\ge\max(s_1,s_2)\) and \(1-s_i/f\le C/\sqrt p\) with an absolute constant, for instance \(C=128\). All three rates can be evaluated exactly at a named prime by finite-field point counting and the local root count. The ordinary faster trial itself requires no curve-order computation.

## Transferring observations

For a dyadic prime range \([P,2P)\), choose \(q=\min(1,C\,2^{-\lfloor(\log_2P)/2\rfloor})\) with the displayed power-of-two constant. Independently mark each base in it with probability \(q\). Open the range with probability \(g=\min(1,Lq)\). On opening use deterministic range search costing \(O(\sqrt P\,\operatorname{poly}(L))\), and assign first-mark mass \(q(1-q)^{i-1}/g\) to the \(i\)-th discovered base in order. Give remaining mass to no mark. After the first, mark later sites independently at rate \(q\). This gives the required product law in expected polynomial work over all ranges since \(g\sqrt P=O(L)\). [Complete range search and the per-band gate](elliptic-root-flags-and-first-hits-of-uniform-residues.md#an-exact-list-valid-at-all-dates)

For target \(s=s_1\) or \(s_2\) set \(\epsilon=1-s/f\le q\). At a named mark sample \(R\) with probability \(\epsilon/q\) and an ordinary local faster path otherwise. Unmarked sites retain their reference path. The local mixture gives \(P_s\), and all site operations are independent. The procedure actually supplies the marked prime powers and replacement trajectories, with expected polynomial work even when the dates are chosen after seeing an ordinary output prefix. To preserve the target law, dates or tests must be chosen from the designated observable information. The private replacement list need not be disclosed.

For a reference oracle accepting written observation circuits at the same modulus, hardwire the marked components and their replacements into the requested test. At each read the circuit substitutes their flags and rooted residues by CRT and applies the target observation. This uses one reference call on \(n\) and polynomial extra work in its input and output lengths. A circuit oracle on the unmarked cofactor works as well with the same seed, reduced root lists and shared dates. If the only oracle allowed returns the one original immutable bit, use it on the empty-mark branch. With at most two distinct bases, any nonempty mark allows full factorization by stripping a named prime power and testing the remainder by exact roots and primality. Complete all local paths directly there. For a general composite the same procedure may instead exit with a verified factor on that branch. Completing its paths abstractly couples every returned bit or early factor to the ideal target experiment. The common faster oracle supplies either slower model by this construction. The mixture alone does not extract a faster bit from an opaque slower bit.

## Direct transfer in either direction through a horizon

For the two original clocks, order their rates locally as \(s\le f\) and retain \(r=s/f\). A reverse minorization independent of the dates fails for \(s<f,\beta>0\): the bit testing birth exactly at \(t\) has probability ratio \(P_f(t)/P_s(t)\to0\), even though the infinity atoms agree. For a binary horizon \(H\ge1\), censor every birth after \(H\) to one no-birth symbol. Concavity gives \(A_s(t)/A_f(t)\ge r\), and therefore at every finite atom through \(H\)
\[
           P_f(t)/P_s(t)\ge r\left((1-f)/(1-s)\right)^{H-1}.
\]
At the no-birth symbol the ratio is \(A_s(H)/A_f(H)\ge r\). Since \(1-r\le C_0/\sqrt p\), \(f\le16/p\), and \(1-s\ge1/2\), a common bound on the fraction to replace, in either direction, is \(\min(1,C_1(p^{-1/2}+H p^{-3/2}))\). This uses \(1-(1-u)^d\le du\). One may take \(C_1=1024\) from \(C_0=16\) for the original pair. [Rate comparison](elliptic-root-flags-and-first-hits-of-uniform-residues.md#local-laws)

In each dyadic band take \(q\) to be this bound with \(P\) in place of \(p\), rounded up to a power of two and capped at one. Integer comparisons, or a dyadic lower bound on \(\sqrt P\) within factor two, suffice. Name the independent marks as before. On an opened band with \(q=1\), use the target directly at every named mark. For \(q<1\), at a marked prime propose a target censored birth \(t\) and accept it with probability
\[
                  1-(1-q)P_{\rm ref}(t)/P_{\rm tar}(t).
\]
Skip inactive sites. The bounds prove positivity. Its expected acceptance is \(q\), giving exactly the normalized residual law. A mark has probability \(q\), so its conditional mean \(1/q\) trials cost only one proposal in unconditional expectation per base. Draw a uniform root on an accepted finite birth. The log ratio uses the displayed finite-atom formula, or just the two survival denominators at censoring. Multiplication by \(t-1\) requires \(O(\log(H+1))\) fractional guard bits. Since \(q<1\) here implies \(q\le1/2\), the ratio is at most two. Very negative log ratios can be clipped below the requested absolute precision. These evaluations and capped geometric draws have polynomial expected bit work in \(L+\log(H+1)\).

For \(P\le\max(1,H^{2/3})\) the search per band costs \(O((1+H^{1/3})\operatorname{poly}(L))\) even if always opened. For larger \(P\), the gate times \(\sqrt P\) is \(O(L(1+H/P))\), again \(O(L(1+H^{1/3}))\). There are \(O(L)\) bands. This proves the direct bidirectional bound \((1+H^{1/3})\operatorname{poly}(L+\log(H+1))\) beyond the stated reference call and observation cost. The circuit, two-base and factor-exit interfaces above all apply. No claimed cost is conditional on an exceptionally late supplied birth.
