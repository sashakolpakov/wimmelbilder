# Sampling the marked difference at a near-square semiprime

Let \(n=pq\) for distinct primes \(p<q\), \(L=\lceil\log_2(2n)\rceil\), and \(s=\sqrt n\). Supply an integer \(H\) such that \(q-p\le H\le s/4\). In the three-projection experiment the recorded words share one constrained coordinate. Write \(d_1=w_2-w_1\) and \(d=w_3-w_1\bmod n\). For a prescribed \(1\le k\le n\), replication of the entire triple gives \(\lambda=(1+1/k)^b-1\). Assume \(0\le\lambda\le Ck\) with \(C\ge1\) a fixed integer. The narrow centered Poisson mark on \(d\) in the factor readout is one possible base law for the present theorem. There the word used to split \(n\) is \(d_1\). Here the returned physical difference is \(d\). [Three-projection experiment and its two difference marginals](factoring-from-poisson-marked-differences-of-three-projections.md#one-centered-mark-and-a-gcd-of-the-other-difference)

More generally, at each \(k\) supply an exact sampler \(\nu_k\) of any joint prior \((d,J)\), with \(d\) a residue modulo \(n\) and \(J\) any labels to retain. The target reweights this joint law by the function of \(d\) alone
\[
 G_k(d)=\prod_{\substack{a\in\{p,q\}\\a\mid d}}\ell(a),\qquad
 \ell(x)=1+\lambda\,\frac{(x-k)_+}{x^2},\qquad (v)_+=\max(v,0).
\]
Indeed, at a prime \(a>k\) dividing \(d\), a uniform \(d_1,w_1\bmod a\) gives an extra weight \(\lambda\) exactly when \(d_1=0\bmod a\) and \(w_1\) is outside \(1,\dots,k\). Its mean contribution is \(\lambda(1-k/a)/a\). The other primes supply constant factors. Thus a full-grid mark, a restricted prior or an auxiliary label jointly drawn with \(d\) is allowed. Write \(\rho_k=\nu_k\{d=0\}\) and \(T_k\) for the expected cost of the supplied draw.

**Theorem.** The normalized \((d,J)\) has an exact sampler of expected bit cost
\[
 O_C(T_k)+
 \left[1+\rho_k\left(\frac{H^2}{n}+
       \frac{H}{s}\mathbf1_{\{|k-s|\le H\}}\right)
       \left(1+\frac{H}{n^{1/4}}\right)\right]\operatorname{poly}_C(L,\log(2b)).
 \tag{1}
\]
Neither the zero mass \(\rho_k\) nor the prior normalizer need be evaluated. The overhead is polynomial at every fixed \(k\) with \(|k-s|>H\) when \(H=O(n^{5/12})\). This same range holds in expectation for a uniform integer threshold in a full dyadic band, even if the band contains \(s\). At arbitrary fixed \(k\), (1) gives polynomial overhead for \(H=O(n^{3/8})\).

## A symmetric estimate of the zero weight

Every multiplier satisfies \(1\le\ell(x)\le1+C\) for \(x>0\). Set \(M=(1+C)^2\), \(Z=G_k(0)=\ell(p)\ell(q)\), and \(Z_*=\ell(s)^2\). Write \(U=p+q\). Since \(pq=n=s^2\),
\[
       U\le s\sqrt{4+1/16},\qquad U-2s=\frac{(q-p)^2}{U+2s}\le\frac{H^2}{4s}.
\]
If \(k\le p\), expanding the two factors gives the exact cancellation
\[
 Z-Z_*=(U-2s)\frac{\lambda}{s^2}
       \left[1-\frac{k(U+2s)}{s^2}-\frac{\lambda k}{s^2}\right].
\]
Here \(k\le s\) and \(\lambda\le Cs\), so the absolute error is at most \(E_0=C(6+C)H^2/(4n)\). If \(k\ge q\), both weights are one. These two cases cover all thresholds with \(|k-s|>H\).

For every \(k\), the derivative of \(\ell\) on \(x>k\) has magnitude \(\lambda|2k-x|/x^3\le C/x\); on \(x<k\) it vanishes and \(\ell\) is continuous at \(k\). The interval \([p,q]\) lies in \([3s/4,5s/4]\), so comparing the two factors with \(\ell(s)\) bounds the absolute product error by \(4C(1+C)H/(3s)\). In particular a rational public guard is
\[
 E=E_0+\frac{4C(1+C)H}{3\lfloor s\rfloor}\mathbf1_{\{|k-s|\le H\}} .
\]
The indicator is decided by integer comparisons after squaring nonnegative endpoints.

## Exact correction only on ambiguous zero proposals

Draw \((d,J)\) from the prior and an independent \(V\) uniform on \([0,M]\). Keep the proposed record precisely when \(V\le G_k(d)\), otherwise restart. Each trial succeeds with probability at least \(1/M\), at every \(k\). At \(d\ne0\), the gcd with \(n\) is either one, giving weight one, or a proper prime factor giving the whole factorization by division. Both cases cost polynomial arithmetic.

At \(d=0\) compute a dyadic \(z\) within \(1/(2n)\) of \(Z_*\). Below \(z-E-1/n\) accept, and above \(z+E+1/n\) reject. Only on the intervening interval find the factors of \(n\) and compare the *same* \(V\) with the exact \(Z\). This procedure implements the original comparison, including for a prior concentrated entirely at zero. Its factor search occurs with probability at most \(2\rho_k(E+1/n)/M\) per trial. Here \(H\ge1\), so \(1/n\le H^2/n\).

On that branch \(q\) belongs to the integer interval \((\lfloor s\rfloor,\lfloor s\rfloor+H+1]\). Apply the deterministic complete linear-divisor window search with lower threshold \(\lfloor s\rfloor\). Its verified block width is \(\gg n^{1/4}\), because \(\lfloor s\rfloor+1\ge\sqrt n\). Each block takes polynomial bit time and lists every prime divisor in it. Thus \(O((1+H/n^{1/4})\operatorname{poly}(L))\) work suffices to recover \(q\) and \(p=n/q\). [Complete prime-divisor windows and their radius](projected-words-with-active-primes-in-a-short-interval.md#listing-every-prime-in-the-supplied-interval)

All remaining comparisons have polynomial expected bit cost. For the replicated weight compute \((k/(k+1))^b\) to absolute precision by clipped binary powering. Its reciprocal is at most \(1+Ck\), and integer square root gives certified approximations to \(s\) at any precision. These bounds suffice for interval evaluation of \(\ell\) and its products with polynomial working precision. A comparison of a fresh uniform tape to any fixed threshold needs \(h\) additional binary digits with probability \(O(2^{-h})\). For the final comparison after a search, the unconditional unresolved event is a subset of the same near-threshold event for \(V\) and \(Z\); the search preserves the tape. Dividing the expected trial cost by the acceptance probability proves (1).

## Thresholds and retained labels

If \(k\) is chosen before a draw from its normalized law, keep it fixed through all restarts. Then it has exactly its supplied distribution, and any retained \(k\) and \(J\) have the desired joint law. In particular, let \(k\) be uniform on the integers \(K,\ldots,2K-1\) with \(1\le K\) and \(2K-1\le n\). A band meeting \([s-H,s+H]\) has \(K\ge(s-H)/2\ge3s/8\); at most \(2H+1\) integers in it meet the interval. Thus the indicator in (1) has mean \(O(H/s)\), independently of how \(\nu_k\) varies with \(k\). Averaging (1) with \(\rho_k\le1\) gives overhead \((1+H^2/n+H^3/n^{5/4})\operatorname{poly}_C(L,\log(2b_{\max}))\) in addition to \(O_C(\mathbb E T_k)\), where \(b_{\max}\) bounds the replicates used. The same estimate holds for any threshold law with \(\Pr(|k-s|\le H)=O(H/s)\). A distribution on powers of two need not have this property.

There is also a globally reweighted joint-prior version. If the specified target is proportional to \(\nu(k,d,J)G_k(d)\), redraw the entire joint record on each rejection with the same public \(M\). Its acceptance is still at least \(1/M\), and the expected search charge uses the ambiguity probability averaged over the proposal \(\nu\). Global reweighting changes the marginal on \(k\) whenever the individual normalizers vary. Both sampling conventions retain exactly the labels supplied by their prior.

The symmetric public value at zero and the rare exact divisor search were developed in joint discussion.
