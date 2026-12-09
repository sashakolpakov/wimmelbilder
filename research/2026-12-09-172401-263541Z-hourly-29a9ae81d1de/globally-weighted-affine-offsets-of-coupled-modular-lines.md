# Sampling globally weighted affine offsets of coupled modular lines

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and \(k,b\ge1\) be binary integers. For the common-coordinate modular-lines law, draw a uniform tuple \((x,y_1,\ldots,y_s)\bmod n\) satisfying \((y_i\prod_{j=1}^k(x-j))^L=0\bmod n\) for all \(i\). Record \(w_i=h_i(x)+c_i y_i\) with \(c_i\) units and \(h_1(X)=X\). Condition \(b\) independent records on equality of their full vectors. Up to a constant, the resulting weight at \(w\) is the product over prime bases \(p\mid n,\ p>k\) of \(1+\lambda{\bf1}_{I_p}\), where
\[
 \lambda=(1+1/k)^b-1,\qquad
 I_p=\{[w_1]_p\notin[1,k],\quad w_i=h_i(w_1)\bmod p\ \ (i\ge2)\}.
\]
In fact at a prescribed \(w\bmod p^e\) there are \(p^{e-1}(k+{\bf1}_{I_p})\) choices of \(x\bmod p^e\) when \(p>k\); smaller primes contribute constant fiber sizes. [Local fiber and the one-line sampler](coupled-projections-of-modular-lines-with-a-common-coordinate.md#local-fibers-and-exact-sampling)

Let \(z=(z_2,\ldots,z_s)\bmod n\) have a supplied sampleable prior \(\nu\), and fix written slopes \(A_i\). The desired law on \((z,v)\) has raw weight
\[
      \frac{\nu(z)}{n}\prod_{p\mid n,\ p>k}(1+\lambda{\bf1}_{v\bmod p\in S_p(z)}),
 \quad
 S_p(z)=\{u\in\mathbb F_p\setminus[1,k]:h_i(u)-A_i u-z_i=0\ \forall i\ge2\}.
\]
The output vector is \(w_1=v,\ w_i=A_i v+z_i\bmod n\). In particular a uniform prior on an interval of offsets gives the powered-vector law conditioned on membership in that union of lines. Its offset mass is proportional to
\[
                   \nu(z)Z(z),\qquad
          Z(z)=\prod_{p\mid n,\ p>k}\big(1+\lambda |S_p(z)|/p\big).
\]
The sampler below includes this offset weighting.

## One joint rejection step for bounded root counts

Suppose every offset in the support and every \(p\mid n,\ p>k\) satisfy \(m_p(z)=|S_p(z)|\le D\), with a polynomial-expected-work algorithm to list the roots at a supplied prime. For explicit degree-\(D\) differences it suffices that they do not all vanish as formal polynomials modulo any such prime. Polynomial gcds, intersection with \(X^p-X\) and finite-field factorization list the roots before deleting the offsets \(1,\ldots,k\). For \(s=2,\ h_2(X)=X\), the promise holds with \(D=1\) at all offsets if \((A_2-1,n)=1\). [Finite-field list and thinning estimates](coupled-projections-of-modular-lines-with-a-common-coordinate.md#prescribed-affine-relations-and-linear-observations)

Take an integer \(R\ge\max(1,\lambda D)\). In each attempt draw \(z\sim\nu\). Independently draw \(R\) uniform residues modulo \(n\), and factor each gcd with \(n\) by trial division to exhaustion. Each prime appears in at least one gcd with probability \(\pi_p=1-(1-1/p)^R\), independently across prime bases. For an appearing \(p>k\), activate it with probability
\[
                     \frac{R}{(p+R)\pi_p}\le1 ;
\]
the inequality follows from \((1-1/p)^{-R}\ge1+R/p\). Independently at each activated prime continue with probability \(\lambda m_p(z)/R\), assigning a uniformly selected root in \(S_p(z)\) upon continuation. Otherwise reject the entire attempt. Zero roots cause immediate rejection there. If all activated primes continue, fill \(v\) uniformly modulo \(n\) subject to its assigned residues. One CRT solution modulo the product of the activated primes plus a uniform multiple of that product gives precisely the required completion, including higher digits at repeated powers.

At each \(p>k\) the neutral branch has probability \(p/(p+R)\), while the branch that continues with a root has probability \(\lambda m_p(z)/(p+R)\). The local keep probability is \((1+\lambda m_p(z)/p)/(1+R/p)\). Given no local rejection, the local density relative to uniform \(v\bmod p\) is \((1+\lambda{\bf1}_{S_p(z)})/(1+\lambda m_p(z)/p)\). Independence across primes gives the displayed joint law after restarting unsuccessful attempts. All these identities hold at every proposed offset.

Relative to the expected cost of a prior draw and polynomial arithmetic in \(s,D,L,\log(2k),\log(2b)\) and numerical \(R\), the expected work multiplier is at most
\[
       \prod_{p\mid n,\ p>k}(1+R/p)
       \le \exp\!\big(R\min\{1+\log(1+L),\,L/(k+1)\}\big).
\]
Indeed \(Z(z)\ge1\). In one gcd trial, \(\Pr(p\text{ appears})=1/p\), so its expected number of trial candidates is at most \(1+\sum_{p\mid n}p/p\), with at most \(L\) successful divisions. This bound is independent of the prior. For \(D\ge1\), \(t=(k/(k+1))^b\ge1/(1+R)\), so \(\lambda=(1-t)/t\) and the thinning coins admit polynomial-bit evaluation by clipped binary powering and lazy uniform comparisons. Also \(\pi_p\ge1/p\). When \(D\) and \(C\) are fixed and \(b\le Ck\), \(R\) can be a constant since \(\lambda\le e^C-1\). The total expected work is then polynomial for any polynomial-cost offset prior.

## An identity graph on a freshly translated difference set

Take \(s=2,\ h_i(X)=X\), with \(w_2=v+d,\ w_1=v\). Let \(A\) be uniform modulo \(n\); for each fixed value of \(A\), the prior on \(d\) is the law of \(A+J\bmod n\), where \(J\) has a supplied sampleable law independent of \(A\). This includes arbitrary intervals of \(J\). For this graph \(S_p(d)\) is empty if \(p\nmid d\) and is the entire complement of \([1,k]\) if \(p\mid d\), for \(p>k\). Consequently the line normalizer is
\[
          G(d)=\prod_{\substack{p\mid \gcd(d,n)\\p>k}}
                  (1+\lambda(1-k/p)).
\]
Suppose \(k+1\ge n^\beta\) and \(b\le Ck\) with fixed \(\beta,C>0\). There are at most \(1/\beta\) prime bases greater than \(k\), and \(1\le G(d)\le e^{C/\beta}\). Choose a fixed integer \(U\ge e^{C/\beta}\). Draw \(A\) once. At that translate, repeatedly draw \(J\) from its prior and factor \(\gcd(A+J,n)\). Accept the proposed offset with probability \(G(A+J)/U\). The accepted \(J\) has the desired within-translate global weighting, and acceptance in every translate is at least \(1/U\).

Given the accepted \(d\), the known \(p>k\) dividing \(\gcd(d,n)\) are exactly the exceptional primes. At each, sample \(v\bmod p\) inside \([1,k]\) or outside it with respective masses \(kt,\ p-k\), uniformly in the chosen part. Lift by a uniform CRT completion as before; no other primes have to be discovered. This gives the full conditional pair. Certified estimates for \(G/U\) use only bounded \(\lambda\) in the displayed regime. For the local draw the sum \(kt+p-k\ge1\); clipped binary powering needs only \(O(\log(2b)+L)\) guard bits beyond requested absolute precision. Thus exact comparison has polynomial expected cost.

For one prospective \(J\), averaging over the original uniform \(A\) makes \(A+J\) uniform. The mean trial-division work on its gcd is polynomial as in the first construction. At fixed \(A\), let \(c(A)\) be the unconditional mean proposal cost and \(s(A)\) the acceptance probability. The expected cost to acceptance is \(c(A)/s(A)\le Uc(A)\), so averaging preserves polynomial expected work, including all unsuccessful retries. The joint sampler returns \(A\) with its original uniform marginal and the correctly normalized conditional record at that \(A\). Its cost guarantee averages over that translate.

If instead the joint prior on \((A,J)\) is to be reweighted with one overall normalizer, redraw both \(A\) and \(J\) after a rejection. The accepted marginal of \(A\) in that experiment is proportional to \(E_J G(A+J)\); the same work bound applies. In this overall-normalization convention the size condition on \(k\) can even be dropped for fixed \(C\) and \(b\le Ck\). Under the unweighted joint prior, \(d=A+J\) is uniform independently of \(J\). Draw the unrestricted powered pair by the cited common-coordinate sampler (its ticket count can be any fixed integer above \(e^C-1\)), take its difference \(d\), draw \(J\) independently, and recover \(A=d-J\bmod n\).

Finally, if \(J\) is a fixed singleton and \(A\) is drawn **before** within-translate normalization, there is no offset choice and hence no rejection. Factor the gcd of the uniform translated offset, then use the displayed local masses. This gives polynomial expected work for every \(k\ge1\) and every binary \(b\), even if \(t\) is tiny. The overall reweighting of \(A\) would still contain its \(G(A+J)\) factor.

The normalization over offsets, joint prime sampling and random-translate estimates arose in joint discussion.
