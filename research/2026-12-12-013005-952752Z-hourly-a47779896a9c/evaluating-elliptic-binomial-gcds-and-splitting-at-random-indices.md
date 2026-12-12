# Evaluating elliptic binomial gcds and splitting at random indices

Let \(E:V^2=U(U-1)(U-36)\), \(P=(36x^2,36xyz)\), \((x,y,z)=(24,143,17)/145\). If \(D_j\) is the positive denominator square root of \(U([j]P)\) in lowest terms, write
\[
 B_H=\prod_{j=1}^{H}D_{H+j}/D_j,\qquad
 C(u)=\lfloor2u\rfloor-2\lfloor u\rfloor .
\]
The \(B_H\) are positive integers. At a prime of good reduction where \(P\) has finite nonzero ordinate, let \(h_p\) be its reduction order and \(c_p=v_p(D_{h_p})\). For every odd such prime,
\[
       v_p(B_H)=c_p C(H/h_p)+\sum_{s\ge1}C(H/(h_p p^s)).                 \tag{1}
\]
The fixed set \(S=\{2,3,5,7,11,13,17,29\}\) contains all primes excluded by these conditions. [Fixed sequence, integrality, and deterministic first-hit receiver](https://github.com/sashakolpakov/wimmelbilder/blob/a341e3de0b6e8444423fd79764562d8b624d2da8/research/2026-12-12-012553-021228Z-hourly-f662a9b334cb/factoring-from-unit-bits-of-fixed-elliptic-central-binomials.md)

## Exact unconditioned gcds

For arbitrary binary \(H\ge1,N\ge2\), the integer \(\gcd(B_H,N)\), and hence also its nonunit bit, is deterministically computable in \((1+\sqrt H)\operatorname{poly}(\log(2H),\log(2N))\) bit operations. The algorithm accounts for every prime base of \(N\), including when an auxiliary gcd supplies a proper factor.

First handle the fixed primes in \(S\) by trial division. For \(p\in S\), let \(r_i\) be the first positive index with \(v_p(D_{r_i})\ge i\), \(i=1,2\), and put \(\gamma=v_p(D_{r_2})\). The two formal subgroups of these depths are open in the compact group \(E(\mathbb Q_p)\), so both indices exist and can be found by enumerating exact rational multiples. For this seed the tuples \((p,r_1,r_2,\gamma)\) are
\[
 (2,2,2,4),\ (3,2,6,2),\ (5,1,5,2),\ (7,6,42,2),\
 (11,2,22,2),\ (13,2,26,2),\ (17,2,34,2),\ (29,1,29,2).
\]
At depth at least two the formal logarithm preserves valuations even for \(p=2\) and on this integral model at bad reduction. Thus the level-one indices are multiples of \(r_1\), levels \(2,\ldots,\gamma\) have generator \(r_2\), and level \(\gamma+s\) has generator \(r_2p^s\) for \(s\ge1\). Their contributions give the exact valuation
\[
 C(H/r_1)+(\gamma-1)C(H/r_2)+\sum_{s\ge1}C(H/(r_2p^s)).
\]
Its finite floor tests take polynomial time in \(\log(2H)\). For each exceptional \(p^a\parallel N\) keep the factor \(p^{\min(a,v_p(B_H))}\) and remove \(p^a\) from the working modulus.

For a remaining modulus \(M>1\), consider the predicate that some \(p\mid M\) has \(h_p\le T\). For \(T\ge1\) take \(s=\lceil\sqrt T\rceil\). Test single division polynomials \(\psi_n(P)\) for the indices \(1,\dots,s\) up to \(T\). Partition the rest of \([1,T]\) into disjoint full blocks \([g-s,g+s]\) of length \(2s+1\) followed by fewer than \(2s+1\) leftover indices. Test all full-block centers \(g\) and the leftover indices likewise. If any test has nonunit value modulo \(M\), the predicate is true. Otherwise all babies and centers have affine abscissae modulo \(M\). Form the monic polynomial
\[
                F(Z)=\prod_{j=1}^{s}\bigl(Z-U([j]P)\bigr)
\]
and evaluate it at every center abscissa. Any nonunit evaluation makes the predicate true. Indeed modulo a prime of good reduction, equality of two affine abscissae is precisely equality up to group negation. Such a collision detects one of the indices \(g-j,g+j\), all within the block. Every index in the interval is covered. When there are no full blocks the initial and leftover tests already finish the computation.

There are \(O(1+\sqrt T)\) individual point or division-polynomial evaluations, each of polynomial cost in the input bit lengths via binary scalar recurrences. A monic subproduct tree and monic remainder trees form and evaluate \(F\) in quasi-linear polynomial arithmetic over \(\mathbb Z/M\). Monic division works also for composite \(M\) and repeated abscissae. Dense polynomial multiplication over this residue ring has quasi-linear bit cost in the degree times a polynomial in \(\log M,\log T\), for example by integer coefficient packing. Thus a threshold test costs \((1+\sqrt T)\operatorname{poly}(\log(2M),\log(2T))\).

If the threshold test at \(2H\) is false, no remaining prime contributes. Otherwise binary search the same monotone predicate to obtain the least remaining order \(h\). Compute \(g=\gcd(M,\psi_h(P))\) and saturate it by \(g\leftarrow\gcd(M,g^2)\) until stable. Its prime bases are precisely those with \(h_p=h\), since the other remaining orders are larger. The final \(g\) contains their full powers.

Set \(k=\lfloor H/h\rfloor\), \(c=C(H/h)\) and \(n=2k+c\). For each \(p\mid g\), applying integer division to (1) gives
\[
          v_p(B_H)=c\,c_p+v_p\bigl(n!/(k!)^2\bigr).
\]
The first term is obtainable on all these primes together. If \(c=1\) start with \(d=\gcd(g,\psi_h(P))\), and otherwise start with \(d=1\). Indeed at such a \(p\), \(\psi_{h-1}(P)\) and \(\psi_{h+1}(P)\) are both units, while \(\psi_h(P)\) vanishes modulo \(p\). Therefore \(\phi_h(P)=U(P)\psi_h(P)^2-\psi_{h-1}(P)\psi_{h+1}(P)\) is a unit. The abscissa formula \(\phi_h(P)/\psi_h(P)^2\) proves \(v_p(\psi_h(P))=c_p\). Thus the local exponents of \(d\) already equal \(\min(v_p(g),c\,c_p)\).

Find the prime divisors of \(g\) up to \(n\) as follows. For a working copy \(g'\) of \(g\), the predicate \(\gcd(T!,g')>1\) first holds at its least prime divisor. Evaluate the factorial modulo \(g'\) by forming the polynomial for \(s\) consecutive factors and multiplying its evaluations on consecutive full blocks and the remaining individual factors. Here \(s=\lceil\sqrt T\rceil\) for \(T\ge1\) and \(0!=1\). This costs \((1+\sqrt T)\operatorname{poly}(\log(2g'),\log(2T+2))\) by the same monic-tree method. If \(g'>1\) and the predicate holds at \(n\), binary search its first occurrence \(p\). Add the explicit factorial valuation \(v_p(n!/(k!)^2)\) to the exponent of \(p\) in \(d\), capping at \(v_p(g)\). Remove the full power of \(p\) from \(g'\) and repeat. The factorial contribution of every larger prime is zero.

Keep \(d\) and continue on \(M/g\) with the original saturated \(g\) removed. The product of the values kept for the disjoint moduli is exactly \(\gcd(B_H,N)\). At most \(\log_2 N\) different prime bases can be discovered or removed, and each search uses \(O(\log(2H))\) thresholds. This proves the stated cost. The square-root dependence is numerical in \(H\). If previous computations already established one common order \(h\) on the residual modulus, the order search is unnecessary. At \(H=hk\) the first coefficient vanishes, so the cost there is \((1+\sqrt{k})\operatorname{poly}(\log(2N),\log(2H))\). [Bostan, Gaudry and Schost, factorials over a commutative ring, §2](https://mathexp.eu/bostan/publications/BoGaSc07.pdf)

## Nonadaptive indices for a raw residue reading

Suppose that a query supplies \(B_H\bmod N\), or just \(\gcd(B_H,N)\). For each odd composite with at least two prime bases remaining after the fixed trial divisions, a list of \(O(\log N)\) publicly chosen dyadic ranges suffices. Draw one uniform positive index in each range. With absolute constant probability at least one single gcd is proper. Alternatively, choose one of the ranges uniformly and draw one index; this one reading succeeds with probability \(\Omega(1/\log(2N))\). The ranges and all choices of indices can be fixed before seeing any readings. The curve and point stay fixed. The residue supplier at arbitrary binary indices remains a separate requirement.

Here is the elementary estimate used twice. For integers \(3\le a<b\) there is an integer \(T\le\max(a,0.253a^2)\) such that a fixed positive proportion of the integers \(1\le j\le T\) satisfy \(C(j/a)\ne C(j/b)\). For \(a<1000\) take \(T=a\). If \(b\le2a\), the single index \(a\) distinguishes the carries. If \(b>2a\), use \(\lceil a/2\rceil\). For \(a\ge1000,\ b\ge1.01a\), take \(T=a\) and all integers in \([a/2,\min(3a/4,b/2))\). Their number is at least \(0.005a-1\). Otherwise put \(d=b-a<0.01a\), \(T=\lfloor ab/(4d)\rfloor\) and restrict to
\[
    ab/(8d)\le j\le ab/(4d),\qquad
    1/2\le \{j/a\}<5/8 .
\]
The difference \(j/a-j/b\) lies in \([1/8,1/4]\), so the second fractional part lies in \([1/4,1/2)\). The real interval has length \(ab/(8d)>12a\). It contains at least its length divided by \(a\) minus two complete periods of \(a\) consecutive integers. Each period supplies at least \(a/8-1\) suitable residues. This proves the asserted constant proportion, including integer endpoints. The upper bound for \(T\) follows from \(d\ge1\).

Write \(p_*\) for the least remaining prime. First suppose that the local orders differ. Use \(a=\min h_p\) and any different \(b=h_q\), where \(q\) ranges over the remaining prime bases. Hasse gives \(a\le(\sqrt{p_*}+1)^2<1.52 p_*\), since \(p_*\ge19\). For every index \(H\le T\) in the estimate, \(2H<a p_*\): this holds both for \(T\le a\) and for \(T\le0.253a^2\). Thus all higher carries vanish at all sites. Different first carries at the chosen two sites make the gcd proper regardless of the remaining sites or their multiplicities.

If every local order equals \(h\), apply the same estimate to the two distinct prime bases \(a=p_*\), \(b>p_*\). For each good index \(k\) in its conclusion take all integers \(H=hk+r\), \(0\le r<h/2\). Then \(\lfloor H/h\rfloor=k\) and \(\lfloor2H/h\rfloor=2k\). For every \(s\ge1\), integer division gives \(C(H/(hp^s))=C(k/p^s)\) exactly, while the base carry at \(h\) vanishes. Since \(2k<p_*^2\), only the first prime carry can remain. Thus the two sites separate again. Each good \(k\) supplies at least \(h/2\) indices and these blocks are disjoint, so a fixed proportion of the first \(h(T+1)\) positive indices work. Inputs having only one prime base can be split by the usual integer root test.

In either case, increase the favorable length to the next power of two, losing at most a factor of two in density. It suffices to provide all powers of two through exponent \(\lceil(3/2)\log_2 N\rceil+3\), because \(h\le1.52p_*\), \(p_*\le\sqrt N\), and the favorable length is \(O(p_*^3)\) with the constants above. Taking a gcd from one supplied residue costs polynomial time in \(\log N\). The algorithm in the first part can already return this gcd at the displayed numerical cost. A reading that only says whether the gcd exceeds one does not reveal which proper divisor was found. The deterministic method in the linked paper uses such a Boolean interface with adaptive indices.
