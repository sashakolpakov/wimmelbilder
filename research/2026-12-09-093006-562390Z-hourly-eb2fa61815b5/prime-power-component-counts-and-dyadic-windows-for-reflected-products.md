# Prime-power component counts and dyadic windows for reflected binomial products

For odd \(n>1\), let \(C_u=\binom{2u}{u}\) and \(A_n(u)=C_u C_{n-u}\). For \(p^a\parallel n\), write \(m=n/p^a\) and
\[
 S_{n,p^a}=\{u\in\mathbb Z:0<u<n,\ p^a\nmid A_n(u)\}.
\]
Each component has an exact count computable in polynomial bit time when \(p^a\) is supplied. The count below includes positive valuations less than \(a\). On a residual integer with at least two distinct prime factors, a public family of short intervals also meets every component at a site of valuation zero. The same intervals work for all the primes without their factorization. [Reflected product failure criterion and known-factor sampler](factoring-from-failures-of-a-reflected-binomial-product.md)

## Counting a full component

Put \(\kappa(x)=v_p(C_x)\) for \(x\ge0\). For \(M\ge0,\ b\ge1\), define
\[
\begin{aligned}
 L_b(M)&=\#\{0\le v\le M:\kappa(v)+\kappa(M-v)<b\},\\
 G_b(M)&=\#\{0\le v\le M:\kappa(v)+\kappa(M-v)+v_p(2v+1)<b\}.
\end{aligned}
\]
Then
\[
 |S_{n,p^a}|=L_a(m)-2[\,\kappa(m)<a\,]
       +(p-1)\sum_{b=1}^{a-1}p^{a-b-1}G_b(m-1).                    \tag{1}
\]
The sum is empty for \(a=1\).

Write \(u=p^a v+r\), \(0\le r<p^a\). At \(r=0\), doubling has no low carries and reduces above level \(a\) to doubling \(v,m-v\). Remove the two distinct endpoints \(v=0,m\) precisely when \(\kappa(m)<a\). Suppose \(r>0\) and put \(b=v_p(r)\). Now \(0\le v\le m-1\) and the two high words are \(v,w=m-1-v\). At each level \(1\le i\le a\) the two low residues modulo \(p^i\) are opposites. At levels \(i\le b\) both are zero. At all other levels one is strictly above \(p^i/2\). Thus the two doublings have exactly \(a-b\) outgoing carries across the first \(a\) positions. Exactly one doubling sends a carry to its high word. [Kummer's carry formula](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html)

Doubling a high word \(v\) with incoming carry one produces \(\kappa(v)+v_p(2v+1)\) outgoing carries. Indeed the incoming bit changes the outgoing carry at its \(j\)-th level precisely when \(2(v\bmod p^j)=p^j-1\), equivalently \(p^j\mid 2v+1\). Failure requires fewer than \(b\) upper carries in total. The case \(b=0\) contributes nothing. For \(1\le b<a\), reflection \(r\longleftrightarrow p^a-r\) partitions the \((p-1)p^{a-b-1}\) residues of valuation \(b\) into equal halves according to which upper word receives the carry. Reflection \(v\longleftrightarrow w\) makes the two corresponding upper counts equal to \(G_b(m-1)\). This proves (1), with all \(r>0\) sites already interior. At \(m=1\) it gives \(p^{a-1}-1\), including zero when \(n=p\). On inputs with several primes the components can overlap.

Two base-\(p\) digit computations give all the needed thresholds. Use \(M=m\) with initial doubling carries \((0,0)\) and \(M=m-1\) with initial carries \((1,0)\). Read from the least significant end, storing the addition carry for \(v+w=M\), the two doubling carries, and the number of their outgoing carries so far, capped at \(a\). Start the addition carry and the count at zero. At digit \(M_i\), fix the next addition and doubling carry bits. The sum of the two chosen digits is then \(M_i+p\,c'-c\), with addition carries \(c,c'\). Each digit lies between zero and \(p-1\), and its doubled value plus its incoming bit must have the specified outgoing bit. After eliminating the second digit these conditions give an integer interval for the first. Its length gives the transition multiplicity. At the end require zero outgoing addition carry. Neither final doubling carry creates another carry at a further zero digit. Summing the resulting histogram below each threshold yields \(L_a\) and all \(G_b\). Zero may be written with one zero digit. There are \(O((a+1)(1+\log_p(m+1)))\) state updates with boundedly many transitions per update. Entries have \(O(\log(n+1))\) bits, and no transition scans the numerical base.

For \(a\ge2\), an explicit portion comes from zero upper carries. Set \(P=(p-1)/2\). For the digits \(d_i\) of \(M=m-1\) put \(t_i=1+\min(d_i,p-1-d_i)\). Two digits at most \(P\) summing to \(d_i\) can be chosen in \(t_i\) ways, with no addition carry. To have zero outgoing carries even with an incoming bit on \(v\), its lowest digit must be strictly less than \(P\). Thus
\[
 G_1(m-1)=(t_0-[\,d_0\ge P\,])\prod_{i>0}t_i .
\]
Here \(d_0\le p-2\) since \(p\nmid m\), so \(G_1(m-1)\ge\frac12\prod_i t_i\). These choices alone contribute \((p^{a-1}-1)G_1(m-1)\) to (1), by the geometric sum over \(b\).

## Public intervals after small-prime division

Start with any integer \(N\ge2\) and a public integer \(D\ge2\). Divide out every prime through \(D\) to its full valuation, and denote the remaining integer by \(n\). All sites and both binomial coefficients in this section are for this \(n\). Trial division costs \(O(D\operatorname{poly}(\log(N+1)+\log(D+1)))\) bit operations. If \(n=1\) the residual is exhausted. If \(n\) is a prime or a power of a single prime, primality tests and integer roots through exponent \(\lfloor\log_2 n\rfloor\) give its complete factorization in polynomial bit time. In the remaining case \(n\) is odd with at least two distinct prime factors. For **each** \(p^a\parallel n\), both \(p>D\) and \(m=n/p^a>D\).

Intersect \([1,n-1]\) with the closed intervals of radius \(2n/D\) centered at
\[
 0,\qquad n/2^j\quad(1\le j\le\lceil\log_2(2n)\rceil).             \tag{2}
\]
For each \(p^a\parallel n\), at least one resulting interval contains an integer \(u\) with \(p\nmid A_n(u)\). Their integer endpoints use ceiling and floor division on the displayed rationals. One may keep only \(2^j\le D\) by enlarging the interval at zero to radius \(3n/D\). Thus \(O(1+\log D)\) intervals suffice after this enlargement, as well as the \(O(\log n)\) family in (2).

We prove a local bound before using \(D\). Write \(u=p^a v\). It suffices to split \(m=v+w\) digitwise in base \(p\) into positive integers whose digits are at most \(P=(p-1)/2\). Then the two binomial coefficients at \(u,n-u\) have valuation zero. For any digit \(c\) of \(m\), the first summand's digit may be any integer in \([\max(0,c-P),\min(c,P)]\), with the second digit set to its complement in \(c\). Digits below position \(j\) of either summand have total value at most \((p^j-1)/2\).

For \(1<m<p\), oddness gives \(3\le m\le p-2\). Choose \(v=(m-1)/2,\ w=(m+1)/2\). Both are positive single digits at most \(P\). The distance of \(u\) from \(n/2\) is \(p^a/2=n/(2m)\).

For \(m\ge p\) let \(h=\lfloor\log_p m\rfloor\ge1\), and call its two highest digits \(d=m_h\ge1,\ c=m_{h-1}\). We find a permitted \(v\) within \(2m/p\) of zero or of \(m/2^j\).

* If \(d>P\), split \(d\) as equally as possible and fill all lower digits by allowed splits. Both summands have a positive top digit. Their difference has size at most \(p^h+(p^h-1)/2\), so \(|v-m/2|<3p^h/4\le 3m/(2p)\).
* If \(d\le P\) is even, split \(d\) exactly in half and \(c\) as equally as possible. The top digit on each side is positive. The difference is at most \(p^{h-1}+(p^{h-1}-1)/2\), giving \(|v-m/2|\le p^{h-1}\le m/p\).
* Suppose \(d\le P\) is odd and \(c\le P\). Set \(v_h=0\). If \(c>0\), set \(v_{h-1}=1\) and split all remaining digits arbitrarily within the allowed intervals. If \(c=0\), set \(v_{h-1}=0\). There must then be a deeper nonzero units digit, since \(p\nmid m\). In particular this branch has \(h\ge2\), and its units split can give \(v_0\ge1\). In both cases \(w_h=d>0\) and \(0<v<3p^{h-1}/2\). This uses the center zero. For \(h=1,d=1\) and \(1\le c\le P\) it chooses exactly \(v=1,\ w=m-1\), including when \(m\) is just above \(p\).
* It remains that \(d\le P\) is odd and \(c>P\). Put \(b=2^{v_2(d+1)+1}\), so \((d+1)/b\) is a half-integer and \(4\le b\le2(d+1)\). Choose \(v_h=\lfloor(d+1)/b\rfloor\), an allowed split with \(w_h>0\). Choose \(v_{h-1}\) nearest to
  \[
                 T=p/2-(p-c)/b
  \]
  in the integer interval \([c-P,P]\). Indeed \(T-(c-P)=(p-c)(1-1/b)-1/2\ge0\) and \(T\le P+1/2\), so the distance is at most \(1/2\). In particular \(v_{h-1}\ge c-P\ge1\). Fill all remaining digits by allowed splits. The identity \((dp+c)/b=p v_h+T\) bounds the discrepancy from the first two positions by \(p^{h-1}/2\). The lower part of \(v\) and the lower part of \(m\) divided by \(b\) both lie in \([0,(p^{h-1}-1)/2]\). Hence \(|v-m/b|\le p^{h-1}\le m/p\). The center \(n/b\) occurs in (2).

Multiplication by \(p^a\) gives distance at most \(2n/p\) when \(m\ge p\), and the single-digit case gave \(n/(2m)\). Both fit the public radius. The intervals are computed from \(n,D\) alone. The digit splits prove occupancy. Finding a failure inside the intervals or obtaining a normalized draw from their failures requires a separate source.
