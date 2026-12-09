# One outside symbol for a local Menon zero count

Let \(n=pq\) for two distinct odd primes \(p<q\), with only \(n\) supplied. Choose one uniform divisor \(m\mid n\), put \(d=n/m\), and draw \(J\ge1\) independent words of the form \(du\) conditional on this divisor. Each \(u\) is uniform modulo \(m\) subject to \(\gcd(du-1,n)=1\). Let \(C\) count the zeros. Given binary integers \(0\le a\le b\le J\), return the integer \(C\) for \(a\le C\le b\), and the *same* symbol \(\bot\) on either side of the window. Write \(w=b-a+1\) and \(L=\lceil\log_2(2n(J+1))\rceil\).

This output has an exact sampler of expected bit cost
\[
 \operatorname{poly}(L)\left(1+\sqrt{nw/(J+1)}+J/n\right).
 \tag{1}
\]
In particular, at \(J=n\) every prescribed singleton observation \(1_{C=h}\), including at zero and at \(n\), costs polynomial expected bit work. A window of any width at that horizon costs \((1+\sqrt w)\operatorname{poly}(L)\). The proof also gives a location-sensitive improvement for the two singleton-prime grids. The [central-window sampler](central-zero-count-windows-on-a-semiprime-menon-grid.md) can distinguish the two outside events in its stated central range. The [factor receiver](factoring-from-a-binary-zero-count-on-one-menon-grid.md) uses oriented threshold bits across a search range.

## Turning a count window into a cofactor interval

Use two fair bits to choose the role \(m=1,p,q,n\), designating the smaller or larger prime without its numerical value. The four grid sizes \(B_m\) are \(1,p-1,q-1,\varphi(n)\), respectively. Every grid contains zero once, so \(C\mid m\sim\operatorname{Bin}(J,1/B_m)\). For \(m=1\) the count is \(J\).

For a singleton-prime role take \(J\) conceptual independent uniform points in \([0,1)\), with order statistics \(U_{(r)}\). The count is the number at most \(1/B_m\). Put \(U=U_{(a)},\ V=U_{(b+1)}\), using deterministic endpoints \(U_{(0)}=0\), \(U_{(J+1)}=1\). The singleton grids have \(B_m>1\); thus the count belongs to the window exactly when \(U\le1/B_m<V\), up to a null event of equality at a random cut. With \(K(z)=\min(n,\lfloor1/z\rfloor)\) and \(K(0)=n\), the candidate prime values \(v\) are all contained in the integer interval
\[
     v_{\rm lo}=\max(3,K(V)+2),\qquad v_{\rm hi}=\min(n,K(U)+1).
\]
For a prime divisor in the designated role, membership in this interval is equivalent to membership of the count in the window. An empty interval gives \(\bot\). Otherwise a cofactor \(c=n/v\) must lie in
\[
 \left[\left\lceil\frac{n}{v_{\rm hi}}\right\rceil,
       \left\lfloor\frac{n}{v_{\rm lo}}\right\rfloor\right]
 \ \subseteq\ \left[\frac{nU}{1+U},\frac{nV}{1+V}\right].
 \tag{2}
\]
Indeed \(v_{\rm hi}\le1+1/U\) when \(U>0\), and \(v_{\rm lo}>1+1/V\) in every nonempty case. Integer rounding in the interval on the left moves both endpoints inward. Because \(z/(1+z)\) has derivative at most one, (2) contains at most \(1+n(V-U)\) integers.

Let \(M\) be the number of integers in the left interval of (2). Search them for a nonunit modulo \(n\). A nonunit gives the complete factorization: every scanned integer lies between 1 and \(n/3\). If none occurs, the desired cofactor is absent, so return \(\bot\) regardless of which side contains the true count. For \(M\ge1\), choose \(s=\lceil\sqrt M\rceil\). Form \(\prod_{i=0}^{s-1}(x+i)\bmod n\) and evaluate it at the starts of the full blocks of \(s\) consecutive sites by fast polynomial multiplication and monic remainder trees. Inspect the entries of any full block with nonunit product, even when its product is zero modulo \(n\); test the final partial block directly. This costs \(O((1+\sqrt M)\operatorname{poly}(L))\) bit work. [Pollard–Strassen block search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

The order-statistic means, including our deterministic endpoints, give \(\mathbb E(V-U)=w/(J+1)\). Jensen's inequality gives expected singleton-role work \(O((1+\sqrt{nw/(J+1)})\operatorname{poly}(L))\), including the implementation below. Even a nonunit found incidentally during the scan permits an exact decision and completion on the same ranks.

## Implementing and completing the shared ranks

Starting with \([0,1)\) of population \(J\), divide each needed dyadic cell into two halves. For population \(N\), use one \(\operatorname{Bin}(N,1/2)\) count for the left and its complement for the right, retaining both populations. Descend along the two rank paths using the same splits in common cells. A path can stop once \(K\) agrees at both endpoints of its cell. The deterministic endpoint ranks need no path. Each genuine rank has density \(J\Pr[\operatorname{Bin}(J-1,z)=r-1]\le J\). Ambiguity after depth \(k\) puts it within \(2^{-k}\) of one of at most \(n+1\) fixed cuts. The resulting \(O(nJ2^{-k})\) tail for either rank gives polynomial expected bit work for the paths, including exact endpoint comparisons. [Binary-sized binomial sampling](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

Given a verified factorization, identify \(v\) for the original role and check its membership in the candidate interval. If it belongs, sum the populations of all retained leaves below \(1/(v-1)\). In the one leaf \([l,r)\) whose interior contains the threshold, if any, add a binomial draw of its population with parameter \((1/(v-1)-l)/(r-l)\). This gives the exact count because points remain uniform within their leaves given the exposed populations. The decision to scan and its result depend only on those populations and \(n\). When a cut is a leaf boundary the complete leaves suffice. The remaining rational parameter takes \(O(L+k)\) bits at maximum depth \(k\). This construction also works when one or both ranks are deterministic.

## The full-divisor role

For \(m=n\) an independent thinning construction draws the full binomial count in \((1+J/n)\operatorname{poly}(L)\) expected bit work. Set \(y=\varphi(n)/n\ge(1-1/3)(1-1/5)=8/15\). A uniform residue followed by a gcd gives an independent \(y\)-coin. To simulate a coin of mean \((1/4)/y\), race a fair choice of a \(1/4\)-coin or a \(y\)-coin until the chosen coin succeeds. The first type wins with probability \(z=(1/4)/(1/4+y)\). Its odds \(z/(1-z)=(1/4)/y\le15/32\) are realized by the [fixed-gap odds walk](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin) with constant expected coin count and auxiliary bit work. The race also has constant expected length. Now draw \(N\sim\operatorname{Bin}(J,4/n)\) and keep each of those \(N\) successes with a fresh odds coin. The retained count is \(\operatorname{Bin}(J,1/\varphi(n))\), and \(\mathbb E N=4J/n\). Apply the requested observation to that count. This establishes (1).

## A search bound sensitive to the count rank

For \(a\ge1\) the two singleton roles also admit a combined expected-work bound of
\[
 \operatorname{poly}(L)\left(1+\sqrt J\sum_{r=a}^{b} r^{-3/2}
                       +\sqrt{n/J}\sum_{r=a}^{b} r^{-1/2}\right).
 \tag{3}
\]
Here one searches for the larger factor \(q\ge\sqrt n\). In the larger-prime role intersect the candidate interval for \(v\) with \([\sqrt n,n]\). In the smaller-prime role use its cofactor interval (2) intersected with the same range. For any resulting interval \([l,r]\), cover it by integer centers with local radius at most \(\sqrt q/16\) at a target \(q\) and with coverage guaranteed there. Explicitly, split into dyadic bands \([T,2T)\) and use centers spaced by \(\lfloor\sqrt T/32\rfloor\), covering the clipped endpoints as well. Finitely small \(n\) use trial division so widths can be taken positive. Each center costs polynomial bit time by the [linear-polynomial approximate-divisor lemma](semiprime-factorization-from-constant-accuracy-long-window-densities.md#completing-the-approximate-divisor), with all outputs verified. On a band the number of centers is \(O(1+(r'-l')/\sqrt T)\), for clipped endpoints \(l',r'\), and \((r'-l')/\sqrt T\ll\sqrt{r'}-\sqrt{l'}\). Summing costs \(O((L+\sqrt r-\sqrt l)\operatorname{poly}(L))\). If there is no verified hit the designated prime cannot be a candidate. A hit permits the same grid completion as above.

For the larger role, the square-root span is at most \(U^{-1/2}-V^{-1/2}\): the function \(x\mapsto\sqrt{1+x^2}\) is 1-Lipschitz for \(x\ge0\). For the smaller role (2) bounds it by \(\sqrt n(\sqrt V-\sqrt U)\), using the 1-Lipschitz map \(x\mapsto x/\sqrt{1+x^2}\). To take expectations write \(M_r(t)=\mathbb E U_{(r)}^t\). The beta integral gives \(M_{r+1}(t)=(1+t/r)M_r(t)\) for \(t=\pm1/2\), including \(r=J\) with \(M_{J+1}(t)=1\). For \(r\ge2\), \(M_r(-1/2)\le\sqrt{J/(r-1)}\) by the inverse first moment and Cauchy–Schwarz. For \(r=1\), the recurrence yields \(M_1(-1/2)=2M_2(-1/2)\le2\sqrt J\), also when \(J=1\). Finally \(M_r(1/2)\le\sqrt{r/(J+1)}\). Telescoping these two half-moments proves (3), without a concentration assumption on either endpoint.

The deterministic block search and the lattice searches can be interleaved on the realized intervals, stopping on the first verified split or completed exclusion in the appropriate role. Thus the better of their expected-work bounds applies; the sums in (3) need not be evaluated or enumerated. The full-divisor branch retains its separate cost above. The singleton and interval constructions were developed in joint discussion.
