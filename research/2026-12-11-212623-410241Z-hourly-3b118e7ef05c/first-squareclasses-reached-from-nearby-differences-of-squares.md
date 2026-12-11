# The first squareclasses reached from nearby differences of squares

December 11, 2026

For an odd nonsquare input $N$, choose $x$ close to $\sqrt N$ and put $R=x^2-N$. Every integer $u$ with $u^2\equiv N\bmod |R|$ gives an integer $k=(u^2-N)/R$. When $x$ is a unit modulo $N$, the residue $u/x$ is a known square root of $k$ modulo $N$. Two different roots of the same squareclass can therefore split $N$. We give two counts that apply simultaneously to every first choice of $x$ and every qualifying $u$. One concerns closure against small primes. The second concerns collisions at the same $R$ even when the squareclass is unknown.

## Inputs, cost, and statements

Take $X\le N\le2X$ with $X$ tending to infinity. Write $L=\log X$, $Q=L^{1/4}(\log(2+L))^{3/4}$, and fix $H=\lceil\exp(CQ)\rceil$ with $C>0$. Use positive integers $x$ with $|x-\sqrt N|\le H$. Uniform constants give $0<|R|\le S=C_0\sqrt X H$ on nonsquares. A signed squareclass is a nonzero signed squarefree integer $\Delta$. Each nonzero $k$ has the unique decomposition $k=\Delta h^2$, $h\ge1$. We call $h$ its squarepart parameter. Probabilities about balanced semiprimes below use uniformly counted products of distinct primes in fixed separated intervals of size comparable to $\sqrt X$, with products in $[X,2X]$. Such intervals have order $X/(\log X)^2$ distinct products by the prime number theorem.

* **First values.** Set $T=C_1\sqrt X H^A$ for fixed $A\ge1$, $C_1>0$, and $B=\exp(C_2Q)$ for fixed $C_2>0$. Outside at most $X\exp(-\Omega(L/Q))$ inputs, no attainable $k=(u^2-N)/R$ with $0<|k|\le T$, $k\ne1$, has squarefree part supported on primes through $B$. This includes all CRT choices lifted into $[\sqrt N,\sqrt N+|R|)$. With the larger bound $|k|\le X^\alpha$ for fixed $0<\alpha<1$, the number of inputs having a nontrivial square $k=h^2$ is at most $X^{(1+\alpha)/2+o(1)}$.
* **Two different lifts at one parent.** For every fixed $D>0$, outside an $O(\exp(-DQ))$ fraction of the balanced semiprimes, there is no $x$ for which two distinct positive integers $u_1,u_2$ yield nonzero $|k_i|\le T$ with the same signed squarefree part. This permits the squareclass to depend on $N$ and allows all lifts in the indicated size range. It is a statement about the first parent $x^2-N$. Different parents or more iterations give other tests.

A full factorization of $R$ lets one choose CRT signs using the planted root $x$. An initial gcd with $N$ gives a split if it is proper. For any chosen residue the lift in $[\sqrt N,\sqrt N+|R|)$ satisfies $|k|<2\sqrt N+|R|$. Thus the reduction in [Factoring with factored neighbors in a short window](https://github.com/sashakolpakov/wimmelbilder/blob/dcced784cc6a398debe5cba07bfc67cc9da9e2ff/research/2026-12-11-210935-836811Z-hourly-37bb3ab4ceef/factoring-with-factored-neighbors-in-a-short-window.md) permits an adaptive target-sized collection of exact factorizations of these $k$ and $R$ at half-size bit length. This is an all-input reduction with a remaining conditional factoring problem. We count possible arithmetic values independently of how they are obtained.

## Counting inputs for a fixed integer value

Fix $k\ne1$. Put $t=|k-1|\ge1$, $a=\big||u|-x\big|$ and $b=|u|+x$. Then $a,b>0$ and
\[
                         ab=t|R|.
\]
For each $r=|R|\le S$ the number of ordered positive divisor pairs is $\tau(tr)\le\tau(t)\tau(r)$. The pair $(a,b)$ gives at most two possible $x$, namely $(b\pm a)/2$. Restoring the sign of $R$ determines $N=x^2-R$. Since $\sum_{r\le S}\tau(r)\le S(1+\log S)$, a set $\mathcal K$ of nontrivial signed values can arise on at most
\[
             4S(1+\log S)\sum_{k\in\mathcal K}\tau(|k-1|)                 \tag{1}
\]
inputs. Overcounting signs, shifts and factorizations is harmless. The choices $k=0$ and $R=0$ require $N$ square. The value $k=1$ gives $u=\pm x$.

If $k=h^2$, $2\le h\le X^{\alpha/2}$, the usual elementary bound $\tau(n)=n^{o(1)}$ in (1) proves the square assertion. For completeness, for each fixed $\varepsilon>0$, primes $p\ge2^{1/\varepsilon}$ satisfy $e+1\le p^{\varepsilon e}$ for every $e\ge0$. For the finitely many smaller primes the ratio $(e+1)/p^{\varepsilon e}$ is bounded. This proves the form of the divisor bound used here.

For a more precise weighted count let $W$ be the number of candidate signed $k$ with $0<|k|\le T$, $k\ne1$. Cauchy's inequality bounds the sum in (1) by $O(\sqrt{WT}(1+\log(2T))^{3/2})$. Indeed $\tau(n)^2\le\tau_4(n)$ by comparing exponents at each prime, and summing the ordered four-factor products gives $\sum_{n\le T+1}\tau_4(n)\le(T+1)(1+\log(T+1))^3$. Each $|k-1|$ occurs at most twice.

With $\sigma=1-1/\log B$ the count of positive integers up to $T$ of $B$-smooth squarefree part is at most
\[
          T^\sigma\zeta(2\sigma)\prod_{\ell\le B}(1+\ell^{-\sigma})
          \ \le\ T\exp(-\log T/\log B+O(\log B)),                         \tag{2}
\]
where the product runs over primes. The bound follows by writing the integer as a square times its squarefree part, and using $\ell^{-\sigma}\le e/\ell$. The zeta factor is bounded for large $X$. Both signs cost a factor two. Inserting (2) in (1) proves the first assertion since $ST=O(XH^{A+1})$ and $L/Q$ grows faster than $Q$.

We will also need a bound on large squarepart parameters. At most $O(T/Z)$ nonzero signed integers up to $T$ have $h>Z$, by summing the multiples of $h^2$. Formula (1) and Cauchy's inequality show that the fraction of exceptional integer inputs is at most
\[
                O\big(H^{A+1}(1+L)^{5/2}/\sqrt Z\big).                   \tag{3}
\]
In particular $Z=\exp(C_3Q)$ makes this fraction as small as $\exp(-(D+2)Q)$ for a suitable fixed $C_3$.

## Large primes and small rational residues of a hidden factor

Fix $X$ and positive cutoffs $U,Y$ with $\log U,\log Y=O(Q)$, $Y>2U$. Let $N=pq$ have balanced factors in the stated intervals. Consider any nonzero signed $a,b$ with $|a|,|b|\le U$. We count inputs for which there are an admissible $x$, a prime $\ell>Y$ dividing $R$ to odd order, and
\[
                            b x\equiv a p\pmod\ell.                        \tag{4}
\]
First remove inputs with $p\mid x$ or $q\mid x$ for any such $x$. If $x=jp$, balance bounds $j$ by a constant, and $|q-j^2p|=|R|/p=O(H)$. This gives $O(\sqrt X H)$ pairs, including the interchange of $p,q$. On the remaining inputs $\ell\nmid N$. Write
\[
                    b x=a p+\ell v,\qquad R=\ell w .
\]
Reduction modulo $p$ gives $p\mid \ell v^2-b^2 w$. If this integer were zero, $b^2R=\ell^2v^2$ would be a nonnegative integer square, contradicting the odd valuation of $\ell$ in $R$. If $v=0$, $x=ap/b$ and $|q-(a/b)^2p|=|R|/p=O(H)$. This accounts for $O(\sqrt X H)$ pairs per label. Otherwise $v,w$ are nonzero with
\[
                 |v|\ll U\sqrt X/\ell,\qquad |w|\ll H\sqrt X/\ell .
\]
For fixed $a,b,\ell,v,w$, the nonzero integer $\ell v^2-b^2 w$ has $O(\log X)$ bits, hence at most $O(1)$ prime divisors of size comparable to $\sqrt X$. Each such $p$ determines $x$ and $q$. Counting signed nonzero integers in the two ranges and summing $\sum_{\ell>Y}\ell^{-2}=O(1/Y)$ gives $O(XUH/Y)$ pairs per label. The ranges count positive magnitudes from one, so no endpoint term is needed when one range is empty. Including all labels and either orientation of the factors, the count is
\[
                 O\big(U^2\sqrt X H+ X U^3 H/Y\big).                    \tag{5}
\]

Almost all the inputs have an odd-valuation prime above $Y$ in *every* admissible $R$. To check this, set $a_0=\lceil\sqrt N\rceil$ and $x=a_0+j$ with $|j|\le H+1$. For fixed $a_0,j$ the map $N\mapsto R$ is injective. Apply (2) with cutoff $Y$ and size $S$ to the absolute values, and sum over $O(\sqrt X H)$ choices. For $Y=\exp(C_4Q)$ with fixed $C_4>0$, the exceptional count is $X\exp(-\Omega_{C,C_4}(L/Q))$. This use of the estimate only concerns the original differences of squares.

## Why a collision forces a label

Assume $k_1,k_2$ share their signed squarefree part $\Delta$ at the same $x$. Write $k_i=\Delta h_i^2$, with $h_i\ge1$. Distinct positive $u_i$ imply $h_1\ne h_2$. Remove the exceptional inputs in (3), so that $h_i\le Z$ (also $h=1$ at $k=1$). Define
\[
        E=h_2u_1-h_1u_2,\qquad F=h_2u_1+h_1u_2,\qquad g=h_2^2-h_1^2.
\]
The equations $u_i^2=N+R\Delta h_i^2$ give $EF=Ng\ne0$. From $|u_i|\le\sqrt{2X+ST}$ and the cutoff $Z$ we have $|E|,|F|<N$ for sufficiently large $X$. Thus the two distinct primes $p,q$ divide different factors. After interchanging the primes if necessary, write $E=e p,\ F=f q$, where $e f=g$ and $|e|,|f|\le Z^2$. In particular $2h_2u_1=e p+f q$.

Take a prime $\ell>Y$ dividing $R$ to odd order. After the gcd exclusions above, $p$ and $x$ are units modulo $\ell$, and $u_1\equiv\pm x$ there. Substituting $q\equiv x^2/p$ gives
\[
                    e p^2+ f x^2\equiv\pm2h_2p x\pmod\ell.
\]
Multiplication by $e$ makes the left-hand quadratic factor after transferring the right-hand side. Its two roots in $e p$ are $(\pm h_2+h_1)x$ and $(\pm h_2-h_1)x$ with the same choice of sign. One linear factor vanishes since $\ell$ is prime. This gives (4) with nonzero coefficients of magnitudes at most $U=2Z^2$.

Choose $C_3$ in (3) first, then $C_4$ large enough that $U^3H/Y\le\exp(-(D+2)Q)$. Inequality (5), the odd-valuation-prime estimate and (3) show that the fraction of eligible integer pairs lost is $O(\exp(-(D+1)Q))$ measured against $X$. Dividing by the population of balanced semiprimes costs $O((\log X)^2)$. This proves the second assertion.

A collision on an exceptional input has a direct use. For balanced factors and $h_i\le Z$, the gcds of $E,F$ with $N$ separate $p$ from $q$. More generally, in the indicated first-lift range $h_i\le\sqrt T$ already gives $|E|,|F|\le X^{3/4+o(1)}<N$. Two different parents lead to a different identity, and the small coefficients in (4) need a new argument there. The counts above do not estimate the probability of a collision between different parents or on later generations of the adaptive search.

This proof grew out of the discussion of propagating roots, the same-parent collision criterion, and the alternative divisor-pair count for fixed $k$. The joint first-step restrictions for the original linear and quadratic parity tables are recorded in [Parity relations in a factored neighbor table](https://github.com/sashakolpakov/wimmelbilder/blob/dcced784cc6a398debe5cba07bfc67cc9da9e2ff/research/2026-12-11-210935-836811Z-hourly-37bb3ab4ceef/parity-relations-in-a-factored-neighbor-table.md).
