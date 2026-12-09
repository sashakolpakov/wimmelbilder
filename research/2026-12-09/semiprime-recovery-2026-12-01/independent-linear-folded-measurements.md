# An exact one-reading factor probability and the incidence of short ratios

For a Blum semiprime \(N=pq\), take independent uniform units \(u\bmod N\) as needed and evaluate
\[
                   D(u)=V_N(2+u^2)-1\pmod N.
\]
Here \(V_n(z+z^{-1})=z^{-(n-1)/2}(z^n-1)/(z-1)\) for odd \(n\). This is the [folded measurement](folded-resultants-and-short-local-ratios.md) for the linear filter \(F(Y)=2+u^2-Y\). Its endpoint is the supplied unit square \(u^2\), so its normalizing Jacobi sign is one. Iterating the two-term recurrence by binary matrix powering costs polynomially many bit operations in \(\log N\). For an unconditional implementation, test a uniform residue by gcd before using it; return any proper divisor and discard zero. The unit probability is bounded below by an absolute constant and, conditional on a unit, the two CRT coordinates are independent and uniform.

## Single reading

Define
\[
 G=\gcd((p-1)/2,(q-1)/2)-1+
 {\bf1}_{v_2(p+1)=v_2(q+1)}\,\gcd((p+1)/2,(q+1)/2).
\]
Conditional on drawing a unit, the exact probability that \(\gcd(D(u),N)\) is proper is
\[
 \rho=\frac{G}{p-1}+\frac{G}{q-1}-\frac{2G^2}{(p-1)(q-1)}.
\]
At \(p\), \(D(u)\) reduces to \(V_q(y)-1\) for \(y=2+u_p^2\). This \(y\) is uniform on the \((p-1)/2\) residues for which \(y-2\) is a nonzero square. It is never \(2\) or \(-2\), the latter because \(p=3\bmod4\). The two roots of \(z+z^{-1}=y\) are distinct inverses. They lie either in the order-\(p-1\) split group or the order-\(p+1\) norm-one group. In the split case \(y-2=(z-1)^2/z\) is a square precisely for \(z^{(p-1)/2}=1\); in the nonsplit case \((z-1)^p=-(z-1)/z\) gives the condition \(z^{(p+1)/2}=-1\). The shared elements \(1,-1\) are excluded. Each admissible \(y\) has two \(u_p\) and two \(z\), so counting admissible \(z\) gives the numerator of a probability with denominator \(p-1\).

Write \(m=(q-1)/2\), which is odd. Direct multiplication shows
\[
 V_q(y)=1\quad\Longleftrightarrow\quad (z^m-1)(z^{m+1}+1)=0 .
\]
In the split square subgroup, of odd order, only the first factor can vanish. Its root count excluding \(1\) is \(\gcd((p-1)/2,m)-1\). Every nonsquare in the nonsplit group has full 2-primary order. Therefore only \(z^{m+1}=-1\) can hold there, and it requires \(v_2(p+1)=v_2(q+1)\). When the valuations agree, the count is \(\gcd((p+1)/2,(q+1)/2)\): the full two-part allows \(2^{v_2(p+1)-1}\) choices and the odd part contributes the gcd of the odd parts. This proves the local probability \(G/(p-1)\). Reversing the primes and using independence gives the formula.

For \(p<q\), both gcd terms are at most \((q-p)/2\), so \(G\le q-p-1\) and \(G/(q-1)\le1/2\) since also \(G\le p-1\). Consequently \(\rho\ge G/(2(p-1))\). Quarter-cost retries suffice if \(G/(p-1)\ge\exp(-O(Q_N))\). The conditional probability is zero when \(\gcd(p-1,q-1)=2\) and the two \(v_2(\ell+1)\) are unequal. This is a particular quadratic order test; its favorable shared-factor regimes also appear in the [earlier public-exponent method](public-exponents-in-quadratic-norm-groups.md).

## Two independent readings

The full value provides more possibilities than a zero test. For \(k\in\mathbb F_p\setminus\{0,1,-1\}\) we have the uniform bound
\[
                    \Pr[V_q(2+u_p^2)=k]\ll p^{-1/2}.                   \tag{1}
\]
Work in either cyclic group of order \(n=p\pm1\) and write \(U=z^m\). On the indicated level set,
\[
 z=g(U)=\frac{1-kU}{U(U-k)}.
\]
Here \(U\ne0,k,1/k\), using \(k^2\ne1\) and \(z\ne0\). Take \(L=\lceil\sqrt n\rceil\); among \((L+1)^2\) pairs with both coordinates between zero and \(L\), two have equal \(i+mj\bmod n\). Their difference gives \((i,j)\ne(0,0)\) with \(|i|,|j|\le L\) and \(i+mj=0\bmod n\). Thus \(g(U)^i U^j=1\). For \(i\ne0\) the rational function on the left has nonzero order at \(U=1/k\), and for \(i=0\) it is the nonconstant monomial \(U^j\). Its degree as a map is at most \(2|i|+|j|\), also for negative exponents (count the poles of the product). There are at most \(3L\) possible \(U\), each determining exactly one \(z\). Summing over both groups and dividing by \(p-1\) proves (1).

Take distinct prime pairs in \([Y,\sqrt2Y]\), with \(Y\) sufficiently large. The value zero of \(V_q\) is impossible since it would require a nontrivial \(q\)-th root in a group of order \(p\pm1\); neither even order in this interval can be a multiple of \(q\). The two levels \(V_q=\pm1\) together require \(z^{q-1}=1\) or \(z^{q+1}=1\), by the displayed factorization and its sign-reversed version. Their combined mass at \(p\) is at most
\[
                 e_p=\frac{\sum_{\sigma,\tau\in\{-1,1\}}
                          \gcd(p+\sigma,q+\tau)}{p-1}.                  \tag{2}
\]

Compute two readings \(D_1,D_2\) from independent unit draws. For \(D_2\) a unit examine \(x=D_1/D_2\bmod N\). Without renormalizing by the unit-denominator event, the probability that \(x\bmod p\) equals some rational of height at most \(H<p\) is at most
\[
                  O((1+H)^2/\sqrt p)+e_p .
\]
Indeed fix the entire denominator draw; discard it if unusable. The numerator at \(p\) would have to take one of at most \((2\lfloor H\rfloor+1)\lfloor H\rfloor\) values. Apply (1) to the generic values and charge (2) only once. This also bounds the more restrictive event in which the fraction separates the two primes. A proper denominator gcd or an optional numerator gcd is covered by the exceptional levels of the respective draw. A proper gcd during the raw unit draws costs probability \(O(1/p+1/q)\) per pair; repeated zero draws change this by at most a constant factor.

Give distinct balanced Blum pairs equal weight. For each choice of signs,
\[
 \sum_{p,q}\gcd(p+\sigma,q+\tau)
 \le\sum_{d\le 2Y+2}\varphi(d)\,O((Y/d+1)^2)
 =O(Y^2\log Y).
\]
This follows by counting all integer pairs in the corresponding congruence classes. There are \(\gg Y^2/\log^2Y\) prime pairs by the prime number theorem for \(3\bmod4\). Hence the one-reading proper-factor probability averages \(O(\log^3Y/Y)\), including the raw gcd. For \(H\le N^\alpha\), the combined two-reading short-ratio event at either prime and the listed direct gcd events have average
\[
                O_\alpha(Y^{4\alpha-1/2}+\log^3 Y/Y).
\]
For any fixed \(\alpha<1/8\) even \(\exp(O(Q_{2Y^2}))=Y^{o(1)}\) fresh pairs leave a power saving. The estimate also applies by union to all ordered pairs from that many independent draws, before postselection. This tests the stated short-ratio success criterion using full values. Other incidental factors found by a rational-root algorithm, filters chosen from the actual values, and correlations introduced when acquiring the second reading are outside this bound. No all-input factoring rate follows.
