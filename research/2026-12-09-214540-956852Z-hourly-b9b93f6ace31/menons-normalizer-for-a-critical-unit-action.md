# Menon's normalizer for a critical unit action

Let \(n>1\) be odd and \(L=1+\lceil\log_2n\rceil\). The critical action conditional at a supplied unit projective row has a classical scalar normalizer:
\[
 \frac1{\varphi(n)}\sum_{a\in(\mathbb Z/n)^\times}
                 \gcd(t^2+a,n)=\tau(n),\qquad t\in(\mathbb Z/n)^\times.
 \tag{1}
\]
In particular the left side is the known integer four on the promised family of squarefree semiprimes. Nevertheless, when the input has at least two prime bases, an exact normalized draw from this conditional law gives a proper factor with constant probability. This separates a known scalar normalization from the additional sampling operation. It is not a complexity lower bound, and (1) does not acquire \(\tau(n)\) on arbitrary inputs.

The identity is Menon's identity after a unit change of variable. The original attribution is P. K. Menon, *On the sum \(\sum(a-1,n)[(a,n)=1]\)*, J. Indian Math. Soc. (N.S.) **29** (1965), 155–163. An accessible research-paper statement and this bibliographic attribution appear in [Sury, 2009, Section 1 and reference 1](https://www.isibang.ac.in/~sury/menonfinal.pdf#page=2); [Tóth's survey, Section 3.1 and reference 50](https://arxiv.org/pdf/2110.07271) discusses the original paper. The elementary local proof needed here is given below.

## 1. Removing the supplied row by a unit scaling

At an actual physical generator \((x,y)\) with both coordinates units, put \(t=x/y\bmod n\). Since \(y\) is a unit,
\[
 \gcd(x^2+a y^2,n)=\gcd(t^2+a,n).
\]
The bijection
\[
                 v=a/t^2\pmod n
 \tag{2}
\]
of the unit group gives \(\gcd(t^2+a,n)=\gcd(1+v,n)\). Thus the entire normalized critical action conditional is a unit-scaled copy of the one law
\[
 \mu_n(v)=\frac{\gcd(1+v,n)}{\varphi(n)\tau(n)},
              \qquad v\in(\mathbb Z/n)^\times.
 \tag{3}
\]
Given a draw of \(v\), return \(a=t^2v\), leaving the supplied physical generator unchanged. Conversely, the critical conditional at the public row \((1,1)\) gives (3) directly. These are exact polynomial-bit reductions; they do not use a factor list or a supplied local character.

There is also an exact reduction of the critical joint law. Restrict the [joint action-row law](joint-action-and-projective-row-tilts-through-depth-duality.md) \(\Pi_1(a,z)\propto\gcd(x^2+a y^2,n)\) to the sector with unit coordinates, and write its physical generator as \((ty,y)\). The change of variables \((a,t,y)\leftrightarrow(v,t,y)\) is a bijection on three unit groups, and its weight is just \(\gcd(1+v,n)\). Consequently this restricted law has independent components: \(v\) has law (3), while \(t\) and \(y\) are uniform units. This is a conditional-law identity, not a supplier for the critical joint law. The acquired [same-row refresh](same-row-action-refreshes-and-quadratic-value-preserving-moves.md) operates at exponent two and at whatever other fixed-center exponents have actually been supplied.

## 2. The local table and the exact scalar

Fix \(p^e\Vert n\), and let \(j=\min(v_p(1+v),e)\). Among unit residues \(v\bmod p^e\), the counts and the counts multiplied by their critical weight are
\[
\begin{array}{c|c|c}
 j&\text{number of residues}&\text{weighted mass}\\ \hline
 0&(p-2)p^{e-1}&(p-2)p^{e-1}\\
 0<j<e&(p-1)p^{e-j-1}&(p-1)p^{e-1}\\
 e&1&p^e.
\end{array}
 \tag{4}
\]
The first row excludes the residue classes \(v=0,-1\pmod p\). For positive depth, put \(q=1+v\); every multiple of \(p\) yields a unit \(v=q-1\), giving the other two rows. Their sum is
\[
 \big[(p-2)+(e-1)(p-1)+p\big]p^{e-1}
       =(e+1)\varphi(p^e).
 \tag{5}
\]
CRT multiplies the counts and weights. Since \(\tau(n)=\prod_{p^e\Vert n}(e+1)\), this proves (1) and (3) for every odd \(n\), including all prime powers.

The local depth probabilities under (3) are therefore
\[
 \Pr(j=0)=\frac{p-2}{(e+1)(p-1)},\qquad
 \Pr(j)=\frac1{e+1}\ (0<j<e),\qquad
 \Pr(j=e)=\frac{p}{(e+1)(p-1)}.
 \tag{6}
\]
All higher digits are uniform within the selected stratum. Equations (4)–(6) are proofs of the law and its normalization; obtaining the unknown prime-power labels from them is an additional task.

## 3. A normalized draw is factor-producing even when the scalar is known

At every odd prime power, (6) gives
\[
 \Pr(j>0)\ge\frac12,
 \qquad \Pr(j=e)\le\frac34.
 \tag{7}
\]
The local choices are independent. If \(n\) has two distinct prime bases \(p,q\), the event that the \(p\)-depth is positive and the \(q\)-depth is not saturated has probability at least \(1/8\). On that event
\[
                     1<\gcd(1+v,n)<n.
 \tag{8}
\]
Thus an all-input exact sampler for (3) yields full verified factorization with polynomial overhead: remove powers of two, use primality and perfect-power preprocessing, and recursively split with (8). Conversely, supplied factors give an exact sampler by the rational tables (6) and uniform stratum draws. Each table has at most \(L+1\) entries of polynomial bit length. Unit sampling and the exclusion of one unit class in the depth-zero stratum have polynomial expected cost; the latter has acceptance at least \(1/2\). CRT completes the physical value. This is an all-input conditional equivalence for the normalized draw, not an assertion that supplying \(\tau(n)\) alone factors \(n\).

On a squarefree semiprime, \(\tau(n)=4\) is already supplied by the promise, and (1) requires no numerical query at all. A uniform unit can be sampled exactly without factors, and its weight \(\gcd(1+v,n)\) is evaluated by one gcd. These facts do not turn the weighted normalized law into an acquired draw. The direct rejection rule accepting with probability \(\gcd(1+v,n)/n\) has mean acceptance
\[
                         \tau(n)/n,
 \tag{9}
\]
so it takes \(n/\tau(n)\) mean proposals. Formula (9) is the invoice for this particular implementation, not a lower bound for other samplers.

The distinction concerns the mean relative to the uniform-unit base measure. The raw unnormalized sum in (1) is \(\varphi(n)\tau(n)\); even on a semiprime it is not asserted to be known because \(\tau(n)=4\). Likewise, a conditional draw on an arbitrary subset of actions would require its own normalization or an actual conditional sampler. Neither the critical law nor classical all-input \(L_n[1/4,O(1)]\) factorization follows from the scalar identity.
