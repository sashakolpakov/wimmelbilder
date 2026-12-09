# Hidden unit strides in conditioned centered-sum decisions

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(b=2^{-\lceil\log_2(4L)\rceil}\), and \(e_n(x)=\exp(2\pi i x/n)\). Write \(f\) for the relative-uniform density of the centered sum with Fourier coefficients \(b^{a(k)}\) on the CRT addresses \(k\) taking values \(0,2,-2\) at the whole prime powers of \(n\). The exponent \(a(k)\) counts its nonzero local labels. The product formula gives \(1/2\le f\le2\) and \(S=\sum_k b^{a(k)}<2\). The exact centered-digit realization and fixed-stride child law are given in [the uniform-address score construction](mixed-fourier-frequencies-from-uniform-address-scores.md) and [wide-parent conditional decisions](wide-parent-conditional-bits-of-the-centered-sum.md).

Draw a fresh uniform unit \(u\bmod n\). Given \(u\), draw a site of density \(f\) **conditioned on its parent** \(I(u)\), and report membership in \(C(u)\subseteq I(u)\). Both are progression intervals of fixed lengths \(H,h\) with \(1/3\le q=h/H\le2/3\). Their respective strides are \(d_Iu,d_Cu\), with \(d_I,d_C\) fixed public units. They may have different offsets computed from \(u\). Assume the progression lists are injective, sampled and tested with polynomial bit work. One may also report the label of \(u\) under a public partition with \(D\) nonempty classes and polynomial-time membership. The stride is otherwise hidden.

Let \(F(n)\) bound the expected bit cost of a fresh verified complete factorization. The joint label and child bit have an exact sampler with expected cost at most
\[
 D\,\operatorname{poly}(\text{input bits})+
 \min\!\left(1,\ O\!\left(\frac{D(L+1)(1+\log(2H))}{H}\right)\right)F(n).       \tag{1}
\]
The classes need no cardinality oracle. For the bit alone take \(D=1\). In particular, for \(D=\operatorname{poly}(L)\) and \(H\ge n^\epsilon\) with fixed \(\epsilon>0\), (1) gives polynomial expected bit work using the rigorous \(F(n)=n^{o(1)}\) bound. [Lenstra and Pomerance, Section 10](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)

## A frequency proposal with a small uniform bound

Write \(\mu(u)=H^{-1}\sum_{x\in I(u)}f(x)\), let \(P(u)\) denote the conditional probability of the child, and put
\[
 T_k(u)=H^{-1}\left(\sum_{x\in C(u)}e_n(kx)-q\sum_{x\in I(u)}e_n(kx)\right).
\]
Then \(T_0=0\) and \(P(u)-q=\sum_k b^{a(k)}\Re T_k(u)/\mu(u)\). For a class \(B\) of units let \(\rho=\Pr(u\in B)>0\), \(P_B=\mathbb E[P(u)\mid u\in B]\), and \(\delta_B=\rho(P_B-q)\).

After factoring, the following signed random variable \(V_B\) has mean \(\delta_B\). Draw \(k\) with probability \(b^{a(k)}/S\) by independent local choices with weights \(1,b,b\). Return zero when \(k=0\), the only case \(n/\gcd(k,n)=1\). Choose the child or parent term with probability \(1/2\) each. For the selected progression \(J(u)\), write \(d\) for its public stride multiplier, \(\alpha_J=1\) for the child or \(-q\) for the parent, and \(\Phi_J=H^{-1}\sum_{x\in J(u)}e_n(kx)\).

Put \(g=\gcd(k,n),\ v=n/g>1\). Under the original stride law, \(r=[d(k/g)u]_v\) is uniform on the units modulo \(v\). The geometric sum satisfies
\[
 |\Phi_J|\le\min(1,v/(2H\|r\|_v))\le w(r),\qquad
 w(r)=\min\{1,v/(H2^{\lfloor\log_2\|r\|_v\rfloor})\}
\]
for nonzero \(r\), where \(\|r\|_v\) is least absolute distance. Draw \(r\) from **all nonzero residues** modulo \(v\) with probabilities \(w(r)/Z_v,\ Z_v=\sum_{r\ne0}w(r)\). Signed dyadic distance bins give counts, weights, their rational sum and the draw in polynomial bit work. Return zero on a nonunit \(r\). Otherwise lift it to a uniform unit \(u\bmod n\) in the specified fiber. Each prime power of \(v\) fixes its local \(u\) uniquely and the remaining prime powers receive independent uniform units. This uses the factorization already opened. Return zero if \(u\notin B\).

Independently given this \(u\), sample \(t\in I(u)\) with weights \(f(t)\) by uniform proposals accepted with probability \(f(t)/2\). Draw a bit \(J_0\) of probability \(1/(2f(t))\). Then \(\mathbb E[2J_0\mid u]=1/\mu(u)\). Output
\[
             V_B=4S J_0\,\alpha_J\,\frac{Z_v}{\varphi(v) w(r)}\,\Re\Phi_J .
\]
The importance ratio restores the uniform unit law of \(r\) including the zeroed nonunit proposals. The factor two for the choice between sums restores their difference, and the draw of \(k\) restores the Fourier coefficients. This proves the mean assertion, including for offsets determined by \(u\).

For each \(j=\|r\|_v\ge1\), \(w(r)\le\min(1,2v/(Hj))\). Summing the initial constant segment and then the harmonic tail gives \(Z_v\le 8v(1+\lceil\log_2(2H)\rceil)/H\). If \(H>v\) use the harmonic sum only up to \(v\). If \(H\le v\), split at \(2v/H\). Also \(v/\varphi(v)\le\omega(v)+1\le L+1\), by comparing the \(i\)-th distinct prime to \(i+1\). Thus a public rational envelope is
\[
              |V_B|\le A=\frac{64(L+1)(1+\lceil\log_2(2H)\rceil)}{H}.            \tag{2}
\]
The cost of one draw of \(V_B\) after factoring is polynomial. In particular \(w(r)\ge1/H\), and the geometric denominator at nonzero frequency has modulus at least \(4/n\). Finite products, angles and the real output can be evaluated with enough guard bits for absolute error \(2^{-j}\) in polynomial work in the input length and \(j\). All probability comparisons below use independent uniform binary fractions with successively refined enclosures. The \(O(2^{-j})\) probability of ambiguity pays their refinement costs, including at probabilities zero and one.

## Averaging without computing class sizes

For the hidden bit alone, set \(\theta=\min(1,3A)\). On a missed gate output a \(q\)-coin. If \(\theta<1\), on a hit factor and output a coin of probability \(q+V/\theta\), using \(B\) equal to all units. The envelope ensures validity and the mixture gives \(\mathbb E_u P(u)\). At \(\theta=1\) simply factor, draw the fresh uniform stride and run the conditioned parent experiment. For a supplied class with known positive \(\rho\), take \(\theta=\min(1,3A/\rho)\), use \(V_B/(\theta\rho)\) instead, and at \(\theta=1\) draw a uniform stride in the class by rejection.

For a partition whose class sizes are unknown, first draw a uniform unit \(u_0\) by gcd rejection, report its label \(B\), and keep \(u_0\) private. Put \(c=1/24,\ \eta=\min(1,32A)\). Repeat a race until one of its two events occurs. In each round open the factorization gate with probability \(\eta\). On tails draw a fresh uniform unit and stop with a \(q\)-coin if its label is \(B\). The gate opens with probability
\[
                 \theta_B=\eta/[\eta+(1-\eta)\rho].
\]
This quantity is used only in the proof. On the expensive branch the required mean is
\[
       q+\delta_B/(\rho\theta_B)=P_B+(1-\eta)\delta_B/\eta .                    \tag{3}
\]

To realize (3), with probability \(2c\), output a coin of probability \(1/2+(1-\eta)V_B/(2c\eta)\), valid by (2) and the choice of \(\eta\). With complementary probability use \(u=u_0\). Conditional on its label and an open gate, \(u_0\) is still uniform in \(B\), since the race used only the label and fresh randomness. At this fixed stride generate a bit of mean \((P(u)-c)/(1-2c)\) as follows. Propose a fair label \(i=0,1\) for the complement or child, with relative sizes \(q_0=1-q,\ q_1=q\). Draw \(t_i\) uniformly in that part and a separate \(t_I\) uniformly in the parent. Uniform rejection from the parent can select the complement in at most three expected attempts. Accept the proposed label with probability
\[
                         [q_i f(t_i)-c f(t_I)]/2 .
\]
On a rejection redo the entire fair-label proposal at the **same** stride. Its score before division by two lies between \(1/6-2c>0\) and \(2\). The expected scores for the two labels are their respective \(f\)-masses divided by \(H\), each minus \(c\mu(u)\). Normalization gives the stipulated transformed mean. Averaging over \(u\in B\) and mixing the two branches gives (3) exactly. The gate race then returns \(P_B\).

A class of probability \(\rho\) takes \(1/[\eta+(1-\eta)\rho]\) expected gate rounds. Under the initial random label, the mean is at most \(2D\), considering \(\eta\le1/2\) and \(\eta>1/2\) separately. Uniform unit generation costs at most \(L+1\) ordinary trials. Finally \(\sum_B\rho\theta_B\le\min(1,2D\eta)\), giving (1).

The normalization in this experiment is performed at the drawn stride before averaging. Any one-stage specifications may depend on previous reported history if the new stride is conditionally fresh and uniform and the stated per-stage bounds hold. The sampler returns the label and the bit. Repeating it with a newly chosen hidden representative after a bit would change the law of several bits intended to share one stride. A partition into individual units has \(D=\varphi(n)\) and carries that cost in (1).
