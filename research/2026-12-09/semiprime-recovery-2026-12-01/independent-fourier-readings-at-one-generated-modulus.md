# Independent Fourier readings at one generated modulus

Let \(H,X,s\) be positive integers, \(X\ge H\), and let \(N\ge3\) be the input. Choose an integer \(D\) uniformly in \([X,2X)\), take \(s\) independent original Fourier pairs, and condition jointly on \(D\mid k_i,\ k_i\ne0\) for every pair. There is an exact sampler for this experiment. It outputs \(D\), all factored rows \(h_i\), and the signed quotients \(t_i=k_i/D\) with their complete factorizations. Write \(u_D=\Pr(k\ne0,D\mid k)\) in the original pair law. The generated \(D\) has weight \(u_D^s\). Given that value the \(s\) pairs are independent samples from its nonzero conditional distribution.

Put \(L=1+\lfloor\log_2 H\rfloor\) and \(m=2^s-s-1\). The expected number of proposals is at most
\[
             (4L)^m C^s(1+H^s/X)                                      \tag{1}
\]
for an absolute \(C\). Each proposal has expected bit cost polynomial in \(2^s,s,\log(2NHX)\) with an absolute polynomial exponent. In particular, for \(n=\lceil\log_2(2N)\rceil\), \(H\le\sqrt N\), choose \(s\ge2\) as large as \(2^s\le(n/\log n)^{1/4}\) permits and set \(X=H^s\). For sufficiently large \(n\) this gives \(\Theta(\log n)\) independent same-modulus readings in classical expected \(L_N[1/4,O(1)]\) work. The cost includes generating the common modulus under the indicated law. [Single-reading sampler and notation](exact-sampling-of-nonzero-angular-multiples.md)

## A proposal for the spatial rows

For each nonsingleton subset \(S\subseteq\{1,\ldots,s\}\) propose a factored positive integer \(d_S\) independently. Use a fair mixture of two samplers. The first chooses one of the \(L\) dyadic intervals \([2^e,2^{e+1})\), \(0\le e<L\), uniformly and draws a uniform factored integer there. The second chooses a block \((bH,(b+1)H]\) with probability \(2^{-b-1}\) and draws a uniform factored integer in the block. Thus \(p_d\), the unconditional probability of an integer \(d\), is a known rational. It satisfies
\[
 p_d\ \ge\ (4Ld)^{-1}
       \exp[-(d/H)\mathbf1_{\{d>H\}}].
\]
For each \(i\) set \(a_i=\prod_{S\ni i}d_S\) over the proposed nonsingletons. Put \(B_i=\lceil H/a_i\rceil\). In geometric blocks of length \(B_i\) with the same probabilities, choose uniform factored \(j_i\) independently and set \(h_i=a_i j_i,\ x_i=h_i/H\). The proposal for \(j_i\) is at least \((a_i/(4H))e^{-2x_i}\). For \(a_i\le H\), use \(B_i\le2H/a_i\) and the block index at most \(x_i\). For \(a_i>H\), \(B_i=1,\ j_i\le x_i\), and \(a_i/H\le x_i\) gives the bound.

Use the supplied factorizations to compare all proposed components with the following unique decomposition of the row tuple. For every prime \(\ell\) and exponent level \(e\ge1\) occurring in the tuple, form \(S=\{i:\ell^e\mid h_i\}\) and put one copy of \(\ell\) in component \(S\). Require the resulting nonsingleton components to be exactly the proposed \(d_S\) and the singleton components to equal the \(j_i\). Restart otherwise. Every row tuple has exactly one surviving representation. In that representation
\[
 J=\frac{\prod_i h_i}{\operatorname{lcm}(h_1,\ldots,h_s)}
   =\prod_{|S|\ge2}d_S^{|S|-1}
   =\frac{\prod_i a_i}{\prod_{|S|\ge2}d_S}.
\]
For the large shared factors one has \(\sum_{d_S>H}d_S\le\sum_i a_i\). Assign each of them to one index in its set. For any list of integers at least two, its product dominates its sum when the list is nonempty. Hence the sum assigned to \(i\) is at most \(a_i\). The unconditional subprobability \(q(\mathbf h)\) of proposing and keeping this row tuple is the product of the rational masses \(p_{d_S}\) and the \(j_i\) masses. The preceding inequalities give
\[
 q(\mathbf h)\ \ge\ (4L)^{-m}4^{-s} H^{-s} J
                    \exp[-3\textstyle\sum_i x_i].                    \tag{2}
\]

## A single common modulus

Given these rows, independently generate \(t_i\ne0\) with conditional mass \(g_i/(2\zeta(2)\Theta_{h_i}t_i^2)\), \(g_i=(h_i,t_i)\), as in the single-reading proof. Independently generate \(r_i\bmod h_i\) by its true Fourier residue law. Solve the simultaneous congruences \(t_iD\equiv r_i\bmod h_i\). A compatible system gives one class of stride \(T=\operatorname{lcm}(h_i/g_i:i\le s)\). Count its \(b\) members in \([X,2X)\) and select \(D\) uniformly among them. An incompatible or empty system restarts. The overlap factor
\[
 J'=\frac{\prod_i(h_i/g_i)}{T}\le J
\]
because at every prime the sum of the exponents minus their maximum is nondecreasing in each coordinate. In particular \(b\le 1+XJ'/\prod_i(h_i/g_i)\).

Write \(S_h=A_h^2\varphi(h)/h\) for the unnormalized row mass, and \(w_{h,k}\) for the original unnormalized joint mass. After the CRT step the ratio of \(\prod_i w_{h_i,Dt_i}\) to the proposal subprobability is
\[
 B=\frac{b}{3^s q(\mathbf h)D^{2s}}
       \prod_i\frac{\Theta_{h_i}S_{h_i}h_i^2\sin^2(\pi r_i/h_i)}{g_i}.
\]
Use \(\Theta_h S_h\le A_h^2\) and split \(b\) into the two terms of its bound. This gives
\[
 B\le \frac{\prod_i A_{h_i}^2}{3^s q(\mathbf h)}
       \left(\frac{\prod_i h_i^2}{X^{2s}}
                   +\frac{J\prod_i h_i}{X^{2s-1}}\right).
\]
For \(j=1,2\) the explicit row profile satisfies \(x^j e^{3x} A(x)^2\le4\). On \(x\le1\) use \(A(x)^2=x(1+x)^2e^{-2\pi(x+1/x)}\); on \(x\ge1\) the expression is at most \(4x^5e^{-3x}\le4\). By (2) and \(J\ge1\), a common rational upper bound is
\[
 E=(4L)^m8^s\,\frac{H^{2s}}{X^{2s-1}}(1+H^s/X).
\]
Keep the tuple with probability \(B/E\). Its unnormalized total target mass satisfies
\[
 M_s=X\mathcal T^s\,\mathbb E_D u_D^s
      \ge X\mathcal T^s(\mathbb E_D u_D)^s
      \ge c^s H^{2s}/X^{2s-1}
\]
by Jensen's inequality and the uniform one-reading bounds \(\mathcal T\asymp H,\ \mathbb E_Du_D\asymp H/X^2\). The mean proposal count \(E/M_s\) satisfies (1). Factoring the target weight into \(s\) identical one-reading laws at fixed \(D\) proves the conditional independence. [Uniform alias-mass bounds](random-angular-divisibility-and-zero-label-recovery.md)

To output each quotient factorization, retain the prime exponents of the divisor sampled from \(h_i\). Factor its independent multiplier \(v\) by trial division and merge the two lists. The bit cost of trial division is \(O(\sqrt v\,\operatorname{poly}(\log(2v)))=O(v^{3/4})\), and \(\mathbb E[v^{3/4}]=\zeta(5/4)/\zeta(2)<\infty\). This costs bounded expected work per multiplier on a raw proposal and preserves the exact output law. All factored interval draws in a block of index \(b\) cost \(b+1\) uniform factored-integer calls in expectation. The dyadic intervals cost at most two on average by prefix rejection. The \(m+s\) geometric block indices and \(s\) inverse-square magnitude indices have fixed moments of every order for their bit-length costs. Products and merged prime factorizations have total bit length bounded by a polynomial in \(2^s,s,\log(2NHX)\) and the sum of the drawn block and shell indices. For instance \(\log a_i\) is at most the sum of the shared component lengths. Level sets can be formed directly from those exponents, and CRT operations have bit length bounded by the sum of the row lengths and \(\log(2X)\). The same bounds cover the rational masses and the log of their inverses, including powers of two from geometric blocks. Compute the acceptance coin with certified enclosures and independent bits. Each of the \(s\) real profile or sine factors is bounded by four and an additive enclosure for the product costs at most \(O(s+\log(2s))\) extra bits beyond the rational prefactor guards. A very small exponential can be enclosed directly at the required precision. The probability of needing another absolute precision bit beyond \(v\) is \(O(2^{-v})\). All cited polynomial bit bounds therefore have absolute exponents and include rejected proposals. For the stated growing \(s\), \(m\log(4L)=O(n^{1/4}(\log n)^{3/4})\) and \(\log X=s\log H\). This proves the expected work claim.

## What information the records contain

For **every** composite input at the dyadic height of its smallest prime, \(z=\Pr(k=0)\gg1/H\). The elementary \(|c_h|\le h\) and squared-sinc bound give \(\Pr(k=j)\ll H^2/j^2\) for every \(j\ne0\), by summing \(h^4 W(h/H)^2\ll H^5\) in total and dividing by \(\mathcal T H^2\). Consequently \(u_D/z\ll H^3/D^2\). For \(s\ge2,\ D\ge H^s\), the full mask allowing the zero label has proper spatial gcd probability \(1-O(1/H)\) at **each** such \(D\), with a positive absolute lower bound also at bounded heights from \(g/(z+u_D)\) where \(g=\Pr(k=0,\ 1<(h,N)<N)\gg z\). This conclusion survives the generated-key law proportional to \(u_D^s\). [Full-mask reduction](factor-mass-at-generated-angular-moduli.md)

For balanced odd semiprimes at their matched height \(H\le p<2H\), one may restrict the generated modulus to \((D,N)=1\). The one-seed unit-pool bound gives \(\mathbb E_D[u_D\mathbf1_{(D,N)=1}]\gg H/X^2\). Jensen applied to this nonnegative variable shows that rejecting the other moduli preserves (1), with a possible change of the absolute \(C\). Consider the gcd of each presented label with the input. For either \(p\) or \(q\), denoted by \(\ell\), the one-seed proof gives a fixed-unit-modulus unnormalized spatial hit mass \(b_D\ll D^{-2}\). Put \(m_D=\mathcal T u_D\). Under uniform unit moduli \(\mathbb E m_D\gg H^2/X^2\) and \(\mathbb E m_D^s\ge \mathbb E m_D\,\mathbb E m_D^{s-1}\) by nonnegative covariance of increasing powers. In the unit tuple pool the spatial union bound is therefore
\[
    s\,\frac{\mathbb E[b_D m_D^{s-1}]}{\mathbb E m_D^s}\ll s/H^2 .
\]
For the angular gcd, each raw shared component has probability \(O(1/\ell)\) of containing \(\ell\), by counting multiples in its dyadic interval or summing its geometric block envelope. For every singleton block scale \(B_i\) the same geometric-envelope bound is \(O(1/\ell)\). Hence \(\Pr(\ell\mid h_i)\ll (m+1)/\ell\) per raw attempt. In producing \(t_i\) the conditional probability that its sampled divisor of \(h_i\) contains \(\ell\) is at most \(\mathbf1_{\ell\mid h_i}/\ell\), and its independent inverse-square multiplier has probability \(\ell^{-2}\) of containing \(\ell\). This bounds the raw probability of any \(\ell\mid t_i\) by \(O(s(m+1)/\ell^2)\). On unit \(D\) this also covers \(\ell\mid k_i\). Multiplying by the expected proposal bound, the probability that **any individual** \(D,h_i,t_i,k_i\) gives a proper gcd is at most \(N^{-1+o(1)}\) on balanced inputs for the growing choice above. Other functions of the joint records remain open. The sampler supplies independent labeled readings at a common key. A procedure using them to recover the zero-label factor information within the quarter-exponent budget is still required.

### Size of the observed quotients and linear combinations

There is also a bound on the joint readings themselves. Let \(Q_N=n^{1/4}(\log n)^{3/4}\), and use the growing choice of \(s,X\) above. Under the acquired unit-modulus law at balanced matched height, for every \(T\ge1\),
\[
                \Pr\!\left(\max_i |t_i|\ge T\right)
                    \le \min(1,e^{O(Q_N)}/T).                        \tag{3}
\]
To see this, the mean of the divisor count \(\tau(d)\) in a uniform dyadic interval of upper endpoint at most \(2H\) is \(O(1+\log(2H))\), by summing \(\lfloor y/j\rfloor\) for \(j\le y\). In a geometric block sampler of any scale \(1\le B\le H\) the same estimate follows by summing the upper bounds \((b+1)(1+\log((b+1)H))\) against \(2^{-b-1}\). Therefore, before the canonical test, submultiplicativity gives
\[
       \mathbb E\tau(h_i)\le [C'(1+\log(2H))]^{2^{s-1}} .
\]
Here the shared factors are independent and the bound for \(\mathbb E[\tau(j_i)\mid a_i]\) is uniform. The divisor chosen inside the generator of \(t_i\) has conditional mean \(\Theta_{h_i}^{-1}\sum_{a\mid h_i}\varphi(a)/a\le\tau(h_i)\). The independent inverse-square multiplier has tail \(O(1/U)\) above \(U\ge1\). Their product exceeds \(T\) with raw probability at most \(C''\mathbb E\tau(h_i)/T\). Apply the union bound and the unit-pool proposal invoice (1) to obtain (3).

For any fixed \(c>0\), a sufficiently large constant \(C_c\) gives \(\max_i|t_i|\le e^{C_c Q_N}\) with probability at least \(1-e^{-cQ_N}\). The factoring step above also covers the larger quotients. Furthermore, for any numerical coefficient budget \(B=e^{O(Q_N)}\), all integer vectors with \(\sum_i |b_i|\le B\) simultaneously satisfy \(|\sum_i b_i t_i|<p\) except on an event of probability at most \(N^{-1/2+o(1)}\), by (3) with \(T=p/B\). Since \(D\) is coprime to \(N\), a zero combination gives gcd \(N\), and every nonzero combination on this event of small quotients gives gcd one. Thus trying even adaptively chosen angular differences or other such linear combinations cannot give an inverse-quarter success rate through their gcd alone. A joint decoder could also use the spatial rows and their supplied prime factors.
