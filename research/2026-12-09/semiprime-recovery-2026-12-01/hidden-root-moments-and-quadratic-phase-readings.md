# Measuring the two hidden square roots

Let \(N=pq\) for distinct odd primes, \(e_N(t)=\exp(2\pi i t/N)\), and let \(u\) denote either mixed square root of one modulo \(N\). The four roots are \(1,-1,u,-u\). Their unnormalized reading at tag \(b\) is the real number

\[
 M(b)=\sum_{x^2=1\ (N)}e_N(bx)
      =2\cos(2\pi b/N)+2\cos(2\pi bu/N).
\]

All complexities below are classical bit complexities. Either factor can be recovered from either mixed root by a gcd. A factor two can be handled before any of the following steps.

## Sufficient accuracy on the actual distribution of tags

Suppose a public procedure on a requested tag \(b\) returns a real value in \([-1,1]\) with conditional mean \(f(b)\). Allow a deterministic function or independently reset calls, including repeated calls at the same tag. For one of the mixed roots suppose

\[
 |\widehat f_N(u)|=\left|N^{-1}\sum_{b=0}^{N-1} f(b)e_N(-ub)\right|\ge\rho>0. \tag{1}
\]

For a supplied lower bound \(0<\rho\le1\), polynomially many operations in \(\log N,1/\rho\) and calls to this procedure suffice to return a checked factor with probability at least \(3/4\). An expected cost bound averaged over uniform tags and procedure coins suffices.

Here are details for using the existing [dyadic subgroup-energy learner](../round92_fourier_mask.md#3-an-implemented-subgroup-energy-tree). The heavy-Fourier-coefficient decoder is prior work. Extend \(f\) periodically to the integers and take its first \(D\) entries, where \(D\) is the smallest power of two at least \(100N/\rho\). Put \(k=\operatorname{round}(Du/N)\) for \(0\le u<N\). Write \(k/D=u/N+\delta\), \(D=LN+s\), \(0\le s<N\). The coefficient on the first complete block changes by at most \(2\pi |\delta|N\le\pi N/D\) on changing its frequency from \(u/N\) to \(k/D\). The phases on the \(L\) complete blocks have average of magnitude at least \(2/\pi\), by the geometric series and \(L N |\delta|\le 1/2\), with value one when \(\delta=0\). The partial block contributes at most \(N/D\) to the normalized coefficient. Thus

\[
 |\widehat f_D(k)|\ge (1-N/D)(2/\pi)(\rho-\pi N/D)-N/D>\rho/2 .
\]

For clarity, for each frequency class \(a\bmod d\), \(d\mid D\), its squared Fourier mass is the expectation of

\[
 f(x) f(x+vD/d)\cos(2\pi av/d)
\]

over independent uniform \(x\bmod D,v\bmod d\), with the second position taken modulo \(D\) before reducing the positions modulo \(N\). This follows by character orthogonality and reality. Use two independent procedure calls to estimate each product. Fresh pairs estimate the mass at adaptively selected nodes. Given any history before a new pair, both positions separately are uniform on the dyadic cycle. On reduction modulo \(N\), every tag has probability at most \(1/N+1/D\). Linearity of expectation therefore bounds the expected cost of both calls by \(2(1+N/D)\) times the uniform-tag mean cost. The second call uses fresh coins and both calls are scheduled regardless of their responses. Use threshold \(3\tau/4\) for \(\tau=\rho^2/4\) and estimate with error strictly below \(\tau/4\). Parseval gives at most \(2/\tau\) surviving prefixes on the successful estimation event. Cap the search and use bounded-variable concentration with a union bound over the number of tests up to the cap, as in the cited learner. With strict estimation slack the total is \(O(\log D\,\tau^{-3}\log((2+\log D)/\tau))\) query pairs for fixed failure probability. Bit precision polynomial in \(\log D,\log(1/\rho)\) suffices. Round each surviving candidate \(k'N/D\) to an integer, reduce modulo \(N\), and check for a mixed root and a proper gcd. The candidate from \(k\) rounds to \(u\).

In particular a real estimate of \(M(b)\) with absolute error at most \(1/100\) on \(31/32\) of uniform tags and fresh coins suffices. Subtract the public cosine term, halve, and clip to \([-1,1]\). The mean absolute discrepancy from \(c(b)=\cos(2\pi bu/N)\) is at most \(0.005+2/32\). Since \(u\ne -u\bmod N\), \(\widehat c_N(u)=1/2\), and (1) holds with \(\rho>0.4\), with room for computing the public cosine numerically. The much weaker condition (1) with \(\rho^{-1}\le\exp(O(Q_N))\) and cost per call at most \(\exp(O(Q_N))\) would still suffice for the quarter exponent, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## Individual readings and the cost of combining them

For one quadratic frequency \(a\) define the actually evaluable reading

\[
 H_b(a)=\sum_{x\bmod N}e_N(a(x^2-1)+bx).
\]

Even with \(x\) restricted to an integer interval, each reading has an absolute-precision algorithm polynomial in the input bit length and the number of requested precision bits. This is the one-dimensional theta primitive already used by the [polygon acquisition](../wimmelbilder/notes/quadratic-polygon-character-acquisition.md#1-the-acquired-one-dimensional-primitive), from [Hiary, Theorem 1.1](https://annals.math.princeton.edu/2011/174-2/p03). Orthogonality gives \(M(b)=N^{-1}\sum_a H_b(a)\). For unit \(b\), translating \(x\) by \(N/\gcd(a,N)\) makes the inner sum zero when \(a\) is a nonunit. For unit \(a\), completing the square and using the [quadratic Gauss magnitude](../round43_fourier_counts.md#exact-gauss-identities) gives \(|H_b(a)|^2=N\). Consequently the complex mean squared error of the simple average of \(m\) independent uniform frequencies is exactly

\[
 \frac{\varphi(N)-|M(b)|^2}{m}.
\]

There is also a deterministic bound relevant to the weaker success criterion (1). Choose any \(K\) distinct frequencies \(a_j\bmod N\) and complex coefficients \(w_j\) fixed across tags, possibly chosen using \(N\). Suppose \(f(b)=\sum_j w_j H_b(a_j)\) has normalized mean square at most one. Check every pairwise frequency-difference gcd with \(N\), returning a proper divisor if present. Otherwise

\[
 |\widehat f_N(u)|\le
 \sqrt{\frac{K}{N[1-(K-1)/\sqrt N]}} \qquad (K-1<\sqrt N). \tag{2}
\]

Indeed, the Fourier coefficient of \(H_{\cdot}(a)\) at \(x\) is exactly \(e_N(a(x^2-1))\), so at \(u\) it is one. With inner product averaged over \(b\), the Gram matrix of the \(K\) vectors \(H_{\cdot}(a_j)\) has diagonal \(N\) by Parseval. Every off-diagonal entry is a unit phase times a unit-frequency quadratic Gauss sum of magnitude \(\sqrt N\). Its smallest eigenvalue is at least \(N-(K-1)\sqrt N\). Apply Cauchy–Schwarz to \(\widehat f_N(u)=\sum_j w_j\). For \(K=\exp(O(Q_N))\), the upper bound is \(N^{-1/2+o(1)}\), far below (1) at inverse-quarter strength. A nonlinear output, including clipping an unbounded signed combination, can have a different spectrum.

An exact pointwise projection has an additional rank requirement. Let \(S\subset(\mathbb Z/N)^\times\) be the unit squares. If a set \(A\) of additive frequencies supports a linear combination equal to \(\mathbf{1}_{t=1}\) at every \(t\in S\), then \(|A|\ge|S|=\varphi(N)/4\). The linear system has entries in \(\mathbb Q(e_N(1))\) and rational right hand side, so any complex solution implies a solution in that field. For \(v\in S\) apply the field automorphism \(e_N(1)\mapsto e_N(v)\). Reindexing \(t'=vt\) shows the same columns span \(\mathbf{1}_{t'=v}\) on \(S\). Varying \(v\) gives the bound. It is sharp on this domain since consecutive powers \(0,\ldots,|S|-1\) give an invertible Vandermonde matrix. This argument concerns exact projection on all unit squares. It does not bound the number of tags needed by the decoder.

## A publicly scoreable prediction problem

Draw a uniform public \(b\bmod N\). Give the predictor only \(y=b^2\bmod N\), and score its bounded prediction against the public training label \(Y(b)=\cos(2\pi b/N)\). Any fixed predictor of \(y\), including one trained on earlier independent examples, gives a mean response \(f(b)=f(ub)\). Changing variables by the involution \(b\mapsto ub\) gives \(\widehat f_N(u)=\widehat f_N(1)\). The latter is real by evenness. The same invariance holds for arbitrary functions of a fixed packet \(H_b(a_j)\), since changing \(x\) to \(ux\) preserves \(x^2\) and permutes the summation range of each **complete** reading. In fact one full complex reading already encodes \(y\), since \(H_b(1)/H_0(1)=e_N(-y/4)\) by completing the square, and \(4\) is inverted modulo \(N\). Absolute error \(o(1/N)\) on this ratio suffices to distinguish the roots of unity. Raw \(b\) is available to the validator and is withheld from the predictor.

This gives two numerical reference points independent of the factorization. Predicting zero has squared loss \(1/2\). The optimal mean squared loss using \(y\) is exactly \(1/4\). Indeed each fiber of squaring is the orbit of the four roots of one acting by multiplication. This follows separately at the two primes, including when a coordinate is zero. Averaging with uniform group elements is uniform on each orbit. The conditional mean of the training label is therefore \(M(b)/4\). The two different cosine frequencies \(1,u\) are orthogonal and each has mean square \(1/2\), so this conditional mean has mean square \(1/4\). Subtracting from \(\mathbb E Y^2\) gives the optimal loss.

If the population squared loss of a bounded predictor is at most \(1/2-\eta\), expanding the square gives \(\widehat f_N(1)=\mathbb E[f(b)Y(b)]\ge\eta/2\), also for fresh randomized predictions. A fresh holdout sample of \(O(\eta^{-2}\log(1/\delta))\) tags estimates this loss to additive \(\eta/4\) with failure at most \(\delta\) since the loss lies in \([0,4]\). A trained predictor must be fixed before the holdout; validate anew for additional adaptive searches or account for the size of a fixed search. This is a sufficient criterion involving only publicly generated labels. If a training attempt produces a qualifying predictor with probability \(\pi\), one must pay the training, evaluation and verification costs across failures as well as successes. With \(\pi^{-1},\eta^{-1}\), and those costs all at most \(\exp(O(Q_N))\) on every input, renewed trials of the decoder would give the requested bound. No such learner is supplied here.

## An explicit predictor and its optimum within linear combinations

Handle \(N=15\) directly. Every larger product of distinct odd primes admits an even \(2\le K=2k\le\sqrt N/2\). Check for prime divisors through \(K\), and use the \(K\) frequencies \(A=\{-k,\ldots,-1,1,\ldots,k\}\). All of them and all of their nonzero differences are now units. Given only \(y\), return

\[
 f_0(b)=\frac1N\sum_{a\in A}H_b(a).
\]

The sum is real by conjugate pairing, and its absolute value is at most \(K/\sqrt N\). Completing the square gives \(H_b(a)=G_N(a)e_N(-a-y/(4a))\), where \(G_N(a)=\sum_x e_N(ax^2)\) is independent of the test example. Thus this is an actual prediction computable from \(y\) in \(O(K)\) evaluations at polynomial bit cost per term. The symmetric set is important here since the actual response is real. Its correlation with the public label is exactly \(K/N\), by the individual unit Fourier coefficients at \(1\) and \(-1\).

Put \(\beta=(K-1)/\sqrt N\). The same Gram matrix used in (2) has largest eigenvalue at most \(N(1+\beta)\), so \(\mathbb E f_0^2\le (K/N)(1+\beta)\). It follows that the improvement in squared loss over predicting zero is at least \((K/N)(1-\beta)\). Using polynomially many precision bits in \(\log N\) to compute an absolute error \(K/(100N)\) and clipping to \([-1,1]\) costs at most \(4K/(100N)\) in the achieved gain. Higher precision can make the numerical loss arbitrarily smaller.

There is a matching upper bound for this observable. For any real output \(f\) in the span of the \(K\) readings, (2) by homogeneity gives \(|\mathbb E[fY]|^2\le K\,\mathbb E f^2/[N(1-\beta)]\). Maximizing \(2\mathbb E[fY]-\mathbb E f^2\) over its possible norm bounds its gain by \(K/[N(1-\beta)]\). The same upper holds for any fixed \(K\)-frequency span with unit differences and real output. Training its weights cannot improve the order of the gain. At quarter-sized \(K\), the explicit gain and this optimum both have scale \(N^{-1+o(1)}\).

For the symmetric set \(A\) the exact optimum is also specified by public data. Write \(G_{ac}=\mathbb E[\overline{H_b(a)}H_b(c)]\). Since \(\mathbb E[\overline{H_b(a)}Y]=1\), the least-squares weights solve \(Gw=\mathbf{1}\), and the optimal gain is \(\mathbf{1}^*G^{-1}\mathbf{1}\). Conjugation and uniqueness give the conjugate pairing of the weights, so their response is real. The row with the largest weight in absolute value gives \(\|w\|_\infty\le 1/[N(1-\beta)]\) by diagonal dominance. Consequently the optimal response has magnitude at most \(K/[\sqrt N(1-\beta)]\le1\), meeting the predictor's range condition. Each Gram entry is a complete quadratic sum, and the eigenvalues of \(G/N\) lie in \([1-\beta,1+\beta]\). Computing the entries and solving this well-conditioned system to inverse-polynomial-in-\(N\) absolute precision costs polynomially many bit operations in \(K,\log N\).

## Polynomial processing of the readings

Take any \(m\) fixed unit frequencies and feed their complete readings and complex conjugates to a polynomial of total degree at most \(d\). Its coefficients may depend on \(N\) and on independent training data. Assume its output as a function of a fresh tag has normalized mean square at most one. Completing the square gives \(H_b(a)=C_a e_N(-b^2/(4a))\), with \(C_a\) independent of \(b\) and the division taken modulo \(N\). Expanding the polynomial gives

\[
 f(b)=\sum_{s\in S}c_s e_N(sb^2),\qquad |S|\le T=(2m+1)^d .
\]

Put \(P=\min(p,q)\). For distinct \(s,t\), the normalized Gram entry has magnitude \(\sqrt{\gcd(s-t,N)/N}\le1/\sqrt P\). If \(u\) is a unit, the Fourier coefficient of each \(e_N(sb^2)\) at \(u\) has magnitude \(1/\sqrt N\) for unit \(s\), and is zero otherwise. Consequently

\[
 |\widehat f_N(u)|\le
 \sqrt{\frac{T}{N[1-(T-1)/\sqrt P]}}\qquad(T-1<\sqrt P).
\]

This proof only uses the mean-square bound on the actual fresh tags. It allows cancellations amongst arbitrarily large coefficients. For fixed degree and a quarter-sized packet the bound is \(N^{-1/2+o(1)}\) on balanced inputs. More generally a paid trial division through \(4T^2\) gives the same bound, up to an absolute constant in front of \(\sqrt{T/N}\), on every surviving input. Proper factors obtained in that preparation count immediately. An unbounded-degree feature or a nonlinear threshold after the displayed polynomial requires its own analysis.

## Arbitrary decoding from binary phase measurements

Suppose the predictor receives \(m\) bits of the form \(\mathbf{1}_{h_j y\in I_j}\), where each \(I_j\) is a cyclic interval of residues and each \(h_j\) is an integer. The masks may be trained in advance and their bounded decoder may be an arbitrary lookup function. This includes testing arbitrary arcs of the phase of individual fixed unit-frequency readings. Write \(f(b)=g(b^2)\). Fourier inversion and the preceding unit-tag Gauss bound give

\[
 |\widehat f_N(1)|\le N^{-1/2}\sum_s|\widehat g_N(s)|.
\]

A signed interval mask \(v=2\mathbf1_I-1\) has Fourier coefficient sum in absolute value at most \(L=4(1+\log N)\), by the finite geometric series and the harmonic sum. Replacing its argument by \(h_j y\) can only merge Fourier coefficients, so the bound still holds. On signed bits write the decoder in the Walsh basis. The sum of squares of its Walsh coefficients is at most one by boundedness, including for a conditional mean output. Multiplication of masks convolves their normalized Fourier coefficients, giving a bound \(L^{|S|}\) for the absolute sum at Walsh term \(S\). Cauchy–Schwarz therefore gives

\[
 |\widehat f_N(u)|=|\widehat f_N(1)|\le N^{-1/2}(1+L^2)^{m/2}.
\]

For fixed \(\epsilon>0\), using at most \((1/2-\epsilon)\log N/\log\log N\) such bits bounds the population correlation by \(N^{-\epsilon+o(1)}\), for every input. This estimate allows unlimited training and arbitrary decoding of those bits, with new test tags independent of training. It leaves larger packets, different masks, and input-dependent selection *within* a test example open.

The small-cost source of (1) for every input remains open. The public squared-loss test gives a way to assess candidate measurements without access to either prime.
