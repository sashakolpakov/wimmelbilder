# Coherent endpoint banks on the full product cap

The fine high-jet source prices each supplied real parameter, and the stable-bank receiver can exploit very small visibility. Nevertheless, a short rational bank confined to the endpoint scale below cannot reach the required visibility on the uncut full cap, even with arbitrary complex coefficients. The same statement holds after imposing that both operands are odd. This is a diagnostic for this specified source-selection rule, not a factoring lower bound or a claim about all real parameters.

Let \(N\ge73\) be odd and \(E\ge N\) an integer encoded in binary. Let
\[
 \Omega=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N\},
 \qquad T=\{w\in\Omega:xy=N\}.
\]
Either keep this domain or restrict it to odd \(x,y\). Put \(s=x+y,d=y-x\), and for real parameters in the common interval
\[
       1-1/N\le t<t_{\rm pole},
       \qquad t_{\rm pole}=((N+1)/(N-3))^2,                 \tag{1}
\]
use
\[
                  f_t(x,y)=d^{3E}(s^2-td^2)^{-2E}.          \tag{2}
\]
The upper endpoint is the global first pole from the full-cap source; it is a conservative positive-denominator limit also on the odd subdomain. Choose \(k\) distinct supplied rational parameters \(t_1,\ldots,t_k\) in (1), with \(1\le k\le N/16\). Duplicate parameters can be merged. For arbitrary complex coefficients define \(g=\sum_j c_j f_{t_j}\), and let the bank visibility be
\[
             \eta_{\rm bank}
       =\sup_{g\ne0}\frac{\sum_{w\in T}|g(w)|^2}
                           {\sum_{w\in\Omega}|g(w)|^2}.     \tag{3}
\]
Let \(B\) bound the absolute rational numerators and positive denominators of the parameters and the rates used below by \(2^B\). One can take \(B\) to be the maximum of their parameter height bound and \(2\operatorname{bitlen}(N)+3\). Then
\[
 \boxed{\displaystyle
 \eta_{\rm bank}\le
 \min\left\{1,\ Nk(k!)^4
 2^{(12B+4)\binom{k}{2}}
                  (169/250)^{2E}\right\}.                 \tag{4}
\]
The coefficient magnitudes and encodings do not enter this bound.

## A written set of false odd sites

Use exactly the \(k\) sites
\[
                       w_i=(3,N-2i),\qquad1\le i\le k.
\]
They are proper, ordered, odd, and false: \(y_i\ge7N/8\), so \(3y_i>N\). Their gaps satisfy
\[
                       d_i=y_i-3\ge5N/6
\]
for \(N\ge73\). At \(t_0=1-1/N\), the denominator is \(q_{t_0}=4xy+d^2/N\). Thus every selected row site obeys
\[
             q_{t_0}(w_i)\le13N,
 \qquad\frac{d_i^3}{q_{t_0}(w_i)^2}
                         \ge\frac{125N}{36504}.             \tag{5}
\]
Every true off-diagonal pair has its smaller operand at least three, hence \(d\le N/3\), while \(q_{t_0}\ge4N\). Therefore
\[
                  \frac{d^3}{q_{t_0}^2}\le\frac N{432}.
\]
Since \(f_t=(d^3/q_t^2)^E\), comparison with (5) gives
\[
                    f_{t_0}(w)/f_{t_0}(w_i)
                                  \le(169/250)^E           \tag{6}
\]
for every true word \(w\) and every selected false word \(w_i\).

This comparison is uniform throughout (1). Write \(z=s^2/d^2=1+4xy/d^2\), so \(f_t=d^{-E}(z-t)^{-2E}\). At a true word,
\[
                  z\ge1+36/N,
\]
whereas the selected sites have
\[
            r_i=1+12y_i/d_i^2
                        \le1+432/(25N)<1+36/N.
\]
All denominators remain positive. The derivative in \(t\) of the logarithm of the true-to-row amplitude ratio is
\[
                  \frac{2E}{z-t}-\frac{2E}{r_i-t}<0.
\]
Hence (6) holds for every parameter in (1), including points just to the right of one and arbitrarily close to the specified first pole.

## Interpolation transfers the comparison to coherent sums

The rates \(r_i\) increase strictly with \(i\). Reorder the parameters so \(t_1>\cdots>t_k\), and form
\[
 K_{ij}=(r_i-t_j)^{-2E},\qquad F_{ij}=d_i^{-E}K_{ij}.
\]
The [uniform Cauchy-power determinant bound](a-quantitative-bound-for-cauchy-power-determinants.md) gives
\[
 \frac{\det K}{\prod_iK_{ii}}
             \ge\frac{2^{-(6B+2)\binom{k}{2}}}{k!}.          \tag{7}
\]
In this ordering every permutation product is at most the diagonal product. Positive row factors preserve both conclusions for \(F\). In particular \(F\) is invertible: every nonzero coefficient vector has nonzero energy already on the written false sites.

For a true word, express its evaluation vector in these rows:
\[
                       (f_{t_j}(w))_j=\sum_i\lambda_i(w)F_{i,*}.
\]
Cramer's rule replaces row \(i\) by this true evaluation vector. In each of its \(k!\) determinant terms, (6) replaces that row entry by at most \((169/250)^E\) times the corresponding original row entry. The resulting full permutation product is at most \(\prod_iF_{ii}\). Dividing by (7) proves
\[
            |\lambda_i(w)|\le(k!)^2
                  2^{(6B+2)\binom{k}{2}}(169/250)^E.        \tag{8}
\]
This bound does not expand binary powers, enumerate the infinite series in the determinant proof, or restrict the coefficients of \(g\).

By complex Cauchy--Schwarz,
\[
 |g(w)|^2\le k(k!)^4 2^{(12B+4)\binom{k}{2}}(169/250)^{2E}
                                      \sum_i|g(w_i)|^2.
\]
There are at most \(N\) true ordered words, and the false-site energy is part of the full denominator in (3). Summation proves (4). If \(T\) is empty, the conclusion is immediate. Including both orientations doubles numerator and denominator and leaves visibility unchanged.

## Selection scope and precision consequence

Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If \(k,B\le\exp(O(Q_N))\) and \(E\ge N\), the logarithm of the prefactor in (4) is \(O(k^2B+k\log k+\log N)=\exp(O(Q_N))=o(E)\). Thus
\[
                       \log(1/\eta_{\rm bank})=\Omega(E)
\]
whenever the visibility is nonzero. At \(E\asymp N\log N\), this exceeds the allowed quarter-scale fine-precision budget, even though the conditional receiver costs only polynomially in \(\log(1/\eta)\). See the [two-profile frame and native line receiver](stable-two-profile-cauchy-power-grams.md) for that distinction. Equation (4) itself covers arbitrary \(k\) in its stated range, independently of any receiver theorem.

The parameters may be chosen deterministically, adaptively, or as arbitrary functions of the full input; once the final bank satisfies (1), its rational-height and size budgets are subject to (4). The statement concerns the uncut full cap, also with the odd-operand guard. It does not apply after clipping away the comparison sites, to parameters farther left than \(1-1/N\), to a different exponent family, or to additional numerator features. It neither bounds incidental discoveries inside the point supplier nor claims that every useful bank must lie near the endpoint. Indeed a supplied true pair would prescribe the angularly centered parameter \(t=1-12N/d^2\), outside (1); acquiring such useful parameters without the pair remains separate. No arithmetic target run is used.
