# Singleton halves in the nonmonic pencil are sparse across all parameters

A square root of the first written unit \(U\) is a proposed route within the [complete growing-order search](growing-orders-and-complete-maximal-unit-sign-images.md). At the native or logarithmic degrees, the existence question for this special case has a strong answer in the other direction: throughout a parameter window of polynomial written bit length, only a subpower number of inputs can have such a square root. The result allows the square root anywhere in the field, hence in its maximal order; it does not impose equation-order membership. It concerns the singleton half \(U^{1/2}\), not all products of the written units.

The proof uses fixed quadratic norm equations at the interpolation sites of the [nonmonic family](nonmonic-fields-with-complete-all-height-unit-sign-images.md). It is a counting statement, not a lower bound for the complete parameter contractor or for factorization.

## 1. An explicit count

Fix an odd integer \(h\ge7\). Put \(m=h-1\), \(b_i=2i-1\) for \(1\le i\le m\), and
\[
 B=\prod_{i=1}^{m}b_i,\qquad
 P(v)=\prod_{i=1}^{m}(1-b_i^2v),\qquad
 R_c(v)=v^h+(N+cv)P(v),\qquad a=1+cB^2.                 \tag{1}
\]
For positive integers \(N,c\) with \(R_c\) irreducible, let
\[
 F=\mathbb Q(v),\quad R_c(v)=0,\qquad
 K=F(w),\quad w^2=v,\qquad U=\frac{1+w}{1-w}.             \tag{2}
\]
The norm of \(v\) is \(-N/a<0\), so \([K:\mathbb Q]=2h\). The element \(U\) is an integral unit with monic reciprocal minimal polynomial
\[
 \mathcal H(X)=(X+1)^{2h}
       R_c\!\left(\frac{(X-1)^2}{(X+1)^2}\right).        \tag{3}
\]
Here \(R_c(1)=1\) gives both monicity and constant coefficient one.

For real \(X,C\ge1\), define
\[
\begin{split}
 Q_h&=5^h+(X+5C)(20h^2)^{h-1},\\
 T_h&=\bigl[2h(4+Q_h)\bigr]^h,\\
 K_h&=4(2h+1)\bigl(1+\lceil\log_2 T_h\rceil\bigr),
 \qquad r=(h+1)/2.
\end{split}                                             \tag{4}
\]
Then the number of pairs of positive integers
\[
 1\le N\le X,\qquad 1\le c\le C,\qquad
 R_c\ \text{irreducible},\qquad \sqrt U\in K             \tag{5}
\]
is at most \(K_h^r\). In particular it is
\[
 \exp\!\left(O\!\left(h\log\bigl(h+\log(2X)+
                                      \log(2C)\bigr)\right)\right), \tag{6}
\]
with an absolute implied constant. This bound counts the entire displayed parameter window, including any input-dependent choice of \(c\).

## 2. A reciprocal factor determines both input and parameter

Suppose \(\gamma^2=U\) in \(K\). Then \(\gamma\) and \(\gamma^{-1}\) are algebraic integers, since each satisfies a monic quadratic over the algebraic integers. Moreover \(\gamma\) generates \(K\), because \(U=\gamma^2\) already generates \(K\).

Let \(\iota(w)=-w\). We have \((\gamma\gamma^\iota)^2=1\). Since \(h\) is odd and the leading coefficient \(a\) and constant \(N\) of \(R_c\) are positive, \(R_c\) has a negative real root. At the corresponding complex place of \(K\), \(\iota\) is complex conjugation. Thus \(\gamma\gamma^\iota=|\gamma|^2>0\), and necessarily
\[
                         \gamma^\iota=\gamma^{-1}.       \tag{7}
\]
Its monic minimal polynomial is consequently reciprocal of degree \(2h\), with constant one. The elementary integral basis for reciprocal polynomials gives a unique monic polynomial \(S\in\mathbb Z[z]\) of degree \(h\) such that this minimal polynomial is
\[
                         Y^h S(Y+Y^{-1}).               \tag{8}
\]
For example, the integrality assertion follows by successively subtracting the integer multiples of \(Y^h(Y+Y^{-1})^j\), starting with the outermost reciprocal terms. Also \(z=\gamma+\gamma^{-1}\) generates \(F\): it lies in \(F\), and \([K:\mathbb Q(z)]\le2\).

Since \(z^2=4/(1-v)\), define the monic even polynomial
\[
\begin{split}
 A(z)&=z^{2h}R_c(1-4/z^2)\\
     &=(z^2-4)^h+
       \bigl[(N+c)z^2-4c\bigr]
          \prod_{i=1}^{m}\bigl[(1-b_i^2)z^2+4b_i^2\bigr].
\end{split}                                             \tag{9}
\]
The factor for \(i=1\) in the product is the constant four, so the second summand has degree at most \(2h-2\). The roots of \(A\) are the two possible signs over each conjugate of \(v\). The degree-\(h\) factor \(S\) selects one sign over each; because \(h\) is odd,
\[
                         A(z)=-S(z)S(-z).               \tag{10}
\]
At zero and at two this yields
\[
 S(0)^2=4^h a,\qquad
 -S(2)S(-2)=4^h N.                                     \tag{11}
\]
Therefore one such \(S\) determines the ordered pair \((N,c)\) exactly:
\[
 N=-\frac{S(2)S(-2)}{4^h},\qquad
 c=\frac{S(0)^2/4^h-1}{B^2}.                            \tag{12}
\]
The square condition on \(a\) is only one necessary consequence; the remaining fixed-site conditions below are much stronger.

## 3. Fixed quadratic norms at the other sites

For \(2\le i\le m\), let
\[
 d_i=b_i^2-1,\qquad \beta_i=\sqrt{d_i}>0,\qquad
 z_i=\frac{2b_i}{\beta_i},\qquad
 \alpha_i=\beta_i^h S(z_i)\in\mathbb Z[\beta_i].          \tag{13}
\]
The integer \(d_i>0\) is nonsquare. The stated integrality is explicit: if \(S(z)=\sum_{j=0}^{h}s_jz^j\), then
\[
 \alpha_i=\sum_{j=0}^{h}s_j(2b_i)^j\beta_i^{h-j}.
\]
At \(z_i\), the corresponding \(v\) is \(b_i^{-2}\), and the interpolation identity \(R_c(b_i^{-2})=b_i^{-2h}\) gives
\[
 A(z_i)=\frac{4^h}{d_i^h}.
\]
Conjugation in the real quadratic field sends \(\beta_i\) to \(-\beta_i\). Since \(h\) is odd,
\[
 \overline{\alpha_i}=-\beta_i^h S(-z_i),\qquad
       \mathrm N_{\mathbb Q(\beta_i)/\mathbb Q}(\alpha_i)=4^h. \tag{14}
\]
In particular the sign of this fixed norm is positive. It is independent of both \(N\) and \(c\).

For (5), the sum of the absolute coefficients of \(A\) is at most \(Q_h\): use \(5^h\) for the first summand of (9), \(N+5c\) for its displayed linear factor in \(z^2\), and \(20h^2\) for each of the other factors. The elementary monic root bound gives \(|z|\le1+Q_h\) for every root of \(A\), hence for every root of \(S\). Since \(\beta_i<2h\) and \(z_i<3\),
\[
                   |\alpha_i|,\ |\overline{\alpha_i}|
                              \le T_h.                 \tag{15}
\]
This prices the binary height of \(c\), even if \(C\) is numerically enormous.

Here is the uniform counting fact used at each site. In any real quadratic field, there are at most
\[
             4(2h+1)(1+\lceil\log_2 T\rceil)             \tag{16}
\]
algebraic integers of norm \(4^h\) whose two conjugates have absolute value at most \(T\), for \(T\ge1\). Work in the maximal order solely to count ideals. The principal ideal of such an integer has norm \(2^{2h}\), so it is supported at the at most two primes over two. There are at most \(2h+1\) possible ideals. For two generators of the same ideal with norm \(4^h\), their ratio is a unit of norm one. After separating the two possible signs in one real embedding, a ratio greater than one has integral trace \(\epsilon+\epsilon^{-1}\ge3\), and therefore \(\epsilon>2\). The logarithms of the absolute values of distinct generators of a fixed sign are separated by more than \(\log2\). Their norms and the two height bounds place them in an interval of logarithmic length at most \(2\log T\). This proves (16), including its uniformity in the quadratic field. No maximal-order computation or fundamental-unit acquisition is part of the counting argument.

Finally choose any \(r=(h+1)/2\) of the indices \(i=2,\ldots,m\); there are enough because \(h\ge7\). The resulting \(2r=h+1\) numbers \(z_i,-z_i\) are distinct. The list of \(\alpha_i\)'s determines the values of \(S\) at all these points, and therefore determines a polynomial of degree at most \(h\) uniquely. Each entry has at most \(K_h\) choices by (14)--(16). Equations (12) finish the count \(K_h^r\).

## 4. A complete list without multiquadratic arithmetic

For integer bounds \(X,C\), the count also has a constructive version. Apply the [bounded integral norm listing theorem](listing-integral-norm-residues-on-clean-field-planes.md#a-listing-theorem-for-squarefree-monic-quotients) separately to the \(r\) monic quadratic polynomials \(X^2-d_i\). Use coefficient cap \(\lceil T_h\rceil\) and absolute norm bound \(4^h\), then retain exactly norm \(4^h\) and the two conjugate bounds (15). Every required \(\alpha_i=A_i+B_i\beta_i\) has integral \(A_i,B_i\) of magnitude at most \(T_h\); the latter follows from the two conjugate bounds and \(\beta_i>1\). Thus the list is complete. Its construction costs
\[
                         4^h\operatorname{poly}
                              (h,\log(2X),\log(2C)),     \tag{17}
\]
including all \(r\) fields, because each application has dimension two. Its retained output per field has size at most \(K_h\), by the sharper count above.

Reconstruction uses only rational interpolation. Write \(r_0=(h-1)/2\) and
\[
 S(z)=E(z^2)+zO(z^2),\qquad
 \deg E,\deg O\le r_0,\qquad t_i=\frac{4b_i^2}{b_i^2-1}.
\]
For a chosen tuple of quadratic entries, (13) gives precisely
\[
 E(t_i)=\frac{B_i}{d_i^{r_0}},\qquad
 O(t_i)=\frac{A_i}{2b_i d_i^{r_0}}.                      \tag{18}
\]
The \(r_0+1\) rational sites determine both polynomials over \(\mathbb Q\). No compositum of the quadratic fields is constructed. Test that \(S\) is monic integral of degree \(h\); compute \(N,c\) by (12); test their integrality and bounds, irreducibility of \(R_c\), and the full polynomial identity (10). All these tests use polynomial bit work per tuple. Their input sizes are polynomial in \(h,\log(2X),\log(2C)\); the interpolation sites and their nonzero differences have polynomial bit length in \(h\).

These tests are also sufficient. With \(R_c\) irreducible, any degree-\(h\) factor \(S\) in (10) is irreducible: a root \(z\) gives \(v=1-4/z^2\), of degree \(h\). Hence \(\mathbb Q(z)=F\), and in \(K\) the element
\[
                              \gamma=\frac{z(1+w)}2
\]
satisfies \(\gamma^2=U\). Sorting removes repeated pairs \((N,c)\). The complete exceptional list, with a polynomial identity certificate for each pair, therefore costs
\[
       \bigl(4^h+K_h^{(h+1)/2}\bigr)
                    \operatorname{poly}(h,\log(2X),\log(2C)).              \tag{19}
\]
This is an actual source for the entire singleton inventory; it does not supply a singleton for an input absent from the list.

## 5. Degree choices and the remaining masks

The degree may also be selected using the input. If all allowed odd \(h\)'s lie between seven and \(H\), summing (6) gives at most
\[
 H\exp\!\left(O\!\left(H\log\bigl(H+\log(2X)+
                                      \log(2C)\bigr)\right)\right) \tag{20}
\]
inputs \(N\le X\) with a singleton half at some allowed degree and parameter. Thus if \(\log C\le(\log X)^{O(1)}\) and
\[
                         H\log\log X=o(\log X),
\]
the number of such inputs is \(X^{o(1)}\). This includes the native degree \(H=O((\log X/\log\log X)^{1/4})\) and the logarithmic degrees used for polynomial-cost complete parameter listing. At the native degree, (19), also summed over these \(h\)'s, is \(\exp(O((\log X)^{1/4}(\log\log X)^{3/4}))\) for polynomial written-bit \(C\). The count is stronger than a density statement at one fixed \(c\): it includes every positive integer \(c\) in the whole written-bit window. In particular, this singleton condition cannot provide an all-input existence construction within those budgets.

No analogous claim about all products \(W_I=\prod_{i\in I}V_i\) follows from this proof. For the singleton \(I=\{1\}\), the map \(v\mapsto4/(1-v)\) has degree one, so each fixed interpolation site gives the fixed quadratic norm (14). For a larger mask, the corresponding map generally has additional preimages. Evaluating its resultant at a fixed site then also involves \(R_c\) at those other preimages; those values can depend on \(N,c\). The fixed-norm count above does not discard them. Useful mixed images arising from other masks, and parameter windows or slope families outside the stated bounds, remain separate questions.
