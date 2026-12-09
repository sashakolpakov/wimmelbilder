# A quantitative bound for Cauchy power determinants

Let \(r_1<\cdots<r_k,\ t_1>\cdots>t_k\) be real numbers with \(r_1>t_1\), and let \(P\ge1\) be real. Put \(K_{ij}=(r_i-t_j)^{-P}\). Then
\[
 \frac{\det K}{\prod_{i=1}^k K_{ii}}
 \ \ge\
 \frac{\displaystyle\prod_{i<j}(r_j-r_i)(t_i-t_j)}
      {\displaystyle k!\prod_{i=1}^k(r_i-t_k)^{k-1}}.             \tag{1}
\]
In particular, for rational inputs whose absolute numerators and positive denominators are at most \(2^B\), the ratio is at least
\[
                         \frac{2^{-(6B+2)\binom{k}{2}}}{k!}.
\]
The bound is uniform in the exponent, including binary integers of arbitrary size. For \(k=1\) the ratio is one.

## A generalized Vandermonde minor

For \(0<u_1<\cdots<u_k\) and integers \(0\le n_1<\cdots<n_k\),
\[
 \det[u_i^{n_j}]
 \ge \prod_i u_i^{n_i}\prod_{i<j}(1-u_i/u_j).                    \tag{2}
\]
The alternant formula expresses this determinant as \(\prod_{i<j}(u_j-u_i)\,s_\lambda(u)\), where \(\lambda_i=n_{k+1-i}-(k-i)\). The Schur polynomial has nonnegative monomial coefficients. Filling row \(i\) of the Young diagram with \(i\) gives a semistandard tableau with monomial \(\prod_i u_i^{\lambda_i}\). Symmetry supplies its reversal \(\prod_i u_i^{n_i-(i-1)}\). Retain that monomial and factor \(u_j\) from each Vandermonde difference to obtain (2). [Macdonald, *Symmetric Functions and Hall Polynomials*, I.3 (3.1)](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf#page=51) · [I.5 (5.12), tableau formula](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf#page=83)

## A discrete expansion with ordered counts

Choose any \(C<t_k\) and reverse both index orders, which preserves the determinant sign and the diagonal product. With
\[
 a_i=(r_{k+1-i}-C)^{-1},\qquad b_i=t_{k+1-i}-C ,
\]
both sequences are strictly increasing and positive. Every \(a_i b_j<1\). The reversed matrix entries are \(a_i^P(1-a_ib_j)^{-P}\), so their row factors cancel from the ratio. Put \(z_i=a_i b_i\) and \(c_n=(P)_n/n!\), with \((P)_0=1\) and \((P)_n\) the rising factorial. Use the binomial series for \((1-a_ib_j)^{-P}\), initially cut off at degree \(m\). Finite Cauchy–Binet expands the resulting determinant as
\[
 \sum_{0\le n_1<\cdots<n_k\le m}
       \left(\prod_i c_{n_i}\right)
       \det[a_i^{n_j}]\det[b_i^{n_j}].
\]
The summands are nonnegative by (2). As \(m\) increases the entries converge to their full values, so the determinant limit equals the increasing series. Applying (2) to each minor and dividing by \(\prod_i(1-z_i)^{-P}\) gives the lower bound
\[
 \prod_{i<j}(1-a_i/a_j)(1-b_i/b_j)
       \Pr(T_1<T_2<\cdots<T_k),
\]
where the \(T_i\) are independent with \(\Pr(T_i=n)=(1-z_i)^P c_n z_i^n\).

Conditional on the unordered multiset of these counts, the nondecreasing arrangement has greatest probability. Indeed \(\prod_i c_{n_i}\) is invariant under permutation, and swapping an inverted pair weakly increases \(\prod_i z_i^{n_i}\). There are at most \(k!\) distinct arrangements, including in the presence of ties. Thus \(\Pr(T_1\le\cdots\le T_k)\ge1/k!\). Send each nondecreasing tuple to the strictly increasing tuple with entries \(n_i+i-1\). This is injective. Its probability is at least \(\prod_i z_i^{i-1}\) times the original probability because \(c_{n+1}/c_n=(P+n)/(n+1)\ge1\). Consequently
\[
             \Pr(T_1<\cdots<T_k)\ge \frac{\prod_i z_i^{i-1}}{k!}.
\]

Distribute the last product as one \(z_j\) per pair \(i<j\). Writing \(R_i=r_{k+1-i}\) and \(U_i=t_{k+1-i}\), each pair's contribution simplifies to
\[
  (1-a_i/a_j)(1-b_i/b_j)z_j
        =\frac{(R_i-R_j)(U_j-U_i)}{(R_i-C)(R_j-C)}.
\]
Let \(C\) increase to \(t_k\). All denominators remain positive, and reversing the labels gives (1). For the rational corollary each nonzero difference in its numerator has magnitude at least \(2^{-2B}\), and each \(r_i-t_k\le2^{B+1}\).

The same ordering gives \(K_{ij}K_{\ell m}>K_{im}K_{\ell j}\) for \(i<\ell,\ j<m\), by cross-multiplication of the positive bases. Removing inversions therefore bounds every permutation product by the diagonal product. In particular the permanent-to-determinant ratio is at most \((k!)^2 2^{(6B+2)\binom{k}{2}}\) under the rational height hypothesis. This estimates cancellation in the determinant expansion without evaluating the infinite series or enumerating tableaux.
