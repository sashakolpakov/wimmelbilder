# Endpoint mass from regularized residue moments

For each of at most \(A\ge1\) classes let \(\mu_a\) be a finite nonnegative measure on \([0,1]\). Its mass at \(1\) is \(w_a\). Suppose it has at most \(R\) distinct remaining support points and all are at most \(1-\gamma\), for a known \(0<\gamma\le1\). The support size can vary across classes and a class may be empty. From moments \(m_{a,k}=\int z^k\,d\mu_a(z)\) through \(k=2R\), **one everywhere-defined rational expression** approximates \(w_a\) with prescribed uniform absolute error. The precision needed grows with \(R\log(2/\gamma)\). The locations of the remaining nodes may coincide across physical words or approach one another arbitrarily closely.

Put \(r=R+1\), \(v=(1,\ldots,1)^T\in\mathbb R^r\) and \(H_a=(m_{a,i+j})_{0\le i,j\le R}\). For a positive dyadic \(\lambda\), define
\[
   W_\lambda(H)=
   \frac{\det(H+\lambda I)}
        {v^T\operatorname{adj}(H+\lambda I)v}.
\]
This is a regularized Christoffel function at \(1\). The unregularized inverse-moment formula and the minimizing-polynomial interpretation are classical. [Lasserre and Pauwels, §§2.2–2.3](https://arxiv.org/pdf/1701.02886#page=7)

## Accuracy including perturbed moments

For \(B=H+\lambda I\succ0\), the expression equals \((v^TB^{-1}v)^{-1}=\min_{v^Tc=1}c^TBc\), by Cauchy–Schwarz with equality at a multiple of \(B^{-1}v\). Thus the constraint on the coefficient vector \(c\) is precisely \(P(1)=1\) for \(P(z)=\sum c_i z^i\). At the true moment matrix the objective is \(\int P^2\,d\mu_a+\lambda\|c\|_2^2\). Every feasible polynomial contributes at least \(w_a\). If the noncentral support points are \(z_s\), the feasible polynomial
\[
              P_*(z)=\prod_s (z-z_s)/(1-z_s)
\]
has squared integral exactly \(w_a\). Its coefficient \(\ell^2\) norm squared is at most its squared coefficient \(\ell^1\) norm, bounded by \(K=(2/\gamma)^{2R}\). An empty product is one. This proves \(w_a\le W_\lambda(H_a)\le w_a+\lambda K\).

In particular choose a dyadic \(0<\lambda\le2^{-b-2}/(AK)\), within a factor two of that upper bound or using its power-of-two bit bound. If the computed real moments have absolute errors at most \(\lambda/(2r)\), their symmetric Hankel matrix \(\widetilde H_a\) differs from \(H_a\) by at most \(\lambda/2\) in spectral norm. Hence
\[
 H_a+\lambda I/2\ \preceq\ \widetilde H_a+\lambda I\
                 \preceq\ H_a+3\lambda I/2.
\]
The same minimization gives \(w_a\le W_\lambda(\widetilde H_a)\le w_a+3\lambda K/2\). The sum of these errors over all classes is below \(2^{-b-1}\). The denominator of the expression at the perturbed moments is at least \(r(\lambda/2)^R\): each eigenvalue of the adjugate is a product of \(R\) positive eigenvalues, and \(\|v\|^2=r\). This includes \(R=0\). A supplied class with dyadic moment approximations can be evaluated by exact rational linear algebra in bit cost polynomial in \(R,b+\log(2A),\log(2/\gamma)\) and the bit lengths of the moment integer parts. The combined fractional guard is \(O(b+\log(2A)+R\log(2/\gamma)+\log(2r))\).

For the physical divisor heat observable take \(z(n)=1-(2^{1-n/N}-1)^2\), \(n=xy>0,\ n\equiv N\bmod M\). The endpoint \(z=1\) is exactly \(n=N\). Every other positive product has \(1-z(n)\ge\frac14\min(1,M^2/N^2)\), since \(1-2^{-s}\ge s/2\) on \(0\le s\le1\) by concavity and \(2^s-1\ge s/2\) for \(s\ge0\). For a compact rectangular support of widths \(B_x,B_y\), a full unit class \(x=a\bmod M,\ y=N/a\bmod M\) has at most \((1+\lfloor B_x/M\rfloor)(1+\lfloor B_y/M\rfloor)\) physical words. These give a public \(R\) and one may take \(A=M\). Nonnegative marks and gates enter the measure weights. If the box contains only proper operands and all true pairs of interest have weight one, its total endpoint mass counts those pairs. A weighted mark gives the corresponding weighted sum.

The [full-residue profile calculation](semiprime-recovery-2026-12-01/polynomial-operations-on-full-residue-profiles.md) can contract polynomial expressions in the acquired moments under its Fourier hypotheses. Both polynomials in the displayed ratio have such descriptions. Recovering the aggregate in this formulation requires the sum of their **classwise ratios**, with the certified accuracy above. Separate sums of the two polynomials do not determine it. The classwise bound removes a rank decision and gives a bit guard for each denominator; explicit evaluation on a list of classes charges that list.

## A physical test for polynomial approximation

There is an infinite nonsquare input family on which a common polynomial in the unmarked moments must have weighted degree \(\Omega(N^{1/4})\) to decide central membership in *every* class even to error \(1/4\). Here the weight of moment index \(k\) in a monomial is \(k\). The coefficients of the polynomial can depend arbitrarily on \(N\), and can be complex. This test concerns uniform per-class calibration.

Let \(S=3^h,\ M=S^2,\ p=(M+1)/2,\ q=p+2S,\ N=pq\). Use sufficiently large \(h\). Both operands are odd units modulo \(M\); their primality is immaterial. The number \(N=(p+S)^2-M\) lies strictly between \((p+S-1)^2=N-2S\) and \((p+S)^2\). Use a nonnegative compact gate equal to one on \([M/4,3M/4]^2\) and supported in \([M/8,7M/8]^2\), for example a product of polynomial smoothstep plateaus with the needed seam order. Each occupied full residue has at most one word because each outer side has length less than \(M\). For \(2\le j\le S/8\) the distinct unit words
\[
 (x_j,y_j)=(p+Sj,q-Sj),\qquad n_j=N+M(2j-j^2)
\]
lie on the plateau and satisfy the product congruence. Their first operands are distinct modulo \(M\). The word at \(j=2\) is true and every \(j\ge3\) in this sequence is false. On these classes the moments are exactly \(m_k=z(n_j)^k\), including \(m_0=1\). Consequently every common polynomial of weighted degree \(d\) restricts to an ordinary polynomial \(P(a)\) of degree at most \(d\) in \(a=1-z(n_j)\).

Write \(a_j=[\exp(\alpha j(j-2))-1]^2\), \(\alpha=M\log(2)/N\). The quantity \(a_j/j^4\) is increasing for \(j\ge3\), because \((e^u-1)/u\) is increasing for \(u>0\) and \(j(j-2)/j^2\) increases. Put \(m=\lfloor S/64\rfloor\), and consider the \(m+1\) false nodes \(a_3,a_8,a_{16},\ldots,a_{8m}\). On the latter \(m\) nodes alone, the absolute Lagrange weight at zero for node \(a_{8i}\) is at most the corresponding weight on \(1^2,\ldots,m^2\). Indeed for \(k>i\), \(a_{8i}/a_{8k}\le(i/k)^4\le(i/k)^2\), and the same inequality with indices interchanged bounds the factors for \(k<i\). The square-grid weight is
\[
       \prod_{k\ne i}\frac{k^2}{|k^2-i^2|}
       = \frac{2(m!)^2}{(m-i)!(m+i)!}\le2.
\]
On inserting \(a_3\), each of those weights is multiplied by at most \(\rho/(i^4-\rho)\), where \(\rho=(3/8)^4<1/50\). The new node's absolute weight is at most \(\exp(2\rho/(1-\rho))\), since \(a_3/a_{8i}\le\rho/i^4\) and \(\sum_{i\ge1}i^{-4}<2\). The sum of all absolute weights is therefore at most \(\exp(2\rho/(1-\rho))+4\rho/(1-\rho)<1.2\).

If \(d\le m\), interpolation on these false nodes and \(|P(a_j)|\le1/4\) give \(|P(0)|<0.3\). A correct value at the true node \(a_2=0\) requires \(|P(0)|\ge3/4\). Thus \(d>m=\Omega(N^{1/4})\). For any other fixed error \(0<\epsilon<1/2\), replace the spacing eight by a sufficiently large integer \(B\), using \(\lfloor S/(8B)\rfloor\) regular nodes. The weight sum tends to one as \(B\) increases, so it can be made smaller than \((1-\epsilon)/\epsilon\). The constant in the degree bound can depend on \(\epsilon\).

On this family the factors are explicit. The degree test establishes a limitation of polynomial substitution in unmarked moments, including a polynomial of Hankel entries. The rational expression above has a different form. Cancellation only in the final signed aggregate, extra operand marks, and coefficients selected separately for each residue also fall outside the test.
