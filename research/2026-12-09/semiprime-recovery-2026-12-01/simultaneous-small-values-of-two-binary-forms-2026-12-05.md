# Counting and listing simultaneous small values of two binary forms

Let \(f,g\in\mathbb Z[X]\) be coprime over \(\mathbb Q\), with respective degrees \(d,e\ge1\) and nonzero resultant divisible by \(N\ge2\). A shared root modulo \(N\) suffices for divisibility by the integral resultant identity, even if degrees drop after reduction. Denote the homogeneous forms by \(F(U,V)=V^df(U/V)\) and \(G(U,V)=V^eg(U/V)\). Fix a rational slope interval \(I=[s,s+\lambda]\), with \(\lambda>0\), integer denominator limit \(V_0\ge2\), and positive rational value bounds \(A,B\).

Consider the actual primitive pairs \((u,v)\) in
\[
   V_0/2<v\le V_0,\qquad u/v\in I,\qquad |F(u,v)|\le A,\quad |G(u,v)|\le B.
\]
They are contained in the following list of reduced fractions, evaluated against the original polynomials:
\[
   S=\left\{x=u/v\in I:\ 1\le v\le V_0,\ 
       |f(x)|\le A(2/V_0)^d,\ |g(x)|\le B(2/V_0)^e\right\}.
\]
Here the positive denominator and coprimality determine the pair uniquely from its slope. Write \(m=|S|\), \(D=\max(d,e)\). Then either \(m\le D\), or
\[
                m \le 48 V_0\sqrt{\lambda}
                     \left(\frac{A^eB^d}{N}\right)^{1/(2de)}.       \tag{1}
\]
With dense coefficient lists, the entire list of actual pairs can be found deterministically in \((m+1)\) times a polynomial in the written input length. The bound concerns actual simultaneous small values, including exceptional small values in a box whose general coefficient bounds are much larger.

## Interpolation on the ordered fractions

Assume \(m>D\). Write \(x_0<\cdots<x_{m-1}\) for the fractions in \(S\), and \(z_i=(x_i-s)/\lambda\). Distinct reduced fractions of denominator at most \(V_0\) are at least \(V_0^{-2}\) apart, by cross-multiplication. Thus \(z_j-z_i\ge(j-i)/(\lambda V_0^2)\) for \(i<j\), and \(z_i\in[0,1]\).

Set \(h=\lfloor(m-1)/d\rfloor\ge1\) and interpolate \(\widetilde f(Z)=f(s+\lambda Z)\) at \(z_0,z_h,\ldots,z_{dh}\). The \(j\)-th Lagrange denominator has absolute value at least
\[
   (h/(\lambda V_0^2))^d j!(d-j)! .
\]
The coefficient \(\ell^1\) norm of the numerator is at most \(2^d\), because each factor \(Z-z_i\) has norm at most two. Summing the interpolation terms gives the coefficient bound
\[
\begin{aligned}
   \|\widetilde f\|_1
     &\le A(2/V_0)^d 2^d(\lambda V_0^2/h)^d
          \sum_{j=0}^d\frac{1}{j!(d-j)!} \\
     &= A(8\lambda V_0/h)^d/d!
     \le A(16\exp(1)\lambda V_0/m)^d .
\end{aligned}
\]
The last step uses \(d!\ge(d/\exp(1))^d\) and \(m\le(h+1)d\le2hd\). Apply the same argument to \(\widetilde g(Z)=g(s+\lambda Z)\) with degree \(e\), using its own integer stride.

The affine change of variable scales the absolute resultant by \(\lambda^{de}\). This follows from the root formula, because the leading coefficient of \(f\) is multiplied by \(\lambda^d\) and \(\widetilde g\) on the transformed roots has its original values. Hadamard's inequality on the transformed Sylvester matrix now gives
\[
 \lambda^{de}N
 \le|\operatorname{Res}(\widetilde f,\widetilde g)|
 \le \|\widetilde f\|_1^e\|\widetilde g\|_1^d
 \le A^e B^d(16\exp(1)\lambda V_0/m)^{2de}.
\]
Taking the \(2de\)-th root and using \(16\exp(1)<48\) proves (1). This derivation uses the classical resultant bound for supplied forms. The interpolation step uses the spacing of the actual qualifying rational slopes. [Coxon, Lemma 3.1](https://arxiv.org/pdf/1412.6011#page=4)

## Exact listing without scanning the denominator range

Use the four boundary polynomials \(f\pm A(2/V_0)^d\) and \(g\pm B(2/V_0)^e\), together with the two linear chart boundaries. Clear denominators and take the squarefree part of their product. All degrees and coefficient bit sizes remain polynomial in the written inputs. Isolate its distinct real roots in rational intervals and refine to closed brackets of width strictly less than \(V_0^{-2}\) with pairwise disjoint closures. Each refined bracket can be taken strictly inside its original open isolating interval. Polynomial bit complexity for this step follows from deterministic real root isolation and refinement. Clip the brackets to \(I\), preserving any endpoint root. The closed brackets and their complementary open gaps partition \(I\). [Sagraloff–Mehlhorn, root isolation and refinement](https://arxiv.org/abs/1308.4088)

In a bracket, at most one reduced fraction of denominator at most \(V_0\) can occur. On a gap, the signs of all four boundary polynomials are constant. The gap therefore either contributes every eligible fraction or none. Determine its signs by one exact rational substitution. Test a fraction found in a bracket by the two exact inequalities, including equality. Repeated boundary roots and isolated equality points require no separate numerical assumptions.

The subroutine for any rational interval is integer linear feasibility in two variables. Look for integers \(u,v\) with \(1\le v\le V_0\) and \(u/v\) in the interval. For an endpoint \(a/b\), \(b>0\), a lower strict bound is \(bu-av\ge1\), a lower weak bound is \(bu-av\ge0\), and the upper bounds use the opposite sign. Fixed-dimensional integer linear programming costs polynomial time in the bit length. A returned pair can be reduced without leaving the interval or increasing the denominator. If the subroutine is posed as decision only, binary searches with added linear coordinate bounds recover a witness in polynomial bit time because the interval for \(u/v\) is bounded. [Lenstra, fixed-dimensional integer programming](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf)

Use one feasibility call per bracket. For each accepted gap, subdivide by rational midpoints, assigning each midpoint to only one child, and prune infeasible intervals. Stop at width strictly less than \(V_0^{-2}\), when the witness is unique as a reduced fraction. The subdivision depth is \(O(1+\log(1+\lambda V_0^2))\), with polynomial bit size at every rational endpoint. At each depth the feasible intervals are disjoint and each contains an output, so the number of failed child calls is also bounded by twice the number of feasible parent calls. Including empty gaps and brackets, the work is \((m+1)\) times a polynomial in the written inputs. Finally filter the fractions by the original denominator band and the exact homogeneous inequalities. The intermediate list can be traversed depth first with polynomial auxiliary storage.

## Consequence at the quarter scale

Put \(n=\log N\), \(Q_N=n^{1/4}(\log n)^{3/4}\) and \(\log_+x=\max(0,\log x)\). Suppose \(\log V_0+\tfrac12\log_+\lambda=O(Q_N)\), \(\log A,\log B=O(\sqrt{n\log n})\), and \(d,e\le n^{3/8-\epsilon}\) for fixed \(\epsilon>0\). Then
\[
 e\log A+d\log B=O(n^{7/8-\epsilon}\sqrt{\log n})=o(n),\qquad
 2de\log_+(48 V_0\sqrt{\lambda})=O(n^{1-2\epsilon}(\log n)^{3/4})=o(n).
\]
In particular \(N>A^e B^d(48V_0\sqrt{\lambda})^{2de}\) for sufficiently large \(N\). The right side of (1) is then below one and \(m\le D\). This sparsity conclusion gives polynomial input-bit work for the complete small-value list in this degree range, even if the numerical denominator range is exponential in \(Q_N\). If all written inputs have polynomial size in \(n\), the work is polynomial in \(n\).

This result assumes the two forms are supplied. It bounds and lists the candidates in the stated simultaneous low-value region. Larger degrees, other relations and smooth values above the thresholds remain outside the count. The original joint matching and saved-root probability and all-input \(L_N[1/4]\) bound remain open.
