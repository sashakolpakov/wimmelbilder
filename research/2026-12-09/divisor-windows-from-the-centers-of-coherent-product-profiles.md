# Divisor windows from the centers of coherent product profiles

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), and let \(P\ge E\ge N\) be integers supplied in binary. Use the full integer domain \(2\le x<y<N,\ xy\ge N\). Set \(d=y-x,\ r=((x+y)/d)^2\), and supply distinct rational \(t_i<((N+1)/(N-3))^2\), \(1\le i\le k\). The profiles are
\[
 f_i(x,y)=d^{-E}(r-t_i)^{-P}.
\]
Suppose a complex combination \(F=\sum_i a_i f_i\) has positive total squared mass and its squared mass on \(xy=N\) is at least \(2^{-b}\) times its total. There is a deterministic list of divisor windows computed from the poles individually, \(N,P,E,b\) and the written heights. At least one test returns a verified factor. The coefficients \(a_i\) are unnecessary. The bit cost is polynomial in \(k,L,\log P,\log E,b\) and the pole heights. Squares and even inputs can be factored directly for this purpose.

For a pole with \(t_i<1\), its center is the point \((X_i,N/X_i)\) of the real hyperbola solving
\[
  \frac{4N X_i^2}{(N-X_i^2)^2}=\alpha_i,\qquad
  \alpha_i=\frac{1-t_i}{2P/E-1},\qquad 0<X_i<\sqrt N .       \tag{1}
\]
The window construction uses \(\lfloor X_i\rfloor\). It requires only binary search with a rational predicate after clearing denominators in (1). The left side increases strictly. If the integer being tested is exactly \(\sqrt N\), its cleared predicate is false. Poles with \(t_i\ge1\) have no interior center.

Let \(B\ge 2L+3\) also bound the bit lengths of the absolute numerators and positive denominators of the \(t_i\). For \(k\ge1\) put
\[
 \delta=2^{-(6B+2)\binom{k}{2}}/k!,\quad C=k!/\delta,\quad
 D=4+b+2L+\lceil\log_2(kC)\rceil .                           \tag{2}
\]
An integer upper bound for \(D\) from bit lengths suffices. If the domain or the bank is empty there is no positive-mass direction. The guarantee applies for arbitrary composite inputs and includes inputs with several true words.

## A comparison to the \(k\)-th distinct ray

A ray is a primitive positive direction in the \((x,y)\) plane. For column \(i\) let \(M_i\) be its \(k\)-th largest maximum on a distinct populated ray when there are at least \(k\) rays. Distinct rates \(r\) correspond to distinct rays. The relative determinant bound for \((r-t_i)^{-P}\) applies with the common positive row multiplier \(d^{-E}\). On a choice of \(k\) distinct rays maximizing the assignment product \(V\), the determinant magnitude is at least \(\delta V\). Each cofactor for column \(i\) is at most \((k-1)!V_{-i}\), where the best product for the other columns satisfies \(V_{-i}M_i\le V\). Evaluating \(F\) on these words and applying Cramer's rule gives
\[
                  |a_i| M_i\le C\|F\|_\infty.                  \tag{3}
\]
There is a true word \((p,q)\), \(p<q,\ pq=N\), with \(|F(p,q)|\ge2^{-b/2}\|F\|_\infty/N\) by the mass hypothesis and the word count. Some column in the sum has \(|a_i| f_i(p,q)\ge |F(p,q)|/k\). Thus when \(M_i\) exists the chosen column satisfies \(\log(M_i/f_i(p,q))<D\), with natural log. The same comparison works for every common \(P\) in the statement. These inequalities are used only in the proof. [Quantitative determinant bound](a-quantitative-bound-for-cauchy-power-determinants.md) · [Maximizing assignment and native factor search](factor-candidates-from-coherent-cauchy-powers-on-the-product-cap.md)

## Integer comparisons near any true factor angle

On the real hyperbola write \(v=\log(4xy/d^2)\), parameterize \(x=x(v),\ y=N/x(v)\), and put \(\lambda(v)=xd/(x+y)\). Then
\[
 d=2\sqrt N e^{-v/2},\quad
 x=\frac{2N}{\sqrt{d^2+4N}+d},\quad
 x'(v)=\lambda(v)/2,\qquad
 \frac{\min(x,d)}3\le\lambda(v)\le \min(x,d).
 \tag{4}
\]
Writing \(z=e^{-v/2}\) gives \(\lambda=xz/\sqrt{1+z^2}\). Both \(|(\log x)'|\) and \(|(\log\lambda)'|\) are at most \(1/2\). For the latter, the two terms in the log derivative have opposite signs and each has magnitude at most \(1/2\). The same bound holds for \(\log y\) and \(\log d\). In particular these scales stay within a factor of two of their values at \(v_*\) throughout \(|v-v_*|\le1\), where \(v_*\) denotes the true word. Write \(\lambda_*=\lambda(v_*)\).

For any word, continue to use \(v=\log(4xy/d^2)\). With \(h_i=1-t_i\), its log profile has the form
\[
 \log f_i=-\frac E2\log(4xy)+g_i(v),\qquad
 g_i(v)=Ev/2-P\log(e^v+h_i).                                  \tag{5}
\]
For \(h_i>0\) put \(A=2P/E-1\ge1\) and \(v_i=\log(h_i/A)\). The derivative at \(v_i+z\), divided by \(E\), is \(A(1-e^z)/[2(A+e^z)]\). It points toward \(v_i\), and its absolute value is at least \(|\tanh(z/2)|/2\ge\min(1,|z|)/8\). For \(h_i\le0\) it points toward smaller \(v\) with magnitude at least \(E/2\) throughout the positive-denominator interval. In this case (5) is used only between legal angles where its denominator is positive. The earlier one-profile comparison considers a fixed separated balanced band. Here the size of the angular neighborhood comes from (4), and \(k\) different rays are needed for (3). [One-profile sensitivity](false-anchor-sensitivity-of-high-complex-product-derivatives.md)

Choose the following quantity for the proof:
\[
       u=4096\left(\frac{k+1}{\lambda_*}
                 +\frac1{\sqrt q}+\sqrt{\frac D E}\right).      \tag{6}
\]
Suppose \(u\le1\). Consider a column having no center within distance \(u\) of \(v_*\), including a column with \(t_i\ge1\). On the uphill side in (5), use the real hyperbola segment with angular displacement between \(u/3\) and \(u/2\) from \(v_*\). By (4) its \(x\)-interval has length at least \(\lambda_* u/24\), so it contains at least \(k\) distinct integers. At each such integer choose the actual word
\[
                   (x,\ \lceil N/x\rceil+1).
\]
These are legal ordered false words. Indeed \(p,d_*\ge\lambda_*\ge4096(k+1)\), so the real \(x\) and gap throughout the segment exceed two, and \(N/x+2<N\). Their ratios are distinct because the first coordinates increase strictly and the positive second coordinates are nonincreasing. At fixed \(x\) increasing \(y\) by at most two changes the angle by at most \(4/d\le8/\lambda_*\), from \(\partial v/\partial y=1/y-2/d\). It costs at most \(2E/q\) in the radial term of (5) since the real \(y\) is at least \(q/2\). Each actual angle therefore has uphill displacement between \(u/4\) and \(3u/4\). Throughout its journey from \(v_*\), the derivative in (5) has magnitude at least \(Eu/32\). Positivity for a pole on the \(h_i\le0\) side holds throughout this journey by monotonicity of \(e^v+h_i\) and positivity at both endpoints.

Every one of these \(k\) rays thus has a word larger in log profile than the true word by at least \(Eu^2/128-2E/q>D\). If fewer than \(k\) rays exist, the same segment in either direction would already exhibit \(k\) of them. Hence under \(u\le1\) the maxima in (3) exist, and the column satisfying (3) must have \(t_i<1\) and \(|v_i-v_*|\le u\). Integration of (4) now gives
\[
           |p-X_i|\le\lambda_*u
             \le4096\left(k+1+\frac{p^{3/2}}{\sqrt N}
                                      +p\sqrt{D/E}\right).
 \tag{7}
\]
All comparisons use the original full integer domain. A guard that removes the comparison words would need its own proof.

If \(u>1\), at least one of the three terms in parentheses in (6) exceeds \(1/12288\). In the first case \(\min(p,q-p)\le 3\lambda_*<36864(k+1)\). In the second \(q<12288^2\), so \(N<12288^4\). In the third \(N\le E<12288^2D\). These alternatives also handle a domain having fewer rays than columns. Check divisors and integer gaps up to \(36864(k+1)\), using the discriminant of \(x(x+d)=N\) for the gaps. If \(N\le\max(12288^4,12288^2D)\), direct division through \(\lfloor\sqrt N\rfloor\) has polynomial cost in the charged data. Bounds can be clipped at the endpoints of the proper ranges.

## The physical windows and their cost

For each \(t_i<1\), compute \(\lfloor X_i\rfloor\). For each possible exact smaller-factor bit length \(h+1\) with \(1\le h\le\lfloor\log_2\sqrt N\rfloor\), intersect \([2^h,2^{h+1})\) with the interval about this integer of radius
\[
  2+\left\lceil4096\left(k+1+
           \sqrt{2^{3(h+1)}/N}+2^{h+1}\sqrt{D/E}\right)\right\rceil.
 \tag{8}
\]
The two radicals may be rounded upwards separately. Test every aligned block of \(2^{w_h}\) consecutive integers in this bit band that meets the interval, \(w_h=\lfloor h^2/L\rfloor\). Each block fixes all but the low \(w_h\) bits of the prospective divisor. The written univariate lattice construction lists and verifies candidates in polynomial bit work per block, including unsuccessful blocks. [Uniform small-root window theorem, Sections 1–3](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

To count the blocks put \(n=\log_2 N\), \(\beta=h/n\le1/2\). The inequalities
\[
  3\beta/2-1/2\le\beta^2,\qquad
  \beta-1/2-\beta^2=-1/4-(\beta-1/2)^2
\]
show that the two radical terms in (8), divided by \(2^{w_h}\), contribute \(O(1)\) and \(O(\sqrt D/N^{1/4})\), respectively. Here \(E\ge N\) and \(h^2/n-w_h\le1+h^2(L-n)/(nL)\le5/4\). The number of tested windows per pole per length is therefore
\[
           O\left(1+\frac{k}{2^{w_h}}+
                         \frac{\sqrt D}{N^{1/4}}\right).       \tag{9}
\]
Any accepted word supplies a proper divisor by exact division. Testing all windows and endpoint cases covers (7). This turns a guarantee about an unknown combination into a search using only centers computed individually from the supplied poles. Neither a sum of profiles nor an integer optimization on the curved cap is required.

On any fixed separated balanced band, for \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(k,B,b\le\exp(O(Q))\), (7) locates a divisor within \(O(N^{1/4})\) of one written center. Such factors occupy \(O(1)\) possible length bands, each with \(2^{w_h}\asymp N^{1/4}\), so each center costs \(O(1)\) windows there. The parameter list may be computed from \(N\); its acquisition cost and probability of including a useful center remain to be established.

Conversely, a tested window containing a proper divisor \(p<q=N/p\) gives an exact rational center \(\alpha=4N/(q-p)^2\) after verified completion. For example, choose \(E=16NL,\ P=2E,\ t=1-3\alpha\). This pole has its angular maximum at the true point by (5). Every false site loses a factor at least \((1+1/N)^E\) in squared amplitude compared with that point, from its radial term alone. At most \(N^2\) such sites give total false squared mass less than the squared mass of this true word. Thus one can actually construct a one-column bank with visibility at least \(1/2\) after finding the factor. Mere proximity of a proposed center supplies a window test; the visibility guarantee for this last construction uses the exact divisor. An all-input method for obtaining a useful pole or physical window at the proposed budget is still missing.
