# Exact sampling from convex lattice levels in the plane

Let \(\Omega\subset\mathbb Z^2\) be a finite domain, \(w:\Omega\to[0,\infty)\), and \(Z=\sum_{x\in\Omega}w(x)>0\). Integer optimization over suitable approximations to the upper level sets of \(w\) gives an exact sampler for \(w/Z\) and a randomized relative approximation to \(Z\). The construction uses a planar lattice envelope with an exactly known size. It never requests the number of points in a level set.

## Inputs and scale

Call a finite set \(S\) lattice-convex if \(S=\operatorname{conv}(S)\cap\mathbb Z^2\). Suppose \(\Omega\) is lattice-convex, with exact point membership. An integer support query in a given integer direction returns a maximizing point in \(S\), or reports that \(S\) is empty. Require these queries for \(\Omega\) and for a lattice-convex proxy \(S_\lambda\) at each requested dyadic threshold \(\lambda>0\). For a known \(c\ge1\) require
\[
  \{x\in\Omega:w(x)\ge\lambda\}\ \subseteq\ S_\lambda\
   \subseteq\ \{x\in\Omega:w(x)\ge\lambda/c\}.
\]
The proxies may depend on the threshold independently. The case \(c=1\) uses the actual integer level sets.

Write \(w_*=\max_\Omega w\). Use a dyadic power \(M\) with \(w_*\le M\le Cw_*\) for known \(C\ge1\). Such a scale can also be found from integers \(\ell\le u\) with \(2^\ell\le w_*\le2^u\). At an integer midpoint \(j\), a nonempty \(S_{2^j}\) certifies \(w_*\ge2^j/c\), so replace \(\ell\) by \(j\). An empty proxy certifies \(w_*<2^j\), so replace \(u\) by \(j\). These updates preserve \(2^\ell/c\le w_*\le2^u\). Stop at \(u-\ell\le1\) and use \(M=2^u\), \(C=2c\). The search takes \(O(1+\log_2(1+u_{\rm initial}-\ell_{\rm initial}))\) support calls even if the proxies are not nested.

At a supplied legal site require certified absolute approximations to \(w(x)/M\) of error \(2^{-b}\), with the work as a function of \(b\) charged. Represent a power of two by its integer exponent if that exponent is large. In that convention the support and approximation procedures must accept the compact scale. The positivity promise or a separate test for \(Z=0\) is needed to specify a sampling law.

## An envelope from four support directions

For a nonempty lattice-convex set \(S\) with positive horizontal width, take points \(a,b\) at the leftmost and rightmost horizontal coordinates. Maximize and minimize \(\det(b-a,x-a)\) on \(S\). Both are support queries because \(b-a\) is fixed. Take an extremizer \(c_0\) of largest absolute determinant, put \(B=[b-a,\ c_0-a]\), and set \(D=|\det B|\).

If \(D>0\), write \(x=a+B(u,v)^\top\). Determinant extremality gives \(|v|\le1\). With \(\vartheta=(c_{0,1}-a_1)/(b_1-a_1)\in[0,1]\), horizontal extremality gives \(0\le u+\vartheta v\le1\), hence \(-1\le u\le2\). The envelope
\[
   P=\bigl(a+B([-2,3)\times[-1,2))\bigr)\cap\mathbb Z^2
\]
contains \(S\). Each of its 15 half-open fundamental parallelograms has one representative of each coset of \(B\mathbb Z^2\), so \(|P|=15D\). The integer triangle with vertices \(a,b,c_0\) lies in \(\operatorname{conv}(S)\). By Pick's theorem the triangle contains at least its area \(D/2\) in lattice points, counting its boundary. Thus \(|P|\le30|S|\).

To sample uniformly from \(P\), use the column Hermite normal form of \(B\) to draw a uniform coset representative \(v_0\). The rectangular ranges of residues modulo its two positive diagonal entries represent the \(D\) cosets. Subtract \(B\lfloor B^{-1}v_0\rfloor\), with componentwise floor, to move the representative into \(B[0,1)^2\). Add \(a\) and the translate of one of the 15 cells chosen uniformly. All matrix operations use two-dimensional integer or rational arithmetic. Uniform integers in binary-specified ranges can be drawn exactly by rejection from fair bits in expected polynomial bit work.

When \(D=0\), \(a,b\) bound a segment on a primitive integer line. All lattice steps between them lie in \(S\), so that segment itself gives an exact envelope and a uniform draw by one integer index. On a vertical set use vertical extrema to obtain the segment or singleton. For an empty set take \(|P|=0\). These constructions give \(|P|\), a uniform draw whenever \(|P|>0\), and \(|S|\le|P|\le30|S|\) in all dimensions that occur here.

## Vertical layers and exact acceptance

Build the domain envelope \(P_\Omega\) and set \(J=\lceil\log_2|P_\Omega|\rceil\). In normalized height \(v\in(0,1]\), take layers \((l_j,2l_j]\) with \(l_j=2^{-j-1}\), \(0\le j<J\). For each layer use the envelope \(P_j\) of \(S_{Ml_j}\). For the bottom layer \((0,2^{-J}]\) use \(P_\Omega\), including every legal site however small its positive weight. If \(J=0\) only the bottom layer occurs. The total normalized envelope volume is the explicit dyadic number
\[
       V=\sum_{j=0}^{J-1} l_j |P_j|+2^{-J}|P_\Omega|.
\]
Multiply the summands by \(2^J\) to choose a layer with probabilities proportional to these volumes using integer arithmetic. Draw \(x\) uniformly from its envelope and \(v\) uniformly in its height interval, independently. Reject if \(x\notin\Omega\). Otherwise accept \(x\) just when \(v\le w(x)/M\).

The proposal has constant density \(1/V\) on the union of the layer envelopes, with counting measure on sites and Lebesgue measure on height. At every legal \(x\), this union covers the entire interval \(0<v\le w(x)/M\). The vertical layers are disjoint, so the accepted measure at \(x\) is exactly \(w(x)/(MV)\). Repeating with fresh randomness until acceptance samples \(w/Z\) exactly.

For \(t=w(x)/M\), the level inclusion implies that \(x\) belongs to \(S_{Ml_j}\) only when \(l_j\le ct\). Summing the geometric series gives \(\sum_{l_j\le ct} l_j\le2ct\). The 30-fold envelope bound now gives
\[
      V\le60c\, Z/M+1,\qquad
      p_{\rm acc}=Z/(MV)\ge 1/(60c+C).
\]
The bottom volume is at most one by the choice of \(J\). Alternatively \(J=\lceil\log_2(C|P_\Omega|)\rceil\) makes it at most \(1/C\) and gives \(p_{\rm acc}\ge1/(60c+1)\). The construction uses \(O(J+1)\) support queries after scale bracketing. A supplied box with \(B_0\)-bit coordinates gives \(J=O(B_0+1)\) for the first choice. One can also obtain this bound from the extrema and the computed envelope size.

Only a finite prefix of the uniform height is needed almost surely. In a layer of width \(2^{-j'}\), reveal the first \(b\) fractional bits of a single uniform relative position and approximate \(w(x)/M\) to error \(2^{-j'-b-2}\). Compare the resulting certified intervals and refine until they separate. Given the layer and \(x\), the probability of ambiguity after \(b\) bits is \(O(2^{-b})\), since the unresolved heights lie within \(O(2^{-j'-b})\) of a fixed value. A boundary equality has probability zero. Polynomial work per precision request in the written input, \(J\), and \(b\) therefore gives polynomial expected work per trial. The algorithm uses domain membership and weak point evaluation during acceptance. Exact comparisons with level thresholds are needed only insofar as the supplied support procedures require them.

## Relative estimate of the normalizer

Count acceptances in independent one-trial proposals, retaining the failures. Their mean \(\widehat p\) gives the estimate \(MV\widehat p\) of \(Z\). The multiplicative Chernoff bound gives relative error at most \(\varepsilon\), \(0<\varepsilon<1\), with failure probability at most \(\eta\) using \(O((60c+C)\varepsilon^{-2}\log(2/\eta))\) trials under the first choice of \(J\). The longer bottom cutoff replaces \(C\) in this trial bound by one.

For polynomial-time support, domain membership and weak evaluation, a polynomially bounded \(c\), and the bracketed scale with \(C=2c\), this yields a fully polynomial randomized approximation scheme. To enforce a worst-case time bound on the estimating procedure, first take a batch with failure at most \(1/8\), cap it at eight times a proved upper bound for its expected running time, and give an aborted batch an arbitrary value. The union bound and Markov's inequality leave at least \(3/4\) correct probability per batch. The median of \(O(\log(2/\eta))\) independent capped batches has the stated confidence. Output \(M\) times the rational estimate \(V\widehat p\), allowing a binary exponent when the scale requires that format. Writing an expanded rational output has its own length cost. The exact sampler itself uses expected running time. Its cost includes acquiring every support extremizer and executing the approximation procedure at the requested precisions.
