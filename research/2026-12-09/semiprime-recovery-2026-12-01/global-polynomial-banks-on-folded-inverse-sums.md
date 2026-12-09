# Global polynomial banks on folded inverse sums

Let \(M=2^m\), \(m\ge3\), and let \(N\) be odd. The canonical inverse graph consists of the \(M/2\) ordered words
\[
 \Gamma_N=\{(x,y):1\le x,y<M,\ x,y\text{ odd},\ xy\equiv N\pmod M\}.
\]
Supply an integer \(\beta\), reduce it modulo \(M\), and write \(c(x,y)=[x+\beta y]_M\). Let \(n(c)\) be the number of words at label \(c\). For odd \(\beta\), replacing \(y\) by \([\beta y]_M\) gives the ordinary folded-sum histogram at product key \(\beta N\bmod M\). The [folded-sum construction](../physical-and-modular-sums-on-the-dyadic-inverse-permutation.md#all-modular-bins-at-once) therefore acquires the nonzero histogram as \(O(m)\) disjoint arithmetic progressions, each with a constant positive integer multiplicity, in polynomial bit work.

For even \(\beta\) the histogram is particularly simple: every odd label has exactly one word, and every even label has none. In the 2-adic residue ring,
\[
 \left(x+\frac{\beta N}{x}\right)-\left(x'+\frac{\beta N}{x'}\right)
  =(x-x')\left(1-\frac{\beta N}{xx'}\right).
\]
The second factor is odd, so the map on odd residues preserves the valuation of every difference and is a bijection. Given an odd label \(c\), its unique odd root of
\(x^2-cx+\beta N=0\bmod M\) is acquired by one-bit Hensel lifting: the derivative \(2x-c\) is odd, so each odd root has exactly one successor. Set \(y=[Nx^{-1}]_M\). This costs polynomial work in \(m\) and the written input. Thus fixed \(\beta=2\) already gives a single-progression global domain with a bijective public label. This specialization was supplied in the companion discussion of the folded histogram; the proof is included here.

This note uses these acquired histograms to construct a global feature bank, including unknown coherent coefficient choices.

Supply a row \(v(c)\) of \(p\) complex-rational polynomials of numerical degree at most \(d\), and a common nonnegative weight
\[
 w(c)=\prod_{\nu=1}^k |P_\nu(c)|^{e_\nu},                         \tag{1}
\]
where the \(P_\nu\) are written real-rational polynomials and the \(e_\nu\) are signed binary integers. Discard zero exponents first. A negative-power zero at an occupied label is reported as a pole; positive-power zeros may remove labels. Every degree, coefficient height, exponent bit length, and the number of written readings is charged. There is no requirement that the numerical exponents be small. Put
\[
 \mu(c)=n(c)w(c),\qquad
 G=\sum_c\mu(c)v(c)^*v(c)
   =\sum_{(x,y)\in\Gamma_N}w(c)v(c)^*v(c).                       \tag{2}
\]
There is a deterministic algorithm returning a factored relative \(2^{-b}\) approximation of \(G\), preserving its exact kernel, in time polynomial in the written input and \(b\). In the same fixed frame, Gram matrices clipped to any supplied label interval have fine additive approximations. There is also an exact expected-polynomial sampler for the global leverage law of this bank, including its normalization. A bounded-work randomized sampler with total-variation error \(2^{-b}\) has polynomial cost in \(b\) and the input. These are label-prefix statements, not operand-prefix or true-product Gram statements.

## Scalar calculations and actual weighted pivots

On a histogram progression write \(c=a+hz\) on its actual integer parameter interval. Multiplicity is constant there. The [univariate signed-power theorem](../fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) applies to (1) after substitution. It detects zeros and poles and returns fine relative positive sums in scientific notation. Its proof also supplies a constant-factor maximum and an actual maximizing candidate on any eligible subset described by polynomial sign intervals: approximate the log weight uniformly to a fixed constant, then maximize the resulting rational polynomial on each integer panel. Selecting the best approximate value over all panels gives at least half the largest eligible weight. This requires no exact comparison of enormous power products.

Use the measure \(\mu\), including the histogram multiplicity, in that maximum calculation. Suppose previously selected evaluation rows span \(V\). Compute a complex-rational basis \(a_j\) of their right nullspace. The ordinary real polynomial
\[
 A(c)=\sum_j|v(c)a_j|^2
\]
is positive exactly where the evaluation row lies outside \(V\). Its zero and positive sign intervals on each progression are acquired by the same discrete sign algorithm. Intersect them with the positive support of \(w\). If none remains, the final row span has been acquired. Otherwise choose an actual label \(c_i\) with
\[
 \mu_i:=\mu(c_i)\ge\tfrac12
       \max\{\mu(c):v(c)\notin V,\ \mu(c)>0\}.                 \tag{3}
\]
Repeat at most \(p\) times. Rank zero gives the exact zero Gram and no sampling law. The pivot labels have \(m\) bits. Nullspaces are computed from the original selected evaluation rows, whose minors bound all coefficient heights polynomially in the input; no iterative height assumption is used.

Let \(r\) be the final rank and \(B\) the \(r\)-by-\(p\) matrix of selected rows. Choose an invertible \(r\)-column minor. It gives an ordinary polynomial row \(\ell(c)\), with polynomial coefficient heights, satisfying
\[
 v(c)=\ell(c)B\quad(\mu(c)>0),\qquad
 \ell(c_i)=e_i^T.                                              \tag{4}
\]
If \(\ell_i(c)\ne0\), the evaluation row was outside the span before pivot \(i\); hence (3) gives \(\mu(c)\le2\mu_i\).

Choose compact dyadic scales \(s_i=2^{a_i}\) with
\(1/2\le s_i/\sqrt{\mu_i}\le2\), by guarded log evaluation. The signed integer exponents \(a_i\) have polynomial bit length, even when the ordinary expanded scales would be enormous. Define
\[
 D_s=\operatorname{diag}(s_i),\quad f(c)=\ell(c)D_s^{-1},\quad
 G_f=\sum_c\mu(c)f(c)^*f(c).
\]
The actual pivot contributions give
\[
 G_f\succeq\operatorname{diag}(\mu_i/s_i^2)\succeq I/4.         \tag{5}
\]
This is the weighted-pivot construction of the [fine polynomial Gram theorem](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md#one-calculation-for-a-whole-polynomial-space). Here its maximum operation is acquired from the one-dimensional log-polynomial calculation, so arbitrary signed polynomial powers replace the earlier reciprocal-affine envelope.

## Fine entries without expanding the scales

For an entry \(ij\), let \(P(c)=\overline{\ell_i(c)}\ell_j(c)\). On its support,
\[
 \frac{\mu(c)}{s_i s_j}
 \le\frac{2\min(\mu_i,\mu_j)}{s_i s_j}\le8.                   \tag{6}
\]
The same bound applies to the support of either real or imaginary part of \(P\). Split each of those ordinary rational polynomials into constant-sign integer runs on each histogram progression. On a nonzero run, the positive scalar supplier sums
\(n(c)w(c)|\operatorname{Re}P(c)|\), or its imaginary counterpart, by adding one exponent-one polynomial reading. Divide the returned scientific scale by \(s_i s_j\) only after that positive sum has been computed, and then restore the run's sign.

For example, a coefficient bound gives a computable polynomial-size integer \(C\) such that
\[
 8M\max_{c\in[0,M)}(1+|P(c)|)\le2^C
\]
for every entry. Thus the sum of the absolute normalized terms in each signed entry is at most \(2^C\). Asking the scalar calls for \(b+C+O(\log(p+m+2))\) relative bits makes their signed combination accurate to absolute \(2^{-b}\). Compact exponent addition and subtraction suffice. Terms certified below the final absolute budget may be discarded; retained normalized mantissas have polynomial length. Neither the polynomial \(f\) nor products of its coefficients with widely separated scale exponents are expanded.

This gives every entry of \(G_f\) to arbitrary fine absolute accuracy. It also gives entries of
\[
 G_f(I)=\sum_{c\in I}\mu(c)f(c)^*f(c)                           \tag{7}
\]
for any supplied label interval \(I\), using the same frame and bounds. A written union of intervals costs its actual number of pieces. It follows from (6) that \(\|G_f\|\le2^{C_0}\) for a computable polynomial-size integer \(C_0\), after including \(r\). Symmetrizing entrywise errors at most \(2^{-b}/(16r)\) gives operator error at most \(2^{-b}/16\). By (5), this implies the requested relative error for \(G_f\). Return
\[
 \widehat G=B^*D_s\widehat G_fD_sB.                            \tag{8}
\]
The factorization preserves the exact nullspace. An individual clipped Gram need not be conditioned; only its additive accuracy in the fixed global frame is claimed.

## A global leverage sampler with a precision invoice

For \(r>0\), define the label probabilities
\[
 p(c)=\frac{\mu(c)}r f(c)G_f^{-1}f(c)^*,\qquad
 F(h)=\sum_{c\le h}p(c)
     =\frac1r\operatorname{tr}(G_f^{-1}G_f([0,h])).              \tag{9}
\]
They are nonnegative and sum to one. Equation (5) gives \(\|G_f^{-1}\|\le4\); (7) is positive semidefinite and at most \(G_f\). Consequently ordinary rational inversion of a sufficiently accurate normalized matrix, followed by the trace calculation, approximates any \(F(h)\) to absolute \(2^{-q}\) at polynomial cost in the input and \(q\). Explicitly, operator error \(\varepsilon<1/8\) in \(G_f\) gives an invertible estimate with inverse error at most \(32\varepsilon\). Choosing root and clipped entry precision \(q+C_0+O(\log(r+2))\) pays both inverse and trace errors. This computation uses only the bounded normalized matrices, not expanded scales or a pseudoinverse of the original Gram.

Draw one uniform binary fraction \(U\in[0,1]\) and perform inverse-CDF binary search over the integer label range. Compare \(U\) to the certified interval for each requested \(F(h)\), refining both until the intervals are disjoint. Equality has probability zero. The number of comparisons is at most \(m+1\). There are at most \(M+1\) possible CDF thresholds, whether or not they are visited. At precision \(q\), failure to resolve a comparison requires \(U\) to be within \(O(2^{-q})\) of one of those thresholds. A union bound gives probability at most \(O(M2^{-q})\). This is an analysis bound; the thresholds are not enumerated.

Starting at \(q=m+O(1)\), the required additional precision has an exponential tail. Hence this is an exact sampler in expected polynomial bit work, including all random bits and calls at refined precision. Alternatively stop at \(q=m+b+O(1)\); on an unresolved event return any positive-support pivot label. This couples to the exact law with failure probability at most \(2^{-b}\), giving the stated total-variation guarantee in polynomial bounded work.

Given the sampled label and odd \(\beta\), solve \(x^2-cx+\beta N=0\bmod M\). Its odd roots have a constant-size disjoint arithmetic-progression description with exact counts. Choose uniformly among them without listing them, then set \(y=[Nx^{-1}]_M\). For even \(\beta\), use the unique odd root just described. The resulting actual graph word has probability
\[
 \Pr(x,y)=\frac{w(c)}r f(c)G_f^{-1}f(c)^*.                      \tag{10}
\]
For odd slopes the nonzero dyadic quadratic-root count is a power of two, as in the histogram formula. Uniform indexing therefore uses exactly its logarithm in fair bits, followed by the progression lookup; no numerical root list or unbounded rejection is needed. For even slopes there is one root. This step has polynomial bounded work and preserves the bounded-work approximate sampler. Uniformity within a nontrivial label fiber is necessary for (10), since the feature row is constant there.

## Visibility and its remaining selection premise

Let \(T\subseteq\Gamma_N\) be any specified set in the proof, and let
\[
 G_{f,T}=\sum_{(x,y)\in T}w(c)f(c)^*f(c).
\]
If some nonzero coefficient direction in the supplied bank gives \(T\) an energy fraction at least \(\eta\), then
\[
 \Pr\{(x,y)\in T\}
 =\frac1r\operatorname{tr}(G_f^{-1}G_{f,T})\ge\frac\eta r.      \tag{11}
\]
This is the established [leverage receiver](../product-gram-histograms-and-visible-factor-pairs.md#sampling-without-a-supplied-direction). The new work here supplies its global measurements and normalized sampler for the folded polynomial bank, including the binary-power precision issue. The algorithm does not need the successful coherent coefficients.

For factoring take \(M>N\) and let \(T\) be the proper exact pairs \(xy=N\). Verify every sampled word directly. Expected work under the visibility promise is \(O(r/\eta)\) times the polynomial sampling cost; repeated trials give the usual certified-success probability. In the \(\beta=1\) case one may instead test the sampled label by the integer quadratic \(X^2-cX+N\): every proper factor-pair sum is less than \(N+1\le M\), so it is an unfolded label in this range. This can succeed on a label even if the uniform fiber word would have been false. Primality and perfect-power preprocessing, followed by recursive verified splitting, gives complete factoring only if affordable visible banks are supplied on the required composite inputs.

No true-product Gram, general operand-prefix Gram, or visibility test was acquired. The weight, polynomial space and all parameter choices are written inputs. Choosing a short bank with all-input visibility remains open. For odd slopes the folded histogram's loss of physical carry information has not been reversed. Even slopes avoid label collisions and give a bijective, cheaply invertible public coordinate, but no useful coefficient or weight selector is inferred from that fact. In both cases the bank is global and every row depends only on its supplied folded coordinate.
