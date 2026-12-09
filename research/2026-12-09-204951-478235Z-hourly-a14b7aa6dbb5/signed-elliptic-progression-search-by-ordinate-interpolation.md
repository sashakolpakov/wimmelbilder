# A signed search over a progression of elliptic point indices

Let \(n>1\) be odd. Let \(E:y^2=x^3+ux+v\) over \(\mathbb Z/n\) have unit discriminant, and let \(P\) be a written affine point with unit ordinate. For \(p\mid n\) let \(o_p\) be the order of its reduction in \(E(\mathbb F_p)\). Given signed binary integers \(A,D\) and a nonnegative integer \(K\), there is a deterministic algorithm to find a nonzero
\[
                  s=A+Dk,\qquad 0\le k<K,
\]
with \(o_p\mid s\) for some prime \(p\mid n\), or decide that none exists. It returns \(k,s\) and an integer divisor \(g>1\) of \(n\) such that every prime of \(g\) witnesses the divisibility. Its bit work is \(\widetilde O((1+\sqrt K)\operatorname{poly}(L,\ell))\), where \(L\) is the bit length of \(n\) and \(\ell\) is the total written length of \(A,D,K\). Group orders and prime factors are not inputs.

Montgomery's polynomial second stage of ECM tests many pairs of abscissas in nearly linear time in the two list lengths. Abscissas identify points up to sign. Here a second polynomial interpolates the ordinates, making it possible to restrict a search to the specified *signed* differences. The algorithm retains exact interval endpoints and handles coincident abscissas and saturated gcds over a composite ring. [Montgomery, *An FFT Extension of the Elliptic Curve Method of Factorization*](https://cr.yp.to/bib/1992/montgomery.pdf) · [Brent, Kruppa and Zimmermann, §8.2](https://members.loria.fr/PZimmermann/papers/Chap8.pdf#page=6)

## Two lists of indices

Consider baby indices \(b_i\) and giant indices \(a_j\). A match is equality of \([a_j]P\) and \([b_i]P\) over at least one residue field. Their difference is the scalar under test. First suppose all differences are nonzero integers. Work modulo a current divisor \(m>1\) of \(n\), initially \(m=n\). An operation producing a proper factor \(g\) of \(m\) can restart the search on both \(g\) and \(m/g\), retaining the original curve, point and lists.

For each nonzero index \(i\) compute \(\gcd(m,\psi_{|i|}(P))\). At \(p\mid m\), divisibility by \(p\) means precisely that \([i]P\) reduces to infinity. A proper gcd permits the restart. A gcd of \(m\) places the index in the infinity list at every residue prime. Index zero belongs there too. On gcd one, the usual multiplication formulas give affine coordinates \((X_i,Y_i)\bmod m\), negating the ordinate for a negative index. The binary division-polynomial recurrences use the unit \(2Y(P)\), and the coordinate formulas divide by powers of the unit \(\psi_{|i|}(P)\). This takes \(\operatorname{poly}(L,\log(2+|i|))\) bit work. Two indices in opposite lists both marked infinity give a match. If just one list contains such indices, discard those indices. Infinity here is a statement about the residue fields even when the modulus has higher prime powers. [Sutherland, division polynomials and multiplication maps](https://math.mit.edu/classes/18.783/2025/LectureNotes5.pdf#page=10)

Sort the finite babies by their canonical abscissa in \([0,m)\). Within each equal-abscissa group compare every \(Y_i\) with a first ordinate \(Y_0\). If \(Y_i\) equals neither \(Y_0\) nor \(-Y_0\bmod m\), the product \((Y_i-Y_0)(Y_i+Y_0)\) is zero modulo \(m\). At least one factor has a nontrivial gcd with \(m\), and neither gcd can equal \(m\). This gives a proper factor. Otherwise retain one original index for each distinct ordinate. Put the first of each abscissa group in list one and the optional second in list two. This also handles \(Y_0=-Y_0\bmod m\) and ordinates that vanish at only some primes.

Process each of the two lists separately. For a nonempty list of distinct canonical abscissas form
\[
                       F(Z)=\prod_i(Z-X_i)
\]
and evaluate \(F'(X_i)\) at every baby. If one of its gcds with \(m\) exceeds one, some difference \(X_i-X_j\), \(j\ne i\), is a nonunit. Scan the other babies for this single \(i\), at linear cost. Their distinct canonical abscissas guarantee a proper factor, even when the original derivative gcd was \(m\).

Otherwise the values \(F'(X_i)\) are units, so interpolate the actual signed ordinates by
\[
                B(Z)=\sum_i\frac{Y_i}{F'(X_i)}\frac{F(Z)}{Z-X_i}.
\]
At every prime of \(m\) this list has pairwise distinct reduced abscissas. For each finite giant \(a\) compute
\[
                 g_a=\gcd\bigl(m,F(X_a),Y_a-B(X_a)\bigr).
\]
A prime \(p\mid m\) divides \(g_a\) exactly when some baby in this list agrees with that giant in both coordinates modulo \(p\). Indeed the first polynomial selects a unique local abscissa and the second evaluates its ordinate. When \(g_a>1\), scan the list for a baby with \(g=\gcd(g_a,X_a-X_i)>1\). Such an \(i\) exists, and \(g\) divides the ordinate difference as well since \(B(X_i)=Y_i\bmod m\). Return these two original indices and \(g\). This handles a saturated \(g_a=m\) even if different primes match different babies. An infinity match returns \(g=m\). If both finite lists are exhausted there is no match on this modulus.

Monic product and remainder trees over \(\mathbb Z/m\) construct \(F\) and evaluate at all the indicated points, including repeated giant abscissas. The same product tree constructs \(B\) from its leaf coefficients \(Y_i/F'(X_i)\). At a node add the two child numerators after multiplying each by the other child's product. Fast polynomial arithmetic over this ring takes \(\widetilde O((I+J)\operatorname{poly}(L,\log(2+I+J)))\) bits of work for \(I,J\) list lengths, for example by packing coefficient products into integer multiplications. Evaluation uses only division with monic divisors. Sorting, coordinate computation, gcds and the single exit scan likewise cost \(\widetilde O((I+J)\operatorname{poly}(L,\ell'))\) for maximum index bit length \(\ell'\), allowing logarithms of the list lengths in the soft factor. If restarts are needed, every prime of \(m\) occurs in at least one child. A fully explored recursion has at most \(\Omega(n)\le\log_2 n\) leaves, where \(\Omega\) counts prime factors with multiplicity, since the leaf moduli multiply to \(n\). This bounds total work even when children share a prime base.

## Rectangles and endpoints

An empty progression or constant stride is handled directly, omitting the scalar zero. For \(D\ne0\), remove the unique zero term if present and split at that position. On a remaining piece write the shifted progression again as \(A+Dk\) of length \(K'>0\), tracking its original offset, and set \(b=\lceil\sqrt{K'}\rceil\). For every full block \(j\) and \(0\le i<b\) take giant and baby indices
\[
                a_j=C+A+Djb,\qquad b_i=C-Di .
\]
Their differences are exactly \(A+D(jb+i)\). For example \(C=1+|A|+2|D|K'\) makes all indices positive with \(O(\ell)\) bits. Process all full blocks as one rectangle and the shorter last block, if any, as a one-giant rectangle with just its actual baby indices. Total list length is \(O(1+\sqrt K)\). A signed match gives its original \(k\) and a divisor \(g>1\). If desired, \(\gcd(n,\psi_{|s|}(P))\) records all residue bases at that \(s\). For general supplied index lists with some tautological \(a_j=b_i\), separate by each bit of a common nonnegative encoding of the indices, comparing the zero and one classes in both directions. Every unequal pair occurs in at least one such rectangle, with only a linear factor in maximum index bit length.

A useful promise is that after a written positive multiplier \(M\), the residual order \(o_p/\gcd(o_p,M)\) divides some nonzero member of a specified progression at one unidentified prime \(p\mid n\). Scan the progression multiplied by \(M\) on the original point \(P\). The result is a named in-window index and a multiple of that form covering at least one base. The proof charges the bit length of \(M\) and any work to construct it. Applied to the fresh seed \(P=(dt,d^2)\), \(d=t^3-t\), a promise of this kind on every seed of each recursive input supplies the integer required for the expected polynomial-overhead doubling reduction. [Factoring from one covered base](integer-index-collisions-on-one-elliptic-witness.md#the-seed-and-the-integer-readout)

## Degree of an expanded formal test

On that same seed family in characteristic zero, over an algebraic closure the change \((X,Y)\mapsto(X/d,Y/d^{3/2})\) sends \(P\) to \((t,\sqrt{t^3-t})\) on \(y^2=x^3-x\). At exact order \(j\ge3\) there are \(J_2(j)=j^2\prod_{\ell\mid j,\ \ell\ {\rm prime}}(1-\ell^{-2})\) points, by counting primitive pairs in \((\mathbb Z/j)^2\). They give \(J_2(j)/2\) distinct abscissas, all with \(d\ne0\), and the abscissa sets are disjoint across orders. Since \(J_2(j)\ge j^2/\zeta(2)\), a nonzero univariate polynomial in the seed \(t\) vanishing on all contacts at indices \(K,\ldots,2K-1\) has degree \(\Omega(K^3)\) for \(K\ge3\). This counts the degree of an expanded universal vanishing polynomial. The pointwise signed scan uses two lists of numerical indices.

## Listing the hit set and sampling one hit uniformly

In the same \(\widetilde O((1+\sqrt K)\operatorname{poly}(L,\ell))\) bit bound one can compute a pairwise coprime factorization of \(n\) into components with a common hit pattern at every prime of each component. Each pattern is given by at most two finite index progressions. This yields an exact uniform sample from **all nonzero hits** \(k\), whenever that set is nonempty, with the same expected work even for a single hit. For \(D=0\) and \(A\ne0\), a single gcd saturated as below divides the prime bases into two classes, with all indices or no indices respectively. Empty windows and \(A=D=0\) have no eligible indices.

For \(D\ne0\), remove the numerical index \(k\) satisfying \(A+Dk=0\), if it belongs to the window. Treat each of the at most two contiguous remaining windows in its original index coordinates. At a current modulus \(m\) binary-search for the first hit \(k_0\) using the preceding existence algorithm on prefixes, recording an empty pattern if there is no hit. For any hit \(k\) compute
\[
                m_k=\gcd\bigl(m,\psi_{|A+Dk|}(P)^L\bmod m\bigr).
\]
This contains the complete prime powers of \(m\) at exactly the bases for which \(k\) is a hit, since \(L\ge v_p(m)\). If \(1<m_{k_0}<m\), restart on the coprime children \(m_{k_0}\) and \(m/m_{k_0}\). Otherwise every base of \(m\) hits \(k_0\).

Now binary-search the suffix strictly after \(k_0\) for its first hit \(k_1\). If none exists, the pattern is the singleton \(k_0\). Again split and restart on a proper \(m_{k_1}\). If every base hits both indices, write \(s=k_1-k_0>0\). At a base with a hit at \(k_0\), all hitting indices form the single residue class of \(k_0\) modulo \(o_p/\gcd(o_p,|D|)\), by subtracting the two scalar congruences. This period divides \(s\). A smaller period would put a hit strictly between \(k_0\) and \(k_1\) in the same contiguous window. Thus every base of \(m\) has period exactly \(s\). Its full pattern on the window is \(k_0,k_0+s,\ldots\) up to the right endpoint.

Start the second window, if present, on the coprime components resulting from the first, passing the first pattern unchanged to each descendant. The final components divide the prime bases into disjoint nonempty sets. A window uses at most \(2\omega(n)-1\) nodes, since every actual split separates nonempty sets of primes, and each node uses \(O(\log(2+K))\) signed scans and polynomial additional work. The scans can make their own internal modulus splits at their already proved cost. Neither the outer tree nor the scans require a supplied value of \(\omega(n)\).

Collect the nonempty progressions across the components, at most \(2\omega(n)\) in total. Their union is exactly the requested set, and progressions from different components may overlap. Choose a progression with probability proportional to its cardinality and draw a uniform index \(k\) from it. Compute the number \(c(k)\) of listed progressions containing this index by testing interval endpoints and congruences. Accept with probability \(1/c(k)\) and repeat otherwise. Each union member has the same accepted weight, and the mean number of trials is the sum of the progression cardinalities divided by the union cardinality, at most \(2\omega(n)\). An empty list detects emptiness immediately. When \(\omega(n)\) is fixed, the union cardinality is also available exactly in polynomial additional work by inclusion–exclusion, intersecting congruences by generalized CRT and clipping to the common interval. Singletons can be represented by a one-point interval of step one.
