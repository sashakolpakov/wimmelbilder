# A coefficient-height census for reciprocal global squares

Fix the radix and degree across an input band. Counting the possible minimal polynomials of a square root bounds the number of inputs supported by the ENTIRE reciprocal coefficient family, regardless of how its members or multipliers are selected. At height \(m^c\exp(O(k))\), the supported proportion of balanced semiprimes is at most \(X^{c/4-1+o(1)}\). This is restrictive for \(c<4\). It is a support census, not an algorithmic lower bound, and it does not give the same density bound on a structured family of padded inputs.

The square-root field identity comes from the [reciprocal field source](reciprocal-radix-fields-and-global-square-factor-tests.md). The argument below supplies its elementary height and counting details. In particular it counts all admissible coefficient choices, not only the [certified affine lines](complete-square-parameter-searches-on-reciprocal-padding-lines.md). No arithmetic experiments are used.

## 1. Fixed-band statement

Let \(X\to\infty\). Fix constants \(A>0\) and \(c\ge0\), and choose integers \(s\ge2\), \(m=s^2\), and \(k\ge2\), all COMMON to the inputs being counted, such that
\[
 \bigl|\log X-2k\log m\bigr|\le Ak,\qquad
                         k^2=o(\log X).                 \tag{1}
\]
Here and below logarithms are natural. The usual small-degree choice \(k\asymp(\log X/\log\log X)^{1/4}\), with a common power-of-two radix chosen by bit length, satisfies the second condition; its rounding loss in the first condition is \(O(k)\).

Call a positive integer \(N\in[X,3X]\) supported if there is a monic, rationally irreducible, reciprocal polynomial \(F\in\mathbb Z[U]\) of degree \(2k\) such that
\[
 \|F\|_\infty\le e^{Ak}m^c,\qquad
 F(m)=\kappa N\quad\hbox{for some nonzero integer }\kappa,
                                                               \tag{2}
\]
and a root \(\alpha\) is a square in its actual field \(\mathbb Q(\alpha)\). The multiplier in (2) is not restricted to a prescribed interval or progression. No binary target is fixed; imposing one only decreases the supported set.

Then the number of supported integers in this band is
\[
                              \le X^{c/4+o(1)}.          \tag{3}
\]
For definiteness, take balanced prime pairs
\[
 \sqrt X\le p\le 11\sqrt X/10,\qquad
 2\sqrt X\le q\le 11\sqrt X/5 .
\]
Their products lie in \([2X,121X/50]\subset[X,3X]\), and distinct pairs give distinct inputs. The prime number theorem gives \(\Theta(X/\log^2X)\) such pairs. Consequently their supported fraction is
\[
                        \le X^{c/4-1+o(1)}.              \tag{4}
\]
The same conclusion holds for any fixed separated balanced prime boxes with \(\Theta(X/\log^2X)\) products in the counted band. [Prime number theorem, DLMF 27.12.4–5](https://dlmf.nist.gov/27.12#E5)

## 2. A square root has only \(k\) free coefficients

Suppose \(F\) satisfies the conditions above. Since \(F\) is reciprocal and irreducible of degree at least four, the map
\(\sigma:\alpha\mapsto\alpha^{-1}\) is a nontrivial involution of \(K=\mathbb Q(\alpha)\). It is well-defined because the inverse is another root of the same irreducible polynomial and belongs to \(K\).

Write \(\beta^2=\alpha\) with \(\beta\in K\). The element \(\alpha\) is integral, and the monic equation \(Z^2-\alpha\) makes \(\beta\) integral as well. Moreover
\[
             \mathbb Q(\alpha)\subseteq\mathbb Q(\beta)\subseteq K,
\]
so the primitive minimal polynomial \(G\) of \(\beta\) is monic integral of degree exactly \(2k\). Comparing degrees and roots gives
\[
                         F(Z^2)=G(Z)G(-Z).               \tag{5}
\]

There is one sign \(\epsilon\in\{1,-1\}\) with
\(\sigma(\beta)=\epsilon/\beta\). All conjugates therefore occur in pairs \(z,\epsilon/z\). There are no fixed points: \(z^2=\epsilon\) would make a conjugate of \(\alpha\) equal to \(1\) or \(-1\). Hence
\[
 G(0)=\epsilon^k,\qquad
             Z^{2k}G(\epsilon/Z)=\epsilon^kG(Z).          \tag{6}
\]
For a fixed \(\epsilon\), the coefficients of \(Z,Z^2,\ldots,Z^k\) determine every other coefficient, while the leading and constant coefficients are already fixed. Thus there are only \(k\) free integer coefficients. Counting both signs changes the count by at most two.

## 3. Height and the total number of candidates

For a monic polynomial \(Q\), let
\[
                  M(Q)=\prod_{Q(\zeta)=0}\max(1,|\zeta|)
\]
be its Mahler measure, with multiplicities. The elementary symmetric functions of the roots give
\[
       |[Z^j]Q|\le { \deg Q\choose j}M(Q).
\]
Also \(M(F(Z^2))=M(F)\) and \(M(G(-Z))=M(G)\), so (5) implies \(M(G)^2=M(F)\). Jensen's formula followed by the quadratic-mean bound on the unit circle gives
\[
 M(F)\le\left(\sum_i|F_i|^2\right)^{1/2}
          \le\sqrt{2k+1}\,\|F\|_\infty .
\]
It follows that every coefficient of \(G\) is bounded by
\[
 B_G:=2^{2k}(2k+1)^{1/4}e^{Ak/2}m^{c/2}.                 \tag{7}
\]

Allowing all tuples of this size, including tuples that fail irreducibility or any prescribed congruence, gives the upper bound
\[
 \#\{G\}\le2(2\lfloor B_G\rfloor+1)^k
         \le \exp(O_A(k^2))\,m^{ck/2}
         =X^{c/4+o(1)}.                                 \tag{8}
\]
The last equality uses both parts of (1). In particular the numerical degree cost is not being hidden in an input-length convention.

For each counted \(G\), set \(V_G=G(s)G(-s)\). It is nonzero: a monic integer polynomial with constant coefficient \(1\) or \(-1\) cannot have the integer root \(s\) or \(-s\) when \(s\ge2\). A direct evaluation bound is
\[
 |V_G|\le (2k+1)^2 B_G^2(s+1)^{4k},\qquad
                              \log|V_G|=O_{A,c}(\log X). \tag{9}
\]
The second estimate follows from \(2k\log m=\log X+O_A(k)\), \(m=s^2\), and \(k=o(\log X)\). It does not require a height guard making the individual evaluations smaller than \(N\).

Every input served by this \(G\) divides \(|V_G|\), by (2) and (5). Uniformly for positive integers \(v\le X^B\), with \(B\) fixed, the divisor count is \(X^{o(1)}\). For completeness, fix \(\delta>0\). At primes \(p\ge2^{1/\delta}\), one has \(a+1\le2^a\le p^{\delta a}\). There are only finitely many smaller primes, and their contributions to \(\tau(v)\) are at most a fixed power of \(1+\log v\). Thus
\[
                 \tau(v)\le v^\delta(1+\log v)^{C_\delta}.
\]
Taking \(\delta\) arbitrarily small proves the asserted uniform \(X^{o(1)}\) bound under (9). Multiplying it by (8) proves (3). Repeated values \(V_G\) or repeated inputs only overcount.

## 4. What the census rules out at a fixed height

No choice of coefficient source, parameter law, binary target, or multiplier menu can enlarge the supported set counted in (3) while keeping the stated common radix, degree, and height bound. The bound counts the whole family before any such choices. A number of alternative common radices or degrees polynomial in \(\log X\), with uniform constants and \(\max k^2=o(\log X)\), is absorbed by the \(X^{o(1)}\) factor.

For the canonical expanding height
\[
                  \|F\|_\infty\le e^{O(k)}m^2H,\qquad H\le m^C,
\]
put \(c=2+C\). The supported fraction is at most
\[
                         X^{-1/2+C/4+o(1)}.              \tag{10}
\]
Thus \(H=m^{3/2}\) still gives at most \(X^{-1/8+o(1)}\), even when all coefficient choices at that height are allowed. More generally any fixed \(c<4\) makes the fraction tend to zero. At \(c=4\) this count becomes nonrestrictive; it does not prove support or non-support there. The larger bounded fibers with height of order \(m^6\) are outside the restrictive range.

This is not a computational lower bound. It does not constrain algorithms using different invariants, fields outside this coefficient family, or radix/degree choices whose total multiplicity has not been charged. It also does not say that a supported input can be found or recognized efficiently. The property counted is a global field square; a useful comparison with a private saved root imposes additional conditions and can only shrink it.

## 5. The fixed-power padding warning

For the all-input existence reduction \(N'=N3^a\), with \(a\) the least integer such that \(3^a\ge N\), one has
\[
                              N^2\le N'<3N^2.
\]
The original inputs of size \(X\) form a structured set of only about \(X\) padded values at ambient scale \(X^2\). They are not the balanced semiprime population in Section 1. Applying the candidate count at that ambient scale gives only
\[
                  (X^2)^{c/4+o(1)}=X^{c/2+o(1)}          \tag{11}
\]
possible \(G\)'s, before the same subpower divisor multiplicity. In the canonical range \(c=2+C\), \(C\ge0\), (11) does not force a vanishing fraction of original inputs. One cannot reuse the exponent in (4) with \(X\) interpreted as the original input size.

An additional count tailored to the structured padded set would be needed for a stronger conclusion. Conversely, this failure of the ambient census to restrict that set does not acquire a padded-fiber selector. A candidate must still pass the literal proper-gcd test against the ORIGINAL input; splitting off only the known power of three is not success.
