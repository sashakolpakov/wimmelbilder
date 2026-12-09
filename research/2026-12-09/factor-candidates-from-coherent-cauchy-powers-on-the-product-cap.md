# Factor candidates from coherent Cauchy powers on the product cap

Let \(N\ge4\), let \(E\ge N\) be an integer given in binary, and write
\[
 \Omega=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N\},
 \qquad d=y-x,\quad s=x+y,\quad r=(s/d)^2 .
\]
Given \(k\) written rational parameters \(t_i<((N+1)/(N-3))^2\), consider the positive profiles
\[
 f_i(x,y)=d^{3E}(s^2-t_i d^2)^{-2E}
         =d^{-E}(r-t_i)^{-2E}.
\]
Merge duplicate parameters and use \(k\) for the number remaining. An empty list has no direction of positive mass. For \(k\ge1\), let \(b_\eta\ge0\) be an integer. If some complex linear combination \(F=\sum_i a_i f_i\) has positive total squared mass and satisfies
\[
 \sum_{\Omega:\,xy=N}|F(x,y)|^2 \ \ge\ 2^{-b_\eta}\sum_{\Omega}|F(x,y)|^2 ,
 \tag{1}
\]
there is a deterministic algorithm returning a verified proper factor of \(N\). Its bit cost is polynomial in \(k,\log N,\log E,b_\eta\) and the written parameter heights. It takes \(N,E,b_\eta\) and the parameter list as input. The coefficients \(a_i\) may be unknown and need no height bound. The algorithm either returns a verified factor or certifies that (1) fails for this bank. On the symmetric ordered box an off-diagonal pair contributes twice and the two sums in (1) scale equally. Perfect squares may be handled directly.

The guarantee is conditional on the stated visibility for the written parameters. Acquiring parameter lists that guarantee such visibility for every input at the proposed factoring budget remains open. At \(k=2\) a weighted median gives another construction. For general \(k\) the proof uses a relative determinant estimate. [Two-profile median construction](stable-two-profile-cauchy-power-grams.md) · [Cauchy power determinant bound](a-quantitative-bound-for-cauchy-power-determinants.md)

## Why cancellation still leaves a detectable individual profile

Call a value of \(r\) a rate. In the positive ordered sector, a rate fixes the ray through the origin because \(s/d\) is positive and strictly monotone in \(y/x\). Let \(B\ge1\) bound the bit heights of all \(t_i\) and all potential rates. It is enough to take the larger of the written heights and \(2\operatorname{bitlen}(N)+3\), counting the absolute numerator and positive denominator separately. Define
\[
 \delta=\frac{2^{-(6B+2)\binom{k}{2}}}{k!},\qquad C=\frac{k!}{\delta}.
 \tag{2}
\]
If there are fewer than \(k\) different rates, the acquisition step below tests every ray. In the remaining case let \(\mu_i\) be the \(k\)-th largest of the maxima of \(f_i\) over individual rates. Ties in these positive maxima are counted once for each distinct rate attaining them.

Let \(V\) be the greatest product obtained by assigning a word to each column \(i\), using distinct rates, and multiplying the assigned values of \(f_i\). Denote the corresponding maximum with column \(i\) omitted by \(V_{-i}\), with the empty product equal to one. An optimal assignment for the other \(k-1\) columns leaves at least one of column \(i\)'s top \(k\) rates unused. Thus \(V\ge\mu_i V_{-i}\).

Take actual words realizing \(V\). In their square evaluation matrix the row multipliers \(d^{-E}\) are common across columns. Sort the rows by increasing \(r\) and the columns by decreasing \(t\). The monotone assignment maximizes the product on these rows, by the two-by-two interchange inequality for \((r-t)^{-2E}\). Its product equals \(V\). The determinant lemma applied at exponent \(2E\), including the positive row factors, gives an absolute determinant at least \(\delta V\). Any cofactor obtained by deleting column \(i\) has absolute value at most \((k-1)!V_{-i}\) by its permutation expansion. Cramer's rule applied to the vector of values of \(F\) at these words yields
\[
                    |a_i|\,\mu_i\le C\|F\|_{\infty,\Omega}.
 \tag{3}
\]
Only the inequality is used. The algorithm never searches over coefficient vectors or evaluates the determinant of the unknown maximizing assignment.

Under (1), at least one true word \(w\) satisfies \(|F(w)|\ge 2^{-b_\eta/2}\|F\|_{\infty,\Omega}/N\), since there are at most \(N^2\) words. At least one summand has \(|a_i| f_i(w)\ge |F(w)|/k\). Hence for
\[
               T=2+b_\eta+\left\lceil\log_2(kCN)\right\rceil
 \tag{4}
\]
there is a column \(i\) with \(f_i(w)\ge 2^{-T}\mu_i\). The numerical size of \(T\) is polynomial in the charged inputs. Formula (2) allows it to be bounded using integer bit lengths without evaluating a transcendental logarithm.

## Finding the largest rates on the actual input

Work with the rational function
\[
              H_i=f_i^{-1/E}=\frac{(s^2-t_i d^2)^2}{d^3}
                    =d\,[(s/d)^2-t_i]^2 .
\]
Its minimizers maximize \(f_i\). It is positive, homogeneous of degree one and convex throughout the relevant real cone. Indeed the second derivative of \((u^2-t_i)^2\) is \(12u^2-4t_i>0\) for \(u=s/d\ge(N+1)/(N-3)\), and \(d[(s/d)^2-t_i]^2\) is its perspective. The ordered domain is convex since \(y\ge N/x\) for \(x>0\).

In a sector between previously selected rays, strict sides are homogeneous linear inequalities with rational coefficients obtained from the original words. Clear denominators and tighten an integral strict inequality to a weak inequality with slack at least one when optimizing over integer sites. Also impose \(y\ge x+1\) in these integer queries. Feasibility and linear optimization over a bounded convex semialgebraic set in fixed dimension have polynomial bit cost in the description. [Khachiyan and Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

The minimum of \(H_i\) on any nonempty integer sector can be found exactly. Write \(t_i=A_i/D_i\) with \(D_i>0\). The reduced denominator of every integer-site reading is at most \(Q_i=D_i^2 N^3\). With \(S_i=Q_i^2+1\), minimize the integer \(z\) on the epigraph \(z\ge S_iH_i(x,y)\), truncating it above at the ceiling of the value at any known feasible site. Clearing the denominator \(D_i^2d^3>0\) gives a polynomial inequality of fixed degree with polynomial-height coefficients. Distinct rational values of \(H_i\) differ by at least \(1/Q_i^2>1/S_i\), so a minimizing word for \(z\) attains the exact minimum for \(H_i\). This use of an integer epigraph for exact ordering also applies to the earlier single-slope support functional. [Exact minimization on the cap](semiprime-recovery-2026-12-01/fine-interior-symmetric-jets-from-convex-minima.md)

For each profile, return an attaining word of least \(H_i\) over the current sectors. Test its entire ray. If the primitive direction is \((u,v)\), the only possible positive scaling to a true word has integer square \(N/(uv)\). Test divisibility, squarehood and the original constraints. Delete that ray and repeat until \(k-1\) distinct rays have been tested or no sites remain. If no sites remain all rays were tested. For \(k=1\) this deletion stage is empty. At every step there are at most \(k\) disjoint open sectors, with two new sides per sector at most; boundary rays are tested as they are deleted. Thus all rate selections and failed sector tests are polynomial in \(k\). If any true word remains in (4) for the relevant column, the maximum in its remaining sector is at most \(\mu_i\), so its weight is within a factor \(2^T\) of that sector maximum.

## Covering the remaining candidate words by physical lines

For each nonempty remaining sector let \(H_I\) be the exact minimum for its column there. If \(T/E>1/32\), then \(N\le E<32T\). Direct division through the proper candidates has polynomial cost in the stated budget. Otherwise put \(v_0=2T/E\le1/16\) and intersect the sector's integer-equivalent real constraints with
\[
                 H_i(x,y)\le (1+2T/E) H_I .
 \tag{5}
\]
This rational convex cap retains all words whose \(f_i\) is at least \(2^{-T}\) times the sector maximum, since \(2^{T/E}\le1+2T/E\). Every point of (5) satisfies \(H_i\le e^{v_0} H_I\). Row \(x=2\) is checked by a single division. Intersect (5) with \(x\ge3\) before finding the other lines.

Here is the line-count argument with the sector restriction explicit. Let \(H_0\) be the infimum on the sector's original real domain \(2\le x<y\le N-1,\ xy\ge N\), using the open angular sides with their original strict signs. If \(H_0<e^{-4v_0}H_I\), choose a real point of value at most \(e^{-4v_0}H_I\). Contract the retained cap by \(1/4\) about it. The image stays in the original sector, and convexity gives \(H_i/H_I\le(3/4)e^{-4v_0}+(1/4)e^{v_0}<1\). It contains no integer site. If the retained integer sites span two dimensions, their three extremal support sites give a triangle. In coordinates of that triangle its translated quarter-copy contains a ball of radius \(1/24\). Gauss reduction of the triangle's integer matrix therefore gives a primitive normal of constant integer width, as in the full-cap proof. The translation may be far from the triangle. The lattice covering-radius estimate holds for every translation. Empty, singleton and collinear cases require at most one line. [Support triangle, reduction and covering radius](fine-relative-high-symmetric-jets-on-the-full-product-cap.md#why-few-integer-lines-suffice)

Otherwise \(H_i\le e^{5v_0}H_0\) throughout the retained cap. If any point there had \(xy>N e^{10v_0}\), shrinking both coordinates by a factor just below \(e^{-5v_0}\) would give a smaller value than \(H_0\). The shrunken point is still legal because \(x\ge3\), \(3e^{-5/16}>2\), the product inequality has slack and the strict angular signs are homogeneous. This comparison to the real infimum uses the original sector. An integer tightening of a strict side need not be preserved by real shrinking.

Consequently the product is at most \(N e^{10v_0}\) at any two retained sites and at their midpoint. At that midpoint it is at least \(N[1+(x_1-x_2)^2/(4x_1x_2)]\) by \(y_i\ge N/x_i\). Since \(x_i^2\le x_i y_i\), the physical \(x\)-span is \(O(\sqrt{Nv_0})\). Compute the actual integer support widths of both the reduced normal and the \(x\) coordinate. Use the smaller; the proof bounds its number of levels by \(O(1+\sqrt{NT/E})\). The procedure needs neither the real infimum nor its location.

On each such integer line, solve \(xy=N\) after a primitive integer parametrization. This is at most a quadratic equation. Check integer roots, properness and the original product. Include the cost of all levels and tests that produce no candidate. The argument covers the word in (4), so some test succeeds under the promise. All parameter choices, top rays, real-sector replacements in the proof, and widths used by the algorithm have now been accounted for. The construction produces a verified factor directly from visibility of the span. It does not require quantitative access to a product histogram, a Gram matrix, or sums at the unknown coefficients.
