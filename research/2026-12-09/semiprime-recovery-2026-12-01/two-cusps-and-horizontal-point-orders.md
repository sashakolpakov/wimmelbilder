# Two cuspidal reductions bound small orders in the horizontal family

Let \(\ell>5\) be prime, let \(t\) be uniform in \(\mathbb F_\ell\), and use the [four-generator family](a-certified-doubling-disagreement-with-four-generators.md)
\[
 d=(t-3)(t+3),\quad a=-2(t+5)/d,\quad
 E_t:\ y^2=(x+a)(x+4a)(x+1),\qquad
 P=(0,2a),\quad Q=(ka,2a),\quad k=(t-5)/2 .
\]
Write \(G_t=\langle P_t,Q_t\rangle\) in a smooth fiber. In all raw-draw probabilities below the indicated event requires \(d\ne0\) and smooth reduction. Additional local exclusions from the source may be imposed by intersecting the event.

For every integer \(1\le M<\ell\),
\[
 \Pr_t\{\operatorname{ord}(P_t)\le M\}
 \ \le\ \frac{1}{\ell}\sum_{m=1}^{M}(m^2-1).
 \tag{1}
\]
For every real \(H\ge1\) with \(\sqrt H<\ell\),
\[
 \Pr_t\{|G_t|\le H\}\ \le\ \min(1,12H^2/\ell).
 \tag{2}
\]
For example, the right hand side of (2) tends to zero at \(H=\ell^{1/2-\epsilon}\) for every fixed \(0<\epsilon<1/2\). The larger subgroup obtained by adjoining the two rational points of order two obeys the same upper bound for its small-size event.

## The two cusps

Work first in \(\mathbb F_\ell(t)\). At each of \(t=3,-3\), \(a\) has a simple pole, so \(s=1/a\) is a local uniformizer. Make the local change \(X=s^2x,\ Y=s^3y\), which gives
\[
 Y^2=(X+s)(X+4s)(X+s^2).
\]
The three differences of roots have valuations \(1,1,1\), and the discriminant has valuation \(6\). The integral model is minimal since a further reduction of the discriminant valuation would subtract a positive multiple of twelve. The special cubic \(Y^2=X^3\) has its cusp at \((0,0)\). Its smooth locus is the additive group with parameter \(-X/Y\) and origin the point at infinity. Specialization of points with smooth reduction is a homomorphism. [Reduction to the smooth locus and additive reduction](https://websites.umich.edu/asnowden/teaching/2013/679/L08.html)

In the original model the tangent slope at \(P\) is \(a+5/4\). Consequently
\[
 x(2P)=a^2-\tfrac52a+\tfrac9{16},\qquad
 y(2P)=-2a-(a+5/4)x(2P).
\]
The valuations of these original coordinates are \(-2,-3\), and in the integral model the reduction is \((1,-1)\). Its additive coordinate is \(1\) at both cusps.

The tangent slope at \(Q\) is \(a(3k^2+10k+4)/4+(2k+5)/4\). At \(t=3,-3\), respectively, the residues of \(k\) are \(-1,-4\), and the residues \(L\) of the tangent slope divided by \(a\) are \(-3/4,3\). In either case the slope has valuation \(-1\). The original coordinates of \(2Q\) have leading terms \(L^2s^{-2},-L^3s^{-3}\); the terms from \(x(Q)\), \(y(Q)\) and the quadratic coefficient of \(E_t\) have lower pole order in the tangent formulas. Thus \(2Q\) reduces to the smooth point \((L^2,-L^3)\) with additive coordinate \(1/L\).

The matrix of the two reductions, with columns \(2P,2Q\), is
\[
 \begin{pmatrix}1&-4/3\\1&1/3\end{pmatrix}.
\]
Its determinant \(5/3\) is nonzero in \(\mathbb F_\ell\). If \([i]P+[j]Q=O\) holds in the generic function field, double the relation and specialize at both cusps. It follows that \(\ell\mid i\) and \(\ell\mid j\). In particular every nonzero coefficient pair \(|i|,|j|<\ell\) is a nonidentity relation. The two specializations are used only to prove this generic nonidentity; the source excludes the two poles from its draws.

## Counting specializations

Use the Weierstrass division polynomials \(\psi_m,\phi_m\), with \(x([m]R)=\phi_m(R)/\psi_m(R)^2\) and \(\phi_m=x\psi_m^2-\psi_{m-1}\psi_{m+1}\). The weights for \(x,y,A_i\) are \(2,3,i\). The weights of \(\psi_m,\phi_m\) are \(m^2-1,2m^2\), respectively, by their recurrences or the homogeneous scaling law. These formulas apply in characteristic \(\ell>5\) for \(1\le m<\ell\). At a smooth affine point \(\psi_m(R)=0\) is equivalent to \([m]R=O\).

For (1), use the model as written over \(\mathbb F_\ell[a]\). Its coefficients \(A_2=5a+1,\ A_4=4a^2+5a,\ A_6=4a^2\) have degree in \(a\) at most half their weights. The coordinates of \(P=(0,2a)\) obey that bound as well. Hence \(\psi_m(P)\) is a polynomial in \(a\) of degree at most \(\lfloor(m^2-1)/2\rfloor\). After substituting the rational function \(a(t)\) of degree two, its numerator has degree at most \(m^2-1\). It is nonzero by the cuspidal reduction. Summing its number of zeros over \(m\le M\) proves (1).

For the two-point calculation use the polynomial model \(X=d^2x,\ Y=d^3y\). Each new \(A_i\) has \(t\)-degree at most \(2i\). In either marked point the new coordinates have degree at most four and six, respectively. It follows that their evaluated division polynomials satisfy
\[
 \deg_t\psi_m(R)\le2(m^2-1),\qquad
 \deg_t\phi_m(R)\le4m^2,\qquad R=P,Q .
\]
For \(1\le i,j\le M<\ell\), the polynomial
\[
 \phi_i(P)\psi_j(Q)^2-\phi_j(Q)\psi_i(P)^2
\]
has degree at most \(4(i^2+j^2-1)\). It cannot vanish identically, since equality of the generic abscissas of the two finite multiples implies \([i]P=\pm[j]Q\), contradicting the two-cusp matrix. Every smooth specialization satisfying either signed relation is one of its roots, including the case when both multiples become the identity. Thus a union over \(M^2\) positive pairs bounds the number of parameters with a mixed relation in the box by \(8M^4\). On the two axes the division-polynomial bounds give at most \(4\sum_{m=1}^M(m^2-1)\le4M^3\) further parameters. This proves that any nonzero relation \([i]P_t+[j]Q_t=O\) with \(|i|,|j|\le M\) occurs with probability at most \(12M^4/\ell\).

Finally take \(M=\lfloor\sqrt H\rfloor\). The \((M+1)^2>H\) coefficient pairs in \(\{0,\ldots,M\}^2\) have a collision whenever \(|G_t|\le H\). Subtraction gives a nonzero relation in the box just counted. Dividing by \(\ell\) in the root count and using \(M^4\le H^2\) gives (2).

For the semiprime source these bounds at each prime apply first on a uniform raw CRT draw. Conditioning on a returned curve costs at most the reciprocal of the single-attempt acceptance probability, \(1/(1/2+O(p^{-1/2}+q^{-1/2}))\), since failed draws restart independently or return a factor. Conditioning on full rank as well costs at most the reciprocal of the corresponding raw joint probability, \(1/(3/32+O(p^{-1/2}+q^{-1/2}))\). Neither conditioning step asserts independence of subgroup size and the four sign columns. The estimates bound small groups and short relations; they give no smoothness rate for the group order or cost for extracting a factor.
