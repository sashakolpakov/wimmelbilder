# Zero-remainder splits on clean norm planes

This note gives a complete finite search for the off-designated-quartic rational norm presentations whose antisymmetric trace is divisible by the public polynomial \(S\), returning the quartic equation for the remaining branch. At the native parameters, every zero-remainder presentation lies on the already designated factor quartic. The assertion concerns this residue class only; it does not classify all rational splits of a clean plane. The construction and its height audit were checked with ROOT and the parameter-height reviewer. [Clean rank-two planes](clean-rank-two-planes-for-fixed-critical-norm-fields.md)

## 1. The exact input and the subproblem

Use the notation of the clean-plane source: \(k=3^j\ge9\), \(d=2k\), \(h=k-2\), \(Z=\xi(\xi-1)\), \(\ell=1+4Z\), \(\delta=-1/4\), and \(\eta=4^{-k}\). The public \(S\in\mathbb Z[Z]\) is monic of degree \(h\), with \(S(0)=1\), \(S(\delta)=\delta^h\), and height at most \(10(q+1)\). The public monic \(E\in\mathbb Q[Z]\) has degree \(k\), \(E(0)=0\), \(E(\delta)=\eta\), and half-integral coefficients of logarithmic height \(O(h+\log(q+1))\). Also \(2z_0\) is an odd integer. Write the chart as
\[
 F_{x,H}=E^2+xS\ell E+S^2\ell(N+HZ-z_0^2Z^2)
         =T_x^2-S^2\ell Q_{x,H},                                      \tag{1}
\]
where
\[
 T_x=E+\tfrac{x}{2}S\ell,\qquad
 Q_{x,H}=z_0^2Z^2+(x^2-H)Z+x^2/4-N.                                  \tag{2}
\]
The admitted fields are the integral fields in the chart with its prescribed reductions and written coefficient-height bound. Their binary reduction is irreducible. In particular \(\gcd(S,E)=1\): otherwise a common irreducible factor would divide every field in (1), including the public irreducible center. Also \(\gcd(S,\ell)=1\) since \(S(\delta)\ne0\). No squarefreeness of \(S\) is assumed.

An actual monic rational factor of \(F_{x,H}(\xi(\xi-1))\) has the unique form
\[
 G(\xi)=\widetilde A(Z)+(2\xi-1)\widetilde B(Z),\quad
 F_{x,H}=\widetilde A^2-\ell\widetilde B^2,                            \tag{3}
\]
with \(\widetilde A\) monic of degree \(k\) and \(\deg\widetilde B\le k-1\). The subproblem here imposes the additional exact condition \(S\mid\widetilde B\). Then \(\widetilde B=SM\) for a rational polynomial \(M\) of degree at most one. The original integer traces are \(A=\widetilde A-\widetilde B\), \(B=2\widetilde B\); the final tests use these actual traces, not only the congruence below.

## 2. Enumerating every sign branch without factoring the input integer

Reducing (3) modulo \(S^2\) gives \(\widetilde A^2=T_x^2\). The residue of \(T_x\) is a unit because its reduction modulo \(S\) is \(E\). Thus
\[
 \epsilon=\widetilde A/T_x\pmod{S^2},\qquad \epsilon^2=1.              \tag{4}
\]
Factor \(S=\prod_i f_i^{e_i}\) over \(\mathbb Q\). On each local ring \(\mathbb Q[Z]/(f_i^{2e_i})\), an involution is exactly \(+1\) or \(-1\): the two factors of \((\epsilon-1)(\epsilon+1)\) differ by the unit two, so one is a unit and the other is zero. Chinese remaindering therefore gives every \(\epsilon\) by one sign for each distinct rational irreducible factor. There are at most \(2^h\) choices, even when \(S\) has repeated factors. Rational polynomial factorization is polynomial in the dense input length; no prime factorization of \(N\) or of a polynomial coefficient is requested. [Lenstra–Lenstra–Lovász, *Factoring polynomials with rational coefficients*, introduction and Section 3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

Let \(\operatorname{rem}\) denote the unique remainder of degree below \(2h\) modulo the monic polynomial \(S^2\). Since \(k=h+2<2h\), every presentation in this branch satisfies the polynomial identity
\[
 \widetilde A=R_0+xR_1,\qquad
 R_0=\operatorname{rem}(\epsilon E),\quad
 R_1=\operatorname{rem}(\epsilon S\ell/2).                            \tag{5}
\]
For each nonconstant sign branch \(\epsilon\ne\pm1\), one has \(\deg R_1>k\). Indeed \(S\mid R_1\). If \(R_1=SL\) with \(\deg L\le2\), then \(2L=\epsilon\ell\pmod S\), whence \(S\mid4L^2-\ell^2\). Its degree is at most four, below \(h\), so it is identically zero and \(2L=\pm\ell\). As \(\ell\) is a unit modulo \(S\), this forces \(\epsilon=\pm1\pmod S\). An involution has a unique lift through the nilpotent ideal \((S)/(S^2)\), since two is a unit; hence \(\epsilon=\pm1\pmod{S^2}\), a contradiction.

Choose any coefficient of \(R_1\) above degree \(k\) that is nonzero. Vanishing of the corresponding coefficient in (5) fixes **at most one rational \(x\)**. Compute it by exact division, check all remaining coefficients above degree \(k\), and require the degree-\(k\) coefficient to be one. Next require \(\widetilde A(\delta)^2=\eta^2\). The congruence modulo \(S^2\) and this last equality imply exact divisibility by \(S^2\ell\), so
\[
 \frac{\widetilde A^2-F_{x,H}}{S^2\ell}
       =aZ^2+(b-H)Z+c.                                               \tag{6}
\]
The quotient has degree at most two: monicity cancels degree \(2k\), and \(\deg(S^2\ell)=2k-3\). Test whether (6) equals \((m_1Z+m_0)^2\). This requires
\[
 m_1^2=a,\qquad m_0^2=c,\qquad H=b-2m_1m_0.                          \tag{7}
\]
Exact rational square tests give at most four sign choices, including their zero cases. Construct (3) and verify its full polynomial identity, integral traces, chart reductions and written height cut. Deduplicate the resulting points. These checks are complete for every nonconstant branch and do not enumerate horizontal addresses.

For \(\epsilon=+1\), equation (5) gives \(\widetilde A=T_x\), so (6) is exactly \(Q_{x,H}\). A quadratic with leading coefficient \(z_0^2\ne0\) is a rational linear square precisely when
\[
                 (H-x^2)^2=z_0^2(x^2-4N).                            \tag{8}
\]
This is the designated quartic from the clean source. The \(-1\) branch gives \(\widetilde A=-T_x\) and fails monicity. Thus the algorithm returns a complete finite list of all off-quartic, zero-remainder presentations, together with the equation (8) for the remaining branch. It does not enumerate the integer points of (8). Every retained admitted presentation gives the proper divisor certified by the clean-source readout.

## 3. Actual bit cost and the native empty-branch consequence

For arbitrary written input of this shape the finite search takes \(\exp(O(h))\) times a polynomial in the input bit length. Factor \(S\) once; each sign CRT, monic reduction, forced coefficient ratio, square test and full identity check has polynomial bit cost. There is no enumeration over a coefficient-height box.

The native height bound gives more. Group the rational irreducible factors by sign, so \(S=S_+S_-\) with monic integer \(S_\pm\). Each has coefficient bits \(O(h+\log(q+1))\). For example the Mahler-measure coefficient bound \(\|S_\pm\|_\infty\le2^h\sqrt{h+1}\|S\|_\infty\) follows by expanding the roots of a monic factor and using multiplicativity of Mahler measure. The CRT equations modulo \(S_+^2,S_-^2\) have dimension at most \(2h\). Sylvester determinant and cofactor bounds give a common numerator/denominator bit bound
\[
                    O(h^2+h\log(q+1))                               \tag{9}
\]
for \(\epsilon\). Monic reduction modulo \(S^2\) adds only \(O(h(\log(q+1)+\log(h+1)))\) bits; multiplying by the half-integral \(E\) has the same order of cost. The forced ratio for \(x\) and the resulting coefficients in (5) therefore still obey (9). This argument does not invert \(E\) numerically in the height estimate: the sign CRT is independent of \(E\).

Put \(L=\log(2N)\). With \(d\asymp(L/\log(2L))^{1/4}\) and \(q=\operatorname{poly}(L)\), (9) yields
\[
 |\widetilde A(0)|\le\exp(O(d^2+d\log(q+1)))=N^{o(1)}.               \tag{10}
\]
But any real rational presentation (3) with \(S\mid\widetilde B\), using \(S(0)=1\), satisfies
\[
                    M(0)^2=\widetilde A(0)^2-N\ge0.                 \tag{11}
\]
For all sufficiently large native inputs, (10) contradicts (11) in every nonconstant sign branch. Uniformly over the clean bank, the zero-remainder presentations are consequently exactly the admissible designated-quartic presentations. The finite algorithm remains valid without an asymptotic threshold and decides each exceptional small input branch exactly.

## 4. What remains outside this contractor

For a general split, its residues satisfy
\[
 \alpha^2-\ell\beta^2=1\quad\hbox{in }\mathbb Q[Z]/(S),\qquad
 \alpha=\widetilde A/E,\quad\beta=\widetilde B/E.                     \tag{12}
\]
This is a positive-dimensional norm equation; when \(S\) is squarefree its solution group is a norm-one torus, while repeated factors may also give nilpotent directions. The present theorem covers \(\beta=0\). The local chart congruences alone do not make \(\widetilde B\bmod S\) zero over the rationals, nor do they provide a complete bounded residue inventory. A supplied horizontal coordinate has a separate paid vertical search, but no useful horizontal-coordinate distribution follows from (12). [Vertical search and its input contract](vertical-square-searches-and-a-fixed-trace-on-clean-norm-planes.md)

The tempting direct polynomial Pell transport also has a precise limited scope. Since \(\deg(\ell Q_{x,H})=3\), the leading degrees in \(a^2-\ell Q_{x,H}b^2=1\) have opposite parity for nonzero polynomials \(a,b\); hence its polynomial units are only the constants \(\pm1\). This does not exclude a rational-function descent with charged denominators. No statement here bounds all off-quartic support or proves an obstruction to the all-input \(L_N[1/4,O(1)]\) target. It isolates the remaining nonzero antisymmetric residue rather than assuming that every split is the designated plant.
