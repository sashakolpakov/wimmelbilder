# Clean rank-two planes for fixed-critical norm fields

For an odd nonsquare composite \(N\), a polynomial-size public bank of affine **planes** contains a global norm representing every nontrivial factorization of \(N\) somewhere in the bank. Every rational split in every chart returns a proper divisor. Each chart has the same signed critical target \(+1\) for its planted roots, a public integral center for its field law and an exact polynomial-bit sampler for all its fields in a written coefficient box of sufficient height. The construction chooses an irreducible polynomial at one auxiliary prime using seven linear conditions. These allow an entire trace remainder to vanish and leave just two independent field directions. This result was developed with ROOT and the independent quadratic reviewer. The general three-direction construction admits freely prescribed compatible trace remainders. [Rank-three charts](rank-three-unit-charts-with-a-fixed-integral-norm-witness.md) · [Fixed critical unit](norm-one-units-in-consecutive-evaluation-fields.md)

## The auxiliary irreducible

Use \(\xi=X-s\) with \(s\) even, \(Z=\xi(\xi-1)\), \(\ell=1+4Z\), and \(\delta=-1/4\). The conjugation is \(\xi\mapsto1-\xi\). Take \(k=3^j\ge9\), \(d=2k\), \(h=k-2\), and \(\eta=2^{-d}=4^{-k}\). The binary factor is \(J_2(\xi)=\xi^{2k}+\xi^k+1\). It is irreducible, and distinct from its translate by one. Its norm is the degree-\(d\) irreducible binary field reduction. [Binary norm and its two integer evaluations](consecutive-evaluations-in-an-exact-quadratic-norm-field.md#the-binary-norm-and-the-two-integer-evaluations)

Let \(q>3\) be a prime with \(q^{k-7}\ge2(d+32)\). Prescribe distinct \(r,t\in\mathbb F_q\setminus\{0,1,-1\}\) with \(rt=N\bmod q\). Set \(e=t-r\), \(j_1=-e/2\) and \(D_*=(e+j_1\delta)\delta^h\). Choose a monic irreducible \(J\) of degree \(d\) over \(\mathbb F_q\) satisfying
\[
 J(0)=r,\quad J(1)=t,\quad J(1/2)=\eta,\quad J(-1)=J(2)=1,
 \qquad J'(1/2)=D_*,\quad [\xi^{d-1}]J=j_1-k.                     \tag{1}
\]
All rational constants are reduced in \(\mathbb F_q\). The five sites are distinct. With monicity and the next coefficient fixed, the six finite value and derivative equations are ordinary Hermite interpolation of length six. There are exactly \(q^{d-7}\) candidates. Sample one uniformly by linear algebra, test irreducibility, and retry if necessary.

Here is a uniform lower bound on the acceptance probability. Put \(Q=q^d\). For \(\alpha\in\mathbb F_Q\) of degree \(d\), \(J(a)=\mathrm N(a-\alpha)\) for its monic minimal polynomial. Its next coefficient is \(-\mathrm{Tr}(\alpha)\), and \(J'(1/2)/J(1/2)=\mathrm{Tr}((1/2-\alpha)^{-1})\), with both field maps to \(\mathbb F_q\). Use character orthogonality for the five nonzero norm values and the two trace values. The trivial term is \((Q-5)/((q-1)^5q^2)\). Every other complete character sum has absolute value at most \(16\sqrt Q\). Indeed the lifted multiplicative characters are supported at distinct linear factors. If any multiplicative character is nontrivial, a product encoding them in one primitive character has an exponent at its corresponding site nonzero modulo that character's order. For a nontrivial additive contribution the phase \(\lambda x+\mu/(1/2-x)\) has a simple pole at infinity or at \(1/2\), excluding an Artin–Schreier difference over the algebraic closure. The bounds for the pure multiplicative sum and for the mixed sum have absolute constants here, since there are at most five linear factors and at most two simple poles. Removing any of the five sites at which a character was trivial changes the complete sum by at most five. Apply the corrected theorems over the **base field \(\mathbb F_Q\)** with extension degree one. [Fu and Wan, Theorems 4.5–4.6 and Remark 4.7](https://arxiv.org/pdf/1303.3650v3#page=16)

The normalization in character orthogonality bounds the combined error by the same \(16\sqrt Q\). Fewer than \(d\sqrt Q\) elements lie in the union of proper subfields. Thus the number of degree-\(d\) elements meeting the conditions is at least \(q^{d-7}/2\) under the displayed guard. Dividing by \(d\) counts irreducibles. Each chart takes at most \(2d\) interpolation trials in expectation, using polynomial bit work in \(d,\log q\). The extension field and its characters are used only in the count.

## A trace remainder that vanishes at both primes

Write any such factor as \(A(Z)+\xi B(Z)\) by monic division, with \(A\) monic of degree \(k\) and \(\deg B\le k-1\). At the binary prime,
\[
 B_2=T_k^2+T_k,\qquad T_k=\xi^k+(1-\xi)^k\in\mathbb F_2[Z].
\]
Indeed \(J_2(\xi)+J_2(1-\xi)=B_2\). The invariant \(T_k\) has degree \((k-1)/2\) in \(Z\), since the coefficient of \(\xi^{k-1}\) is one. Also \(T_k(0)=T_k'(0)=1\), by differentiating at \(\xi=0\), where \(dZ/d\xi=1\) in characteristic two. Hence \(S_2=B_2/Z\) is monic of degree \(h\) with constant one. Its next coefficient vanishes since \(k-2\) is odd and exceeds \(\deg T_k\).

Over \(\mathbb F_q\), the leading coefficient of \(B_q\) in degree \(k-1\) is \(k+[\xi^{d-1}]J=j_1\). Indeed \(Z^k=\xi^{2k}-k\xi^{2k-1}+\cdots\). Evaluating at \(0,1\) gives \(B_q(0)=e\). Evaluating at \(-1,2\) gives \(3B_q(2)=0\). Differentiating \(A_q(Z)+\xi B_q(Z)\) at \(\xi=1/2\) gives \(B_q(\delta)=D_*\). Consequently
\[
     S_q=B_q/(e+j_1 Z),\qquad S_q(0)=1,\qquad S_q(\delta)=\delta^h .
\]
This is a monic polynomial of degree \(h\). The denominator at \(\delta\) is nonzero for \(q>3\).

Choose \(S=Z^h+(4Z+1)R\) with \(R(0)=1\), \(\deg R\le h-2\). Interpolate its other coefficients by CRT from \(R_2=S_2-Z^h\) and \(R_q=(S_q-Z^h)/(4Z+1)\). Both have the required constant and degrees. This gives a monic integer \(S\) with reductions \(S_2,S_q\), \(S(0)=1\) and \(S(\delta)=\delta^h\). Centered CRT representatives give \(\|S\|_\infty\le 10(q+1)\). The remainder of the \(B\) trace modulo \(S\) is now prescribed to be zero **over the integers**. For \(A\), take \(a\in\mathbb Z[Z]\) of degree \(<h\) by centered CRT from \(A_2\bmod S_2,A_q\bmod S_q\), so \(\|a\|_\infty\le q\). The following explicit polynomial formulas give a plant with exactly these remainders.

## Two independent field directions

Define the public monic rational polynomial
\[
 E=a+S(Z^2+e_1Z-a(0)),\qquad
 e_1=4\bigl(a(\delta)/\delta^h+\delta^2-a(0)-\eta/\delta^h\bigr).
\]
It has degree \(k\), \(E(0)=0\) and \(E(\delta)=\eta\). As \(h\) is odd, \(\delta^2-\eta/\delta^h=1/8\), and \(a(\delta)/\delta^h\) is an integer. Thus \(2e_1\) is odd. Let \(a_1\bmod 2q\) be the CRT of the coefficients of \(Z\) in \((A_2-a)/S_2,(A_q-a)/S_q\). Choose odd integer lifts \(U_0,V_0\) of \(r,t\bmod q\). Fix the public half-integer \(z_0\) by
\[
       z_0\equiv e_1+2(U_0+V_0)-a_1\pmod{2q},\qquad |z_0|\le q .
\]
For any odd integers \(U,V\) lifting \(r,t\), put \(u=(U+V)/2,\ v=(V-U)/2\). Take
\[
 G=(E+uS\ell)+(2\xi-1)S(v+z_0 Z).
\]
Its two integer traces are
\[
 A=a+S\big[Z^2+(e_1+4u-z_0)Z+U-a(0)\big],\qquad
 B=S[V-U+2z_0 Z].
\]
Thus \(G(0)=U,\ G(1)=V,\ G(1/2)=\eta\). The \(A\) quotient has the prescribed leading, linear and constant coefficients at both primes. The \(B\) quotient has the correct constant. At two its linear coefficient is odd, as required by \(B_2=ZS_2\). At \(q\) the prescribed \(A\) and equality \(G(1/2)=J(1/2)\) fix this last coefficient uniquely since \(\delta S_q(\delta)/2\ne0\). Hence \(G\) has both prescribed reductions.

Let \(F(Z)=G(\xi)G(1-\xi)\). When \(UV=N\), use \(u^2-v^2=N\) to get
\[
 \begin{split}
 F&=F_*+2uD_1+(4u^2-2z_0v)D_2,\\
 F_*&=E^2+NS^2\ell-z_0^2 S^2\ell Z^2,\qquad
 D_1=S\ell E,\qquad D_2=S^2\ell Z .
 \end{split}                                                         \tag{2}
\]
The two directions have distinct degrees \(2k-1,2k-2\), so they define a rational affine plane of rank exactly two. They preserve both evaluations \(F(0)=N,\ 4^dF(\delta)=1\). These are linear directions of the public field space. The explicitly planted points of (2) obey the additional equation \(u^2-v^2=N\).

Use all integral fields of this plane with the prescribed binary and clean **field** reductions and a written height cutoff. A public center is supplied by (2) evaluated at \(u_0=(U_0+V_0)/2,\ v_0=(V_0-U_0)/2\), keeping \(N\) in \(F_*\). This is the integral norm for \(U_0,V_0\) plus \((N-U_0V_0)S^2\ell\), a multiple of \(2q\) coefficientwise. Exact lattice sampling, including saturation and the actual coefficient-height test, takes expected polynomial bit work in rank two. For positive \(UV=N\) a public height of order \(k(q+1)^2(N+4^k(q+1))^2\) suffices in \(Z\): the formulas for \(A,B\) bound each trace height by \(O((q+1)(N+4^k(q+1)))\), and \(F=A^2+AB-ZB^2\). A sufficiently large absolute constant also includes the center with \(|U_0|,|V_0|\le q\). Alternatively compute a height by interval arithmetic directly in those formulas. In the original coordinate \(Y=Z-s(s+1)\) one may expand the written chart and use a cutoff larger by \((d+1)(1+s(s+1))^d\). All these heights have polynomial binary length at native parameters. [Uniform integer points in a bounded rational polytope](uniform-lattice-points-after-adaptive-linear-measurements.md)

## Coverage and factor readout

For \(L=\lceil\log_2(2N)\rceil\) take the usual bank of \(L\) primes in \([Y,2Y]\), \(Y\asymp L^4\), prime to \(2N\) and satisfying the local guard above. Use the native choice of \(k=3^j\asymp(L/\log(2L))^{1/4}\) and sufficiently large inputs. The interval contains enough primes and they can be enumerated in polynomial time. For each unordered pair of distinct residues with product \(N\bmod q\) and both outside \(\{0,1,-1\}\), choose an orientation and draw its \(J\) by (1). Each positive nontrivial factorization \(UV=N\) has some listed prime avoiding \((U-V)(U^2-1)(V^2-1)\), a nonzero integer of magnitude below \(N^5\). For this chart, after ordering \(U,V\) as prescribed, (2) plants precisely these operands. This works for every successful draw of the local irreducible, simultaneously across the bank. Its \(O(LY)\) charts take polynomial expected setup work in total. [Clean-prime bank and its size](blocked-radix-affine-sections-for-consecutive-norm-fields.md#native-tradeoffs-and-factor-readouts)

Every field sampled in any chart is irreducible by its binary reduction. If \(F(\xi(\xi-1))\) splits over \(\mathbb Q\), its two monic factors of degree \(d\) reduce at \(q\) to \(J(\xi)\) and \(J(1-\xi)\), distinct irreducibles by their endpoint values. Their evaluations give a factorization of \(N\) in which both factors avoid \(0,1,-1\bmod q\), so their absolute values are proper divisors. The bank proves existence on these planes. The relative frequency of split fields in a chart and the cost of finding one from that support remain open.
