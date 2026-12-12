# Shifted graph divisors and fixed modes in elliptic tensor powers

Alexander Kolpakov — Thanksgiving 2026

For conjugate elliptic curves there are two ways to keep a small part of a large tensor. Translating graph divisors gives two explicit group sums that retain all the change of line bundle. Passing to the Frobenius action gives a different test. Among positive selections that commute with independent changes of unitary bases in the two determinant-normalized representations, a four-dimensional component of any odd tensor power attains the largest possible difference in fixed-mode mass. The first test can use public elliptic arithmetic when the maps and their duals are supplied. The second identifies a component to read at the hidden primes of a composite.

## What a shift changes

Work over an algebraically closed field and let \(f_i:E\to E'\) be elliptic-curve homomorphisms. Write \(\Gamma_i\) for their graphs in \(E\times E'\). Translation by \((P_i,Q_i)\) takes \(\Gamma_i\) to the fiber \(u_i^{-1}(c_i)\), where \(u_i(x,y)=y-f_i(x)\) and \(c_i=Q_i-f_i(P_i)\). This sign convention translates the points of the graph. The corresponding line bundle is \(u_i^*\mathcal O_{E'}([c_i])\).

For integers \(m_i\) form the tensor product of the translated graph bundles to powers \(m_i\). Divide it by the same product of untranslated graph bundles. Under the usual identification of \(\operatorname{Pic}^0(E\times E')\) with \(E\times E'\), the quotient is exactly
\[
 \left(-\sum_i[m_i]\widehat f_i(c_i),\ \sum_i[m_i]c_i\right).                 \tag{1}
\]
Indeed \(\mathcal O([c]-[O])\) represents \(c\), and pullback along \((-f_i,1)\) acts by the dual column \((-\widehat f_i,1)\). The Néron–Severi class is independent of the translations. With the product polarization its symmetric homomorphism has diagonal entries \([\sum m_i\deg f_i]\), \([\sum m_i]\) and lower left entry \(-\sum [m_i]f_i\). This follows by adding \(u_i^\vee u_i\), using \(\widehat f_i f_i=[\deg f_i]\). Formula (1) compares tensors with the same untranslated data. [Milne, *Abelian Varieties*, §§9–10](https://www.jmilne.org/math/CourseNotes/AVc.pdf) · [Guerra, product-surface coordinates, §2.3](https://rendiconti.dmi.units.it/volumi/51/006.pdf#page=4).

If all maps equal one \(f\), the second coordinate \(C=\sum_i[m_i]c_i\) determines the first as \(-\widehat f(C)\). Thus testing equality of these two line bundles needs just the point \(C\). For several maps the two sums suffice without expanding tensor words. Over an odd squarefree composite, public maps, shifts, and, where needed, evaluable duals permit the same elliptic additions with gcd checks. Different identity tests in the two residue fields give a proper divisor. The cost includes evaluating the supplied maps and \(O(\sum_i\log(2+|m_i|))\) group operations. In particular, for one unprovided native homomorphism this argument still needs the values \(f(P_i)\), or the offsets \(c_i\) from another construction.

## A single Frobenius mode on the conjugate-curve shell

For \(n=pq\) and a public unit \(a\), take \(j=u+v\sqrt a\) and \(\bar j=u-v\sqrt a\). At a native prime \(r\), compare the curves \(E_j,E_{\bar j}\) over \(\mathbb F_{r^2}\) using models compatible with conjugation. When \(a\) is nonsquare there, the curves are conjugate and have equal Frobenius traces. When \(a\) is square there, their chosen components descend to \(\mathbb F_r\). In the following calculation assume that the conjugate pair is ordinary, and that the split pair is ordinary and geometrically nonisogenous. These are conditions on the local comparison. [Conjugate graph-divisor shell and the finite-field probability estimate](https://github.com/sashakolpakov/wimmelbilder/blob/61f6a452bbca3c3f2f6239b20ec9092007a7b9b4/research/2026-12-12-201147-739000Z-hourly-78f94865a8ca/a-conjugate-elliptic-isogeny-shell-for-every-composite.md).

Choose a complex realization of the characteristic-zero Frobenius eigenvalues on the two rational Tate modules \(V_1,V_2\). Divide the two degree-two Frobenius matrices over \(\mathbb F_{r^2}\) by \(r\), so their eigenvalues are \(z_i,z_i^{-1}\) on the unit circle. The ordinary phases have infinite order. At the conjugate site we may take \(z_1=z_2\). At the chosen split site \(z_1,z_2\) are multiplicatively independent. To check the latter assertion, write the prime-field ordinary Frobenii as \(\pi_i\), with \(z_i=\pi_i^2/r\) up to inversion. In their respective imaginary quadratic fields, the valuations of \(\pi_i\) at the two primes above \(r\) are 1 and 0. If the fields coincided, after conjugating one Frobenius if needed, the ratio of the two Frobenii would be a unit of the same imaginary quadratic ring of integers, hence a root of unity. Equal powers would give an isogeny over a finite extension. Thus the fields are distinct and intersect in \(\mathbb Q\). A relation \(z_1^s=z_2^t\) would make their common value rational of absolute value one. Infinite order forces \(s=t=0\). [Tate, *Endomorphisms of abelian varieties over finite fields*](https://doi.org/10.1007/BF01404549).

Consider \(U_k=(V_1^\vee)^{\otimes k}\otimes V_2^{\otimes k}\), for \(k\ge1\). Its eigenvalues have the form \(z_1^{-s}z_2^t\), with \(s,t\in\{-k,-k+2,\ldots,k\}\). The fixed eigenvalue therefore occurs on the diagonal \(s=t\) at the ordinary conjugate site and at the origin alone, when present, at the ordinary nonisogenous site. With uniform eigenword weights the fixed fractions are
\[
 4^{-k}\binom{2k}{k},\qquad
 4^{-k}\binom{k}{k/2}^{\!2}\,\mathbf1_{2\mid k},                         \tag{2}
\]
where the second expression is zero for odd \(k\). The first is the probability that two independent binomial counts agree. The increasing tensor degree by itself dilutes the fixed fraction.

An equivariant choice of components has a sharp optimum. Normalize the Frobenii as above and diagonalize them in unitary bases. Take any common nonzero positive semidefinite weight \(W\) commuting with the independent \(\mathrm{SU}(2)\) actions on the two factors. The fixed fraction is \(\operatorname{tr}(W\Pi)/\operatorname{tr}W\), where \(\Pi\) projects onto the native eigenvalue \(1\). On a component \((\operatorname{Sym}^h V_1)^\vee\otimes\operatorname{Sym}^l V_2\) of the normalized representations, \(0\le h,l\le k\), \(h,l\equiv k\bmod 2\), the excess of the conjugate fraction over the split fraction is
\[
 \frac{\min(h,l)+1-\mathbf1_{2\mid k}}{(h+1)(l+1)}.                      \tag{3}
\]
In unnormalized Tate notation each degree-\(h\) constituent includes \((\det V_1)^{(k-h)/2}\) before taking its dual, and similarly on the second side. The full twists cancel the apparent difference of weights when \(h\ne l\).

Indeed, the weights of each symmetric power are single copies of the integers from \(-h\) to \(h\) at step two. The conjugate comparison counts common weights and the split comparison counts joint zero weights. Decomposing the tensor powers into irreducibles, Schur's lemma makes \(W\) the identity on each representation factor times a positive operator on its multiplicity space. The excess is consequently a convex combination of (3), including for coherent choices within a multiplicity space. [Elkies, \(\mathrm{SL}_2\) representations, Lecture 11](https://people.math.harvard.edu/~elkies/M222.23/).

For odd \(k\), (3) is \(1/(\max(h,l)+1)\). Its maximum is **\(1/2\)** at \(h=l=1\). For even \(k\ge2\), take \(h\le l\). The value is \(h/((h+1)(l+1))\), largest at **\(2/9\)** for \(h=l=2\). To select a maximizing component, pair all but one copy on each side for odd \(k\) and take the exterior square of each pair. For even \(k\), leave two copies on each side and take their symmetric square. The paired determinants contribute a common scalar that cancels between the two sides. This gives one four-dimensional component with fixed dimensions \(2,0\) for odd \(k\), or one nine-dimensional component with fixed dimensions \(3,1\) for even \(k\). The reduced component description uses the parity of a binary \(k\). Applying a projector to an arbitrary expanded tensor would have a separate input cost.

Translations of the elliptic curves act trivially on geometric \(H^1\). By Künneth, pullback under addition sends \(v\) to \((v,v)\), as one sees by restricting to each factor through the origin. Pulling back along \(P\mapsto(P,A)\) gives \(v\). The point information in (1) can therefore matter in a calculation using marked divisors even when the unmarked representation in (2) is unchanged.

## The remaining arithmetic operation

For the four-dimensional component there is already a scalar test. With \(T_i\) the unnormalized elliptic traces over \(\mathbb F_{r^2}\),
\[
 r^2\det(1-F\mid V_1^\vee\otimes V_2)=(T_1-T_2)^2 .
\]
It vanishes at the conjugate site. At an ordinary nonisogenous split site \(T_i=t_i^2-2r\), where \(t_i\) are prime-field traces, and \(t_1\ne\pm t_2\). For \(r>16\), the Hasse bounds give \(0<|t_1\pm t_2|<r\), so the scalar is nonzero even modulo \(r\). A public residue with these two properties would give a factor by one gcd. The pairing construction removes any need to scan the tensor power. Computing that residue without access to either native Frobenius in \(L_n[1/4,O(1)]\) work is the unresolved step. Formula (3) concerns positive weights with the indicated independent symmetries. A supplied correspondence between the curves or an observable using further marked points has different symmetry and could change the test.

## Finite checks

The public shift calculation used \(E:y^2=x^3-36x\), \(P=(12,36)\) modulo 4661, the graphs of \(1,-1\) with exponents \(1,-1\), and a common vertical offset \(C=[20]P\). Formula (1) gives \((-[2]C,O)\). Public arithmetic obtained \(C=(4181,553)\); doubling exposes \(\gcd(2\cdot553,4661)=79\). The offset was chosen from previously known native orders. Varying it as \(C=[j]P\) for every \(0\le j<60\) gave asymmetric terminal identities at \(j=15,20,30,40,45\). Direct restrictions of the graph divisors to the two axes agreed in all 240 checks across the two native fields. This example uses two supplied endomorphisms. [Earlier elliptic fixture](https://github.com/sashakolpakov/wimmelbilder/blob/61f6a452bbca3c3f2f6239b20ec9092007a7b9b4/research/2026-12-12-201147-739000Z-hourly-78f94865a8ca/short-elliptic-relations-in-weighted-multinomial-tensor-powers.md).

A separate grader was given \(r=5,7,11,13\). At each prime it counted points on an ordinary conjugate pair and on a pair of ordinary base curves with distinct Frobenius fields. Over \(\mathbb F_{25}\), for example, the conjugate pair had traces \((-6,-6)\) and the split pair had traces \((-6,-1)\). For \(1\le k\le7\) there were 472 exact characteristic-polynomial gcd checks on the symmetric-power components, 72 direct kernel dimensions and 56 full tensor comparisons. All 28 comparisons of the two types at the same prime and degree gave the maximizing component in (3). These checks used the specified primes to construct Frobenius matrices.
