# Polynomial moments on fixed quaternary norm shells

LOCAL constructive source. A fixed positive definite integral quadratic form in four variables has an acquired exact polynomial-moment functional at a supplied factored coefficient index. In particular, one can retain an individual fixed quaternion order and polynomial marks in all its coordinates. The construction uses weighted theta series directly; it does not assume an unknown eigenbasis or an effective Jacquet--Langlands intertwiner. It supplies neither an exact trace constraint nor all-input classical expected L_N[1/4,O(1)] factoring.

## 1. The fixed lattice and the input contract

Fix once and for all a positive definite integer-valued quadratic form

    Q(x)=1/2 x^T A x,  x in Z^4,

where A is symmetric integral with even diagonal. Its level L is the least positive integer for which L A^{-1} is integral with even diagonal. Both A and L are fixed constants, independent of the integer N ultimately being factored. A finite fixed menu of such forms is allowed, with the number of members charged. This is not a uniform assertion for input-dependent quaternion orders or growing lattice discriminants. In particular, an input-dependent ideal, coset or suborder inside a fixed ambient order can change the lattice level and is not free; an N-dependent coefficient mark is allowed, but a growing congruence condition must use an explicitly charged predicate such as Section 5.

Input consists of a polynomial F in four variables with rational coefficients, of numerical total degree D, and an integer P supplied either as a certified prime or as the product of two distinct certified primes. There is an unconditional Las Vegas algorithm returning exactly

    T_{Q,P}(F)=sum_(x in Z^4, Q(x)=P) F(x)                         (1)

in expected exp(O_Q(D)) poly_Q(log P, coefficient data, D) bit work. A written common denominator can be retained in the output. Degrees are numerical parameters: a large binary exponent in a sparse polynomial is not free. The same method also accepts a general factored coefficient index, but the two stated formats suffice here and keep the input contract explicit.

## 2. Weighted theta forms with an acquired descriptor

Put G=A/2 and let Delta_Q=sum_(i,j)(G^{-1})_{ij} partial_i partial_j. A homogeneous polynomial h of degree d is Q-harmonic if Delta_Q h=0. For such h the series

    theta_{Q,h}(z)=sum_(x in Z^4) h(x) exp(2 pi i Q(x) z)          (2)

is a holomorphic modular form of integral weight 2+d at the fixed lattice level, with the lattice character; restricting to Gamma_1(L) removes that character. Positive harmonic degree gives a cusp form, although cuspidality is not needed below. Odd degrees vanish identically because x and -x occur together.

This is the weighted theta theorem. A directly inspected classical source is [Pizer, Definition 2.8 and Remark 2.9, printed pp.350-351](https://wstein.org/papers/bib/pizer-algorithm_for_computing_modular_forms_on_gamma0.pdf#page=11); his Theorem 2.14 and proof, pp.353-354, apply it explicitly to polynomial quaternionic theta entries. Rational h in the lattice coordinates gives rational Fourier coefficients even if one uses real orthogonal coordinates to prove the transformation law. No real-coordinate approximation enters the algorithm.

[Bruin, Theorem 1.1 and Remark 1.3, printed pp.20-21](https://www.numdam.org/item/10.5802/pmb.a-133.pdf#page=2) acquires a coefficient of a supplied integral-weight modular form at a factored index. At fixed level, its unconditional expected cost is exponential in the numerical weight and polynomial in the descriptor and index bit lengths. This is the unconditional contract, not the stronger GRH-dependent polynomial-weight bound.

The descriptor of (2) is itself acquired. Bruin requires only coefficients through k d(Gamma_1(L)), with k=2+d and the level-dependent factor fixed. Positive definiteness bounds every integer coordinate contributing to these coefficients by C_Q sqrt(d+1). Thus there are O_Q((d+1)^2) candidate lattice points, obtained by ordinary enumeration of that small box. Their exact Q-values and h-values give the entire required initial expansion. If h has coefficient height B, these evaluations and their sums have bit lengths polynomial in B and d; in particular evaluating a degree-d monomial there costs O(d log(d+2)) additional bits. This preliminary enumeration depends on d, not on P. Applying Bruin then gives T_{Q,P}(h) in exp(O_Q(d)) poly_Q(log P,B,d) expected work.

## 3. Arbitrary polynomial marks

Decompose F into homogeneous parts. The rational Fischer decomposition in this fixed quadratic space writes each homogeneous part F_e uniquely as

    F_e=sum_(j=0)^floor(e/2) Q^j h_(e-2j),
    Delta_Q h_(e-2j)=0.                                        (3)

This decomposition has a polynomial bit algorithm in fixed dimension. For completeness, the homogeneous degree-e coefficient space has dimension binom(e+3,3). Form the rational matrices for Delta_Q and multiplication by Q, and solve for (3) by exact linear algebra. The direct-sum property follows from the harmonic decomposition, or inductively from

    Delta_Q(Q^j h_l)=4j(l+j+1) Q^(j-1) h_l

when h_l is harmonic and homogeneous of degree l. These factors are nonzero for j>0. Matrix sizes are polynomial in e and their entry heights are O_Q(log(e+2)); standard determinant bounds therefore give polynomial denominator and numerator bit lengths. This also proves the claimed coefficient-height invoice without assuming an orthogonal basis of algebraic numbers.

On the norm shell Q=P, equation (3) becomes

    T_{Q,P}(F_e)=sum_j P^j T_{Q,P}(h_(e-2j)).                    (4)

There are polynomially many component queries, the largest weight is D+2, and multiplying by known P^j adds O(D log P) bits. Equations (2)-(4) prove (1). The number of shell points is at most O_Q((P+1)^2), so the elementary containing-box bound also confirms that the final rational output has polynomial bit length in D, log P and the written mark height. This output-height observation is not used to enumerate the shell.

## 4. Individual quaternion orders and trace moments

Fix a definite rational quaternion algebra and a fixed integral order O with a written Z-basis. Its reduced norm is a form Q as in Section 1, and its reduced trace t(alpha) is an integer linear form. The source therefore gives exact sums over alpha in O of any written polynomial in those four coordinates, at Nr(alpha)=P. Several orders can be processed separately; there is no genus average or identification of their individual counts.

An especially direct family uses the recurrence

    C_0(t,u)=1, C_1(t,u)=t,
    C_j(t,u)=t C_(j-1)(t,u)-u C_(j-2)(t,u).

The polynomial Z_j(alpha)=C_j(Tr(alpha),Nr(alpha)) is harmonic. To see this in real Hamilton coordinates, write alpha=(a_0,a_1,a_2,a_3), Tr(alpha)=2a_0 and Nr(alpha)=|alpha|^2. The generating function is

    sum_(j>=0) Z_j(alpha) z^j=(1-2a_0 z+|alpha|^2 z^2)^(-1).

For fixed nonzero real z its right side is z^{-2}|alpha-z^{-1}e_0|^{-2}, harmonic away from its pole in dimension four. Expanding near z=0 proves harmonicity coefficientwise; equivalently these are the parameter-one Gegenbauer zonal harmonics. This proof is an identity of polynomials, not a numerical evaluation. Even j give weights 2+j; odd j give zero sums.

Consequently the values

    sum_(alpha in O, Nr(alpha)=P) C_(2j)(Tr(alpha),P)            (5)

are acquired at cost exp(O_O(j)) poly_O(log P). Since C_(2j)(t,P) is monic in t^(2j), triangular arithmetic recovers all even trace moments through any supplied degree. Odd trace moments vanish by alpha -> -alpha. Thus the moments retain which fixed order contains an embedding, rather than just their aggregate Hurwitz class number.

Pizer's polynomial Brandt entries give another interpretation of (5). The present construction sums actual order elements and does not divide by a unit group or identify conjugacy orbits. If a separate interface uses a fixed factor |O^times|, that rational factor is explicitly applied afterward; no normalization is inferred from matrix dimension alone. The fixed-lattice proof avoids multiplicity and intertwiner questions entirely.

For example, on the fixed Lipschitz norm Q(a,b,c,d)=a^2+b^2+c^2+d^2 one can acquire all low-degree polynomial moments of the physical four-square representations of P. The slice a=0 is r_3(P), but the indicator of that exact slice is not a low-degree polynomial supplied by this theorem. A known point or a known trace value does not change that distinction.

## 5. Actual finite predicates modulo a small prime

There is an acquired marked extension, keeping the same physical shell. Suppose R(x),J(x) are integer polynomials of degrees r,m in the fixed lattice coordinates; ell is a supplied prime, a>=1, and c is a supplied residue modulo ell. Define

    e(x)=1-(R(x)-c)^(ell-1),
    B_a(u)=sum_(j=a)^(2a-1) binom(2a-1,j)u^j(1-u)^(2a-1-j).

The integer polynomial B_a is divisible by u^a and 1-B_a by (1-u)^a. Hence F=J B_a(e) equals J times the indicator of R=c modulo ell, with congruence modulo ell^a on every integer lattice point. Applying (1) and reducing the resulting integer gives exactly

    sum_(Q(x)=P, R(x)=c mod ell) J(x) modulo ell^a.              (6)

Its numerical degree is at most m+(2a-1)(ell-1)r. Coefficient heights are polynomial in those numerical parameters and the input heights, by the binomial formula and the coefficient l1 norm. A short written table of residue values has the same degree with a polynomial charge for its entries. This includes ell=2 and 3: no Hurwitz denominator occurs in the element count. Rational marks can be denominator-cleared, with modular division allowed only for a unit denominator.

For log P=O(log N), fixed Q, and m+a ell r=O(Q_N), this genuinely joint operation fits exp(O(Q_N)) expected work. The case r=0 is handled as a constant predicate. As with the prior Hermite source, increasing a increases output precision for the same mod-ell condition; it does not impose R=c modulo ell^a, and different predicates cannot be merged by CRT without a separate equality argument.

## 6. Remaining acquisition issue

The source adds exact physical polynomial marks and individual fixed orders to the acquired moment inventory. It is not a uniform contractor for growing lattices, hard coordinate intervals, exact prescribed traces, or an unfactored index. Nor does fixed dimension of the Brandt module by itself compute a new ternary squareclass coefficient. To use these moments for the all-input factoring goal, one must still prove an affordable arithmetic readout or a useful concentration statement for their actual shell law. No such assertion is made here. The primary passages were read directly; all work was symbolic and LOCAL, with no experiments, executable mathematical tests, Git changes or publication.
