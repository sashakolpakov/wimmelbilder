# A principal base ideal with a visible split orientation

Given an odd Blum semiprime \(N=pq\) with its two distinct factors unknown, the algorithm below returns a verified factor or jointly constructs a parameter \(k>0\), an odd integer \(V>1\) coprime to \(N\), and an invertible ideal \(I\) of index \(V\). It works in the following actual orders of degrees \(h,2h\), for odd \(h\ge7\) and \(N>(16h)^{1600h}\):
\[
 b_i=2i-1\quad(1\le i<h),\quad Q(y)=\prod_i(y-b_i^2),\quad
 1+N(y+k)Q(y)=0,\quad z^2=y,\quad
 x=-1/(y-1),\quad t=1/(z-1),\quad B=\mathbb Z[x],\quad A=\mathbb Z[t].
\]
The construction takes expected polynomial bit work in \(h+\log(2N)\), including the optional independent quadratic-character rows. It gives \(k\equiv-1\bmod16\) and polynomial-bit data. The involution \(\iota z=-z\) exchanges the two coprime orientations above one **principal** ideal \((\theta)\) of \(B\):
\[
    I\,\iota I=\theta A,\qquad \operatorname{Nm}_{A/B}(I)=\theta B,
       \qquad (V/N)=-1.
\]
Thus the selected orientation kills every ideal class character pulled back by the relative norm. Its absolute norm has the same rational quadratic character as either hidden ramified involution. These conclusions hold without factoring \(V\). The construction chooses the field together with the ideal. A subsequent test of the orientation has a conditional factor guarantee stated below. The composite orientation and the simultaneous norm congruences were developed in the archive discussion. [Prime selection by prescribed characters](selecting-an-auxiliary-prime-by-unramified-quadratic-characters.md) · [Dyadic orders and their marks](binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md#the-dyadic-conductor-and-the-choice-of-order)

## An integer norm and its two orientations

The pencil is irreducible in degrees \(h,2h\) under the stated input hypotheses. Here \(A=B\oplus Bt\) with \(t^2+2xt+x=0\), and \(B=A\cap\mathbb Q(y)\), by the dyadic-order calculation. Choose positive coprime integers \(a,b\). For \(C_i=b+a b_i^2\), \(C=\prod_i C_i\), set
\[
  \theta=a-(a+b)x=(ay+b)/(y-1),\qquad
  V=\operatorname{Nm}_{\mathbb Q(y)/\mathbb Q}(\theta)
     =a^h+NC(ak-b).
\]
The formula comes from evaluating the defining polynomial at \(-b/a\) and at \(1\), where its value is one. Suppose \(V>1\) is odd, coprime to \(ab(a+b)N\), and comes with a square root \(w\) of \(-ab\) modulo \(V\). The quotient \(B/(\theta)\) has cardinality \(V\), so \(V\) annihilates it. In this quotient \(x=a/(a+b)\), and hence the quotient is exactly \(\mathbb Z/V\). The roots of the quadratic for \(t\) there are \(t_\pm=(-a\pm w)/(a+b)\); their difference is a unit. Define \(I=\ker(A\to\mathbb Z/V,\ x\mapsto a/(a+b),\ t\mapsto t_+)\). The quotient \(A/\theta A\) is the product of these two copies of \(\mathbb Z/V\). Thus \(I\) and \(\iota I\) are comaximal with product \(\theta A\), proving invertibility. The relative ideal norm equals \(\theta B\), for example by the determinant of \(I\hookrightarrow A\) as \(B\)-modules: the cokernel is \(B/(\theta)\) and its zeroth Fitting ideal is \((\theta)\). No maximality or discriminant condition at the divisors of \(V\) is needed.

## Constructing an orientation on every input

First test the primes through \(64h^2\) against \(N\). Let \(D\) be the product of the distinct odd primes dividing the sites \(b_i\) or their nonzero squared differences. These primes are within the trial range. Draw \(a=1+16Dj\) with \(j\) uniform in \([0,N)\); keep a unit modulo \(N\) with \((a/N)=-1\) and \(\gcd(\prod_i(1+a b_i^2),N)=1\). Report any proper gcd encountered. The residues of \(a\) modulo \(N\) are uniform. Among units the Jacobi sign is fair, and at either prime at most \(h-1\) further unit classes are excluded; the trial bound gives an absolute positive acceptance probability. Pick a positive \(b\) by CRT with
\[
   b\equiv1\pmod{16N},\qquad b\equiv-N\pmod a,\qquad
   -b\text{ a nonzero nonsquare modulo every prime dividing }D.
\]
The local choices can be found by trial at these small primes. The moduli are coprime. Now \(a,b,N,C\) are pairwise coprime. Also \(a+b=C_1\), and every \(C_i\) has 2-adic valuation one. The odd parts of the \(C_i\) are pairwise coprime: a common odd prime would divide a squared site difference, but \(a=1\bmod D\) and \(-b\) is a nonsquare there. The same local guard makes each \(a b_i\) coprime to the odd part of \(C_i\).

Construct \(X,Y\) by CRT so that
\[
 V=X^2+abY^2\equiv a^h-NC(a+b)\pmod{16aNC}.
\]
The following table gives the residues; all divisions in a row use units of its modulus. Put \(L_0=a^h-NC(a+b)\).

| Modulus | \(X\) | \(Y\) |
|---|---|---|
| \(N\) | \(0\) | \(a^{(h-1)/2}\) |
| \(a\) | \(N^{(h+1)/2}\) | \(0\) |
| Odd part of \(C_i\) | \((1+a^h)/2\) | \((1-a^h)/(2a b_i)\) |
| \(2^{h+3}\) | any square root of \(L_0\) | \(0\) |
| \(b\) | \(1\) | \(0\) |

Modulo \(N\), use \(b=1\); modulo \(a\), use \(-NCb=-Nb^h=N^{h+1}\). On the odd part of \(C_i\), \((a b_i)^2=-ab\), so \(X\pm a b_iY\) take the two unit values \(1,a^h\). The dyadic square root exists since \(L_0=1\bmod8\), and is found by binary lifting. The last row ensures coprimality with \(b\). These prescriptions give no simultaneous zero of \(X,Y\) at a prime dividing the CRT modulus \(M_0=16aNCb\).

Choose any positive representative \(Y\). Form its largest divisor coprime to \(M_0\) by repeated gcd division. Adjoin \(X=1\) modulo that divisor; then \(\gcd(X,Y)=1\). Increase \(X\) in its progression until \(V>a^h+16aNC\); a single multiple of the written bound suffices. The earlier congruences show \(V\) is coprime to \(ab(a+b)NC\), and \(\gcd(Y,V)=1\). Thus \(w=X/Y\bmod V\) is the required root, and
\[
                k=\frac{b+(V-a^h)/(NC)}a
\]
is a positive integer congruent to \(-1\bmod16\). Since \(V\equiv a^h\bmod N\), its Jacobi symbol is \(-1\). All products, dyadic lifts, gcds, evaluations, and CRT representatives have polynomial bit length in \(h+\log(2N)\). In particular the construction does not scan the numerical values of \(a,b,C,V\).

For the subfamily \(N=5\bmod8\) there is a shorter choice. Set \(a=2,b=1,C=\prod_i(1+2b_i^2)=1\bmod8\), and choose odd \(s\) with \(NCs^2=29\bmod32\); testing the 16 odd classes suffices. Then \(k=(1+NCs^2)/2=-1\bmod16\), \(X=NCs\), \(Y=2^{(h-1)/2}\), and \(V=X^2+2Y^2\) gives the same orientation and \((V/N)=(2/N)=-1\). Here \(V\) is odd and coprime to \(3NC\) since \(3\mid C\) and \(V=2^h\bmod NC\).

## Additional row certificates and the factor readout

If requested, simultaneously certify the independence of all \(E_i=(y-b_i^2)/(y-b_{i+1}^2)\), \(i=2,4,\ldots,h-3\), and \(W=(y+k)/(y-1)\). Use the parameter-selection rows at new primes \(l\) avoiding \(M_0\) and the site differences. In each row also exclude the unique \(k_l\) for which \(a^h+NC(ak_l-b)=0\bmod l\). This removes at most \(h\) possible simple-root arguments, since \(k_l=-y-1/(NQ(y))\) has degree \(h\). The cited quadratic-character lower bound remains positive at polynomially sized primes sufficiently large relative to \(h\). There are enough such primes outside the factors of \(M_0\) by its polynomial bit length. For the resulting nonzero target \(v_l=a^h+NC(ak_l-b)\), solve \(X^2+abY^2=v_l\bmod l\) by trial; the count is \(l-(-ab/l)>0\). Add this pair to the CRT table and the factor \(l\) to its modulus for the coprimality step. This preserves the principal ideal and its orientation. [Independent simple-root rows](unramified-squareclasses-and-factor-tests-in-a-nonmonic-pencil.md#selecting-the-parameter-and-certifying-the-rank)

Write \(G'=\operatorname{Pic}(A)/\mathrm{ext}\operatorname{Pic}(B)\). Relative norm on invertible ideals induces \(G'\to\operatorname{Pic}(B)/2\operatorname{Pic}(B)\) since an extended ideal has square norm. The image of \(I\) there is trivial. At each input prime \(r=p,q\), the odd local orders are unchanged by the dyadic enlargement and are totally ramified discrete valuation rings. The invertible ideal \(\mathfrak r_r=(r,t)\) has \(\mathfrak r_r^{2h}=rA\), and \(\operatorname{Nm}_{A/B}(\mathfrak r_r^h)=rB\) by the residue degree one and ramification index \(h\) of the base. Both hidden involutions \(c_r=[\mathfrak r_r^h]\) and the selected class \([I]\) therefore belong to this kernel. The unramified character of \(K(\sqrt N)/K\) on \(G'\) takes value \(-1\) at each \(c_r\). At \(I\) it is also \(-1\): extension of an invertible ideal to the maximal order preserves its absolute index by local principal generation, and the absolute norm is \(V\). This holds even when \(V\) meets the order conductor away from \(N\).

For any written odd \(m\), apply the binary ideal-power principality and generator-mark test to \((I/\iota I)^m\). The input is the two presented ideals; no prime decomposition of \(V\) is required. If \([I]^m=c_p\) or \(c_q\) in \(G'\), the test returns a verified factor. Indeed \(\mathfrak r_p^h I^m\) (or its \(q\)-version) becomes principal after multiplication by an extended ideal chosen locally trivial above \(N\). Dividing a generator by its conjugate cancels that extended ideal and gives a generator of \((I/\iota I)^m\) with opposite residues at \(p,q\), using \(\iota t=-t/(1+2t)\). All order units have simultaneous signs, so the returned generator gives a proper gcd. In particular the usual odd exponent on primes up to a numerical cutoff \(Y_0\) suffices if the 2-component of \([I]\) is one of the hidden classes and its odd part has \(Y_0\)-smooth order. For dense setup size \(s_0\), work is \(s_0^{O(h)}\operatorname{poly}(\log(2m))\), or \(L_N[1/4,O(1)]\) at native \(h\) and quarter-scale smoothness cutoff. The norm kernel and the negative character are unconditional. No simultaneous estimate for the two remaining class components is supplied. [Binary ideal powers and generator marks](binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md#the-dyadic-conductor-and-the-choice-of-order)

## Several orientations at one parameter

For a written numerical count \(n_0\ge1\), let \(V_0\) denote the preceding composite norm, including any row certificates. Take \(L\) a multiple of \(2abV_0M_0\), all row primes, and \((n_0^2)!\). Form
\[
    V_j=1+ab(jL)^2\quad(1\le j\le n_0),\qquad
    V=V_0\prod_{j=1}^{n_0} V_j .
\]
Each new block is one modulo \(V_0M_0\) and all row primes, so \(V\) gives the same required congruences for one new \(k\) by the original formula. The blocks are pairwise coprime: a common prime for \(i<j\) is coprime to \(abL\) and would divide \(j^2-i^2\), which divides \(L\). Their known roots of \(-ab\) are \(1/(jL)\bmod V_j\); \(V_0\) retains its original root. CRT thus supplies either orientation independently on each new block of this one principal base ideal. Even holding the orientation on \(V_0\) fixed, the \(2^{n_0}\) sign choices give distinct actual ideals. Setup and each requested orientation cost polynomial bit work in \(n_0,h,\log(2N)\); the entire list costs an additional factor \(2^{n_0}\).

More explicitly, let \(J_j\) be one oriented ideal at the \(V_j\)-block above \((V_j,\theta)\subseteq B\). Then \(J_j\iota J_j=(V_j,\theta)A\) by the same quotient calculation. In \(G'\), switching that block changes the total class by \(-2[J_j]\) in additive notation. The orientations therefore have one common image in \(G'/2G'\), one principal base norm and one negative character. Their odd components can differ; the construction does not require independence of the class increments.
