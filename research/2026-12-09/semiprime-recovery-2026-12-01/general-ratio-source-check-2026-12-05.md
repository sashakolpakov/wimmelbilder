# General-ratio source check and interruption record

This is a bounded algebra and provenance check, not a new factoring bound. The active objective remains classical expected \(L_N[1/4,O(1)]\) for every fixed input. No leading-constant optimization was performed. The detailed plane-curve manuscript is complete and was not changed during this check.

The proposed retained-record direction was first checked against `expected-work-with-retained-records-2026-12-05.md` and `two-success-moments-and-the-expected-exponent-2026-12-05.md`. Those completed notes already give the relevant conclusion: in their stated same-child-law model, a retained-record policy of expected work \(W\) yields a one-child redraw policy of expected work at most \(W^2\). Thus retention alone cannot lower the exponent in that model. This was an old result recovered, not a new theorem. Changes to the child law or paid work remain outside that statement.

Two side agents then checked a different, finite algebraic question. `continuity_handoff_audit` checked the general-ratio identities and independently reviewed the rational-geometry calculations below. `norm_family_hilbert_audit` derived the circle-family and fixed-twist calculations and checked their provenance. The separate agent's earlier refusal to develop a fixed-source incidence mechanism was not reassigned or rephrased. No stopped task or its partial output was accessed.

## The general-ratio identities

The completed forward source and full-unit receiver in `variable-gap-positive-word-menu-2026-12-04/` already contain the arbitrary symbolic identity
\[
 k=(s-t)(st+1)/(st),\qquad \phi(e_3)=(st+1)^2/(kst).
\]
Their acquired source and complete composition specialize to \(s=2t\). Put instead \(s=rt\), suppose \(t=a^2\) and \(k=z^2\), and set \(m=t-t^{-1}\). Direct algebra gives
\[
 k=(r-1)\left(t+\frac1{rt}\right),\quad
 \phi(e_3)=\frac{rk}{(r-1)^2},\quad
 \phi(e_2e_3)=\left(\frac{raz}{r-1}\right)^2,\quad
 \phi(e_1e_2e_3)=\left(\frac{rtz}{r-1}\right)^2.
\]
These formulas require the displayed denominators to be invertible. In a modular application the existing receiver also checks that the radical labels \(t+t^{-1}\) and \(rt+(rt)^{-1}\) are units. Recovery of \(t\) from the public labels uses the additional condition that \(r+1\) is a unit, since
\[
 k-(r-1)m=\frac{r^2-1}{rt}.
\]
At \(r=-1\) the labels collapse to \(k=-2m\); that case is not covered by the recovery formula.

On \(Y^2=X^3-DX\), the rational functions
\[
 a=Y/(2X),\quad t=a^2,\quad z_0=(X^2+D)/(2Y)
\]
satisfy \(z_0^2=t+D/(4t)\). Taking \(D=4/r\) therefore requires an actually supplied square root \(c_0^2=r-1\) to set \(z=c_0z_0\). A rational identity does not supply that square root. No completed general-ratio sampling law was found in the bounded provenance check.

## A circle constraint and its exact scope

One sufficient rational specialization is \(r=v_0^2\), \(r-1=w_0^2\). Writing \(d=2/v_0\) and \(h=2w_0/v_0\) gives \(d^2+h^2=4\), and the relevant congruent curve is
\[
 E_d:y^2=x^3-d^2x.
\]
The full rational parametrization of the circle is
\[
 d=\frac{4t}{1+t^2},\qquad h=\frac{2(1-t^2)}{1+t^2}.
\]
It does not by itself supply a non-torsion section on \(E_d\). In fact this generic family has only its rational two-torsion sections. To see this, observe that \(d/(t^3+t)=[2/(1+t^2)]^2\). Its splitting cover is the elliptic curve \(E^+:u^2=t^3+t\). A section of the twist gives a rational map from \(E^+\) to \(E^-:y^2=x^3-x\) which intertwines negation. The map extends to their smooth projective models. At infinity its value is two-torsion; after subtracting that value it is a homomorphism of elliptic curves. A nonconstant homomorphism would be an isogeny.

Both curves have good reduction at 5. The affine fiber sizes at \(x=0,1,2,3,4\) are \((1,0,1,1,0)\) for \(E^+\) and \((1,1,2,2,1)\) for \(E^-\). Including infinity gives 4 and 8 points. Isogenous curves over \(\mathbb Q\) have equal point counts at a prime of common good reduction, so no such isogeny exists. Hence the generic sections are exactly \(O,(0,0),(d,0),(-d,0)\). This conclusion does not exclude specializations or further base changes.

The completed Halbeisen--Hungerbühler polynomial family has
\[
 d(t)=t(t+2)(2t+1)(t^2+t+1)(t^2-1).
\]
Its literal intersection with the circle, without an additional square rescaling of \(d\), is a genus-six curve. Indeed set \(x=2t+1\), \(H=64h\), and \(A=x^7-7x^5-21x^3+27x=64d(t)\). The equation is \(H^2=16384-A^2\). Modulo 3, \(A=x^5(x^2-1)\) and \(A'=x^4(x^2+1)\). At derivative zeros \(A^2\) is 0 or 2, never \(16384\equiv1\). The degree-14 polynomial is squarefree, giving genus six. No classification of its rational points, or of its square-rescaled analogue, is asserted. The old source's integer parameters \(t\ge2\) cannot satisfy \(|d|\le2\).

## Positive rational examples, with no distribution claim

There is an infinite family on a genus-one parameter curve. Put
\[
 d=30v^2,\qquad h=2H,\qquad H^2=1-225v^4.
\]
On the indicated nonzero charts this quartic is birational to \(Y^2=X^3+900X\), by
\[
 X=2(H+1)/v^2,\quad Y=4(H+1)/v^3,
 \qquad v=2X/Y,\quad H=Xv^2/2-1.
\]
The point \((v,H)=(1/5,4/5)\) maps to \((90,900)\). Its double is \((16,136)\); its quadruple has \(X=25921/4624\). The nonintegral multiple proves that the point has infinite order by Nagell--Lutz. Its multiples give infinitely many distinct rational \(d\), after discarding the finite chart exceptions. All these \(d\) belong to the same square class 30.

The curve \(E_d\) has the section \((45v^2,225v^3)\), obtained by scaling \((45,225)\in E_{30}\). The latter doubles to \((169/4,-1547/8)\), again proving infinite order. For example \((d,h)=(6/5,8/5)\) gives \((9/5,9/5)\in E_d\).

For clarity, this rational family also realizes the elementary ratio identities explicitly. With
\[
 r=\frac1{225v^4},\quad c_0=\frac{H}{15v^2},\quad
 a=\frac{5v}{2},\quad t=\frac{25v^2}{4},\quad
 z_0=\frac{13v}{2},\quad z=\frac{13H}{30v},\quad
 s=\frac1{36v^2},
\]
one has \(c_0^2=r-1\), \(z=c_0z_0\), and
\[
 k_0=z^2=\frac{169H^2}{900v^2}
       =(s-s^{-1})-(t-t^{-1}).
\]
These last substitutions were also checked directly by the root agent. They are rational identities, not an acquired modular probability law.

## Primary references and remaining obligations

The twist-as-morphism viewpoint is discussed in Petersen, *The rank of hyperelliptic Jacobians in families of quadratic twists*, §3, DOI [10.5802/jtnb.564](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.564/). The side agent consulted that reference; two root web-tool attempts to open its PDF failed and were not represented as full primary reads. The proof above instead states the particular morphism argument explicitly. The classical pointed-morphism fact is in [MIT 18.782, Lecture 24](https://math.mit.edu/classes/18.782/2023sp/LectureNotes24.pdf); isogeny and good reduction are covered in [MIT 18.783, Lecture 25](https://math.mit.edu/classes/18.783/2019/LectureNotes25.pdf). Nagell--Lutz is the retained classical input stated in [MIT 18.783, Problem Set 3](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_pset03.pdf). The root reopened the [Halbeisen--Hungerbühler primary](https://cs.uwaterloo.ca/journals/JIS/VOL22/Halbeisen/halb4.pdf); its separate specialization hypotheses were not imported into the genus calculation.

No useful incidence lower, uniform saved-root law, source-wide height bound, or expected factoring complexity follows from the positive rational family. In particular, infinitely many rational examples in one twist class do not supply the missing joint matching-and-saved-root probability. No new controller was implemented, and no source or factoring instances were run.

The root also inspected completed `~/morerumor/RATIONAL_CONDUCTOR_CURVES.md` and the coverage/partition/selection portions of `NATIVE_SOURCE_LIFTING.md`. Their finite geometric readout and actual source coverage retain a separately charged energy/coset-selection problem; they do not supply the current arithmetic joint lower. The initial combined tool output for the source and angular-chart reads was truncated; only the specifically visible and subsequently reread portions were used. No whole-repository audit is claimed by this follow-up.

The two bounded agents completed their mathematical checks. No new source task is pending from this note. The previous manuscript and historical artifacts remain unchanged. The quarter-exponent goal is active and unmet; this turn establishes finite algebra, not exponent progress.
