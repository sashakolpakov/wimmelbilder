# Large maximal anti-invariant class images in the prime-constant native family

This note gives an explicit lower bound for the image of \(1-\iota\) on the **maximal-order** class group of the native field, for squarefree semiprime inputs. It uses the published prime-constant parameter source and its already written full-rank units; it does not require computing a maximal order or a full unit group. The relative-discriminant and ramification calculation was checked jointly with the companion native-order audit. The result concerns the unmultiplied image. It gives no lower bound for the residual image after a chosen smooth multiplier, and no lower bound for all possible factoring algorithms.

## 1. Field, public data, and statement

Use [Prime constant terms and the quadratic step in native order normalization](prime-constant-terms-and-native-quadratic-order-normalization.md), with
\[
 N=pq,\qquad p\ne q\text{ odd primes},\qquad p,q>2h,
 \qquad h\ge7\text{ odd},\qquad N>(16h)^{1600h}.                 \tag{1}
\]
The factors \(p,q\) are hypotheses, not supplied algorithmic data. Let \(b_i=2i-1\), \(B=\prod_{i=1}^{h-1}b_i\). The published construction acquires an irreducible parameter \(k>0\), \(k\equiv3\pmod4\), and a known odd prime \(P\nmid NB\), with
\[
 \Phi_k(y)=1+N(y+k)\prod_{i=1}^{h-1}(y-b_i^2),\qquad
 A=\Phi_k(0)=1+NB^2k=2^\nu P,
 \quad \nu=\begin{cases}2,&N\equiv1\pmod4,\\1,&N\equiv3\pmod4.
 \end{cases}                                                   \tag{2}
\]
Its register and prime supplier give \(\log P+\log(2k)=O(L+h\log h+\log\varpi)\), where \(L=\log(2N)\) and the acquired register prime satisfies \(\log\varpi=O(h\log h+\log L)\). Thus these parameter lengths are \(O(L)\) at the native degree. This note imports the published source's explicitly stated prime-supplier input; it makes no new assertion about that analytic supplier.

For a root \(y\), put \(F=\mathbb Q(y)\), \(z^2=y\), \(K=F(z)\), and \(\iota(z)=-z\). Their degrees and signatures are
\[
 [F:\mathbb Q]=h,\quad F\text{ totally real},\qquad
 [K:\mathbb Q]=2h,\quad (r_1(K),r_2(K))=(2h-2,1).              \tag{3}
\]
Write \(D_F,D_K\) for their positive absolute field discriminants, \(h_F,h_K\) for their ordinary class numbers, and \(\kappa_F,\kappa_K\) for their Dedekind-zeta residues. Define
\[
 \mathcal R^-_1=
 \left|\operatorname{im}\bigl(1-\iota:
             \operatorname{Cl}(O_K)\longrightarrow\operatorname{Cl}(O_K)\bigr)\right|.
                                                                    \tag{4}
\]
No class group in (4) is presumed computed.

The written monic equation for \(U=(z+1)/(z-1)\) is
\[
 \mu(T)=(T-1)^{2h}\Phi_k\!\left(\frac{(T+1)^2}{(T-1)^2}\right),
 \qquad \Delta_0=|\operatorname{disc}\mu|.                       \tag{5}
\]
Let \(R_0\) be the regulator of the published \(r=2h-2\) independent units, together with torsion \(\{\pm1\}\), using weight two at a complex place. Supply an integer \(H\ge1\) bounding the absolute values of all their conjugate logarithms, and set
\[
 \mathcal R_0=(2Hr)^r,\qquad
 \mathcal U_0=
       \left(\frac{e\log\Delta_0}{2(h-1)}\right)^{h-1}.          \tag{6}
\]
These are public bounds: \(R_K\le R_0\le\mathcal R_0\). One explicit choice of \(H\), with polynomial numerical size, is given below.

**Theorem.** Under (1)–(6),
\[
 \boxed{\displaystyle
 \mathcal R^-_1>
 \frac{N^{h/2}\sqrt P}
 {865\pi\,2^{2h+2}(2h)!\,(\log\Delta_0)\,
                       \mathcal R_0\mathcal U_0}.}             \tag{7}
\]
Also
\[
 h_K>
 \frac{N^{h-1/2}\sqrt P}
 {173\pi\,2^{2h-2}(2h)!\,(\log\Delta_0)\,\mathcal R_0}.        \tag{8}
\]
For \(h=O((L/\log L)^{1/4})\), put \(Q=L^{1/4}(\log L)^{3/4}\). With the native parameter and unit bounds, (7)–(8) imply
\[
       \mathcal R^-_1\ge N^{h/2}\sqrt P\,\exp(-O(Q)),\qquad
       h_K\ge N^{h-1/2}\sqrt P\,\exp(-O(Q)).                   \tag{9}
\]
All constants in the explicit inequalities are independent of the unknown factors.

## 2. Relative discriminant and the number of ramified places

The published integral tower uses
\[
 W=\frac1{z-1},\qquad X=\frac1{y-1},\qquad
 W^2-2XW-X=0,
 \qquad \mathrm N_F\bigl(X(X+1)\bigr)=-N2^\nu P.              \tag{10}
\]
Here \(X\) is integral with monic equation
\[
 f_k(T)=T^h+N((k+1)T+1)
                  \prod_{i=2}^{h-1}(1+(1-b_i^2)T).            \tag{11}
\]
Put \(r_X=X(X+1)\); the quadratic equation after translating \(W\) is \(Y^2=r_X\). At an odd rational prime \(\ell\), integrality and (10) give
\[
 \sum_{\mathfrak p\mid\ell} f_{\mathfrak p}
                       v_{\mathfrak p}(r_X)=v_\ell(NP).       \tag{12}
\]
Since \(N\) is squarefree and \(P\nmid N\), the right side is zero or one. Value zero gives a finite étale quadratic algebra over the base DVR. Value one gives a quadratic Eisenstein extension, whose basis \(1,Y\) is maximal. Its relative discriminant has valuation one because \(\ell\ne2\). Thus exactly one residue-degree-one base prime ramifies above each rational prime dividing \(NP\), and no other odd prime ramifies. This does not assume an already normalized base order.

At two, the maximal relative discriminant divides the discriminant of the relative order \(O_F[W]\), namely \(4r_X\). Taking norms in (10) proves
\[
 \Delta_{\rm rel}:=\mathrm N_{F/\mathbb Q}\mathfrak D_{K/F}
                 =2^aNP,\qquad 0\le a\le2h+\nu,\qquad
 D_K=D_F^2\Delta_{\rm rel}.                                   \tag{13}
\]
There are at most \(h\) dyadic base primes. By (3) exactly one real place becomes complex. If \(\tau\) counts all ramified base places, finite and infinite, then
\[
                 \tau\le h+\omega(N)+2=h+4.                  \tag{14}
\]

For every \(p\mid N\), (11) is Eisenstein at \(p\). It gives a totally ramified degree-\(h\) local extension, and \(p>2h\) makes it tame. Hence \(v_p(D_F)=h-1\), so
\[
           D_F\ge N^{h-1},\qquad D_K\ge N^{2h-1}P.             \tag{15}
\]
This uses field discriminants, not discriminants of an unnormalized order.

## 3. Ordinary ambiguous classes and analytic bounds

The field \(K\) has no quadratic subfield. Indeed, a quadratic \(M\subset K\) cannot lie in the odd-degree field \(F\), so \(K=FM\). A real \(M\) would make \(K\) totally real; an imaginary \(M\) would make it totally imaginary. Both contradict (3).

The ordinary form of [Chevalley's ambiguous class formula, as derived in Yu, Theorem 1.1 and its ordinary specialization](https://arxiv.org/pdf/1412.1458#page=2), is
\[
 |\operatorname{Cl}(O_K)^\iota|
   =\frac{h_F2^{\tau-1}}
    {[O_F^\times:O_F^\times\cap\mathrm N_{K/F}(K^\times)]}
   \le h_F2^{\tau-1}.                                        \tag{16}
\]
Here the infinite ramification is included in \(\tau\). In particular
\[
               \mathcal R^-_1\ge\frac{h_K}{h_F2^{\tau-1}}.     \tag{17}
\]

The following three bounds are sufficient. The no-quadratic-subfield form of Stark's estimate, with the constants spelled out in [Garcia–Lee, Section 3, printed pages 16–17](https://arxiv.org/pdf/2007.10313#page=16), gives
\[
                  \kappa_K>\frac1{173(2h)!\log D_K}.           \tag{18}
\]
Specifically their admissible \(c_4<43.2\) and \(\alpha(2h)\le4(2h)!\) suffice. This uses neither their tentative value of \(c_8\) nor the general-field constant depending on it. [Louboutin, Theorem 1(1), printed page 1195](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0008414X00028418#page=2), gives the unconditional bound
\[
 \kappa_F\le\left(\frac{e\log D_F}{2(h-1)}\right)^{h-1}
                    \le\mathcal U_0.                         \tag{19}
\]
Finally [Friedman, printed page 600](https://gdz.sub.uni-goettingen.de/fulltext/PPN356556735_0098/00000606?_format=xml), gives \(R_F/w_F>1/10\), apart from two totally complex exceptions. Since \(F\) is totally real and \(w_F=2\),
\[
                           R_F>1/5.                          \tag{20}
\]

Both fields have only the two roots of unity \(\pm1\). The two analytic class-number formulas, with (3), therefore yield the exact ratio
\[
 \frac{h_K}{h_F}
   =\sqrt{D_F\Delta_{\rm rel}}\,
       \frac{\kappa_K}{\kappa_F}\frac{R_F}{R_K}
                              \frac{2^{1-h}}{\pi}.            \tag{21}
\]
Substitute (18)–(20), \(R_K\le\mathcal R_0\), and \(D_K\le\Delta_0\) into (17)–(21). This gives
\[
 \mathcal R^-_1>
 \frac{\sqrt{D_F\Delta_{\rm rel}}}
 {865\pi\,2^{h+\tau-2}(2h)!\,(\log\Delta_0)\,
                       \mathcal R_0\mathcal U_0}.             \tag{22}
\]
Equations (13)–(15) and \(h+\tau-2\le2h+2\) prove (7). The single class-number formula
\[
 h_K=\frac{\kappa_K\sqrt{D_K}}{2^{2h-2}\pi R_K}
\]
with (15) and (18) proves (8).

## 4. The public bounds have the native bit cost

The written units are
\[
 A_b=\frac{(1-b)U+1+b}{2}
 \quad\bigl(b\in\{\pm b_i:1\le i<h\}\setminus\{1\}\bigr),
 \qquad
 C_k=\frac{(1+k)U^2+(2-2k)U+1+k}{4}.                          \tag{23}
\]
Their independence and absolute norm one are established in the published native source. To make (6) entirely public, set
\[
 R=1+\|\mu\|_\infty,\qquad
 C=2h(k+1)(R+1)^2,\qquad
 H=2h\,\lceil\log_2 C\rceil.                                 \tag{24}
\]
Every conjugate of (23) has absolute value at most \(C\). Since the product of its \(2h\) conjugates has absolute value one, each conjugate has absolute value at least \(C^{-(2h-1)}\). Thus (24) bounds every absolute logarithm. Hadamard, with complex weight two, gives \(R_0\le(2H\sqrt r)^r\le\mathcal R_0\).

The source bounds the coefficient bit length of \(\mu\) by \(O(L+\log(2k)+h\log h)\). A resultant/Hadamard bound consequently gives
\[
 \log\Delta_0=O\bigl(h(L+\log(2k)+h\log h)\bigr),\qquad
 H=O\bigl(h(L+\log(2k)+h\log h)\bigr).                        \tag{25}
\]
The discriminant is a polynomial-bit determinant; no factorization of it is used. For native \(h\) and \(\log(2k)=O(L)\),
\[
 \log\mathcal R_0=O(h\log L),\quad
 \log\mathcal U_0=O(h\log L),\quad
 \log((2h)!)=O(h\log h).
\]
All denominators in (7)–(8) are therefore \(\exp(O(Q))\), proving (9). The theorem does not require evaluating \(D_F,D_K,h_F,h_K\), or either maximal order.

## 5. Exact scope for relation acquisition

The maximal-order image in (4) is already large. Thus replacing an equation order by a maximal order, by itself, does not give a quarter-sized image-cardinality parameter for the multiplier-\(1\) anti-profile filter, nor for a birthday bound proportional to its square root. This statement concerns those displayed cardinality invoices; it is not an algorithmic lower bound.

For a chosen positive integer \(F_0\), the relevant residual image can instead be \(\operatorname{im}(F_0(1-\iota))\). Nothing above bounds that image from below, bounds the exponent or the rough part of the original image, or excludes a large smooth subgroup. It also supplies no principal period, full-rank relation lattice, or useful marked-unit incidence. Those acquisition questions remain distinct.

For general squarefree \(N\), the same proof keeps \(2^{2h+\omega(N)}\) in the denominator of (7), before any additional input-size estimate. It must not be absorbed into \(\exp(O(Q))\) without a hypothesis controlling \(\omega(N)\). For repeated prime factors, the relative-discriminant identity (13) need not hold, and no such extension is claimed here.
