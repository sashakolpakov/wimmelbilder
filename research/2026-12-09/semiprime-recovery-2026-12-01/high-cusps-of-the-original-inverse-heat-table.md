# Contracting the high cusps of the original inverse heat table

Let \(q=2^m\), \(m\ge3\), let \(0<N<q\) be odd, and put \(e_q(v)=\exp(2\pi i v/q)\). The height parameter \(0<\rho\le1\) and threshold \(H>1\) are rational. For odd \(a\bmod q\), write \(\tau_a=(a+i\rho)/q\) and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e^{2\pi i n\tau}=(1-E_2(\tau))/24\). Let \(\mathcal C_{\rho,H}\) contain the odd numerators whose modular orbit has a point of imaginary part at least \(H\). The acquired **restricted original-table scalar** is
\[
 S_{\rho,H}(N)=\sum_{a\in\mathcal C_{\rho,H}}e_q(N\bar a)A(\tau_a), \tag{1}
\]
where inversion is modulo \(q\). Put \(B_\rho=\lceil\log_2(1/\rho)\rceil\). For integer \(b\ge0\) and \(H\ge10(b+m+B_\rho+1)\), (1) is computable to absolute error \(2^{-b}\) in deterministic bit work
\[
 \left(1+\left\lfloor\sqrt{q\rho/H}\right\rfloor\right)
 \operatorname{poly}\bigl(b,m,\operatorname{bits}(\rho),\operatorname{bits}(H)\bigr). \tag{2}
\]
There is no assertion that the complementary numerators are negligible. Thus (2) does not acquire the complete inverse-table coefficient at quarter-exponent cost. Rational height makes all ellipse-boundary comparisons exact. The linear-projector predecessor supplies the modular normalization and rational-panel terminal; the reciprocal projector needs the parity and reversed summation below. [High cusps at height \(1/q\)](../high-cusp-portion-of-a-critical-divisor-heat-reading.md)

## Ellipse, uniqueness, and the direct zero branch

For a reduced cusp \(h/c\), \(c>0\), set \(k=ca-qh\). Its transformed height is
\[
 \frac{q\rho}{k^2+\rho^2c^2},\qquad
 k^2+\rho^2c^2\le q\rho/H.                                    \tag{3}
\]
Write \(K=\sqrt{q\rho/H}\), \(C=\sqrt{q/(\rho H)}\). A bottom row with \(c=0\) preserves \(\rho/q<H\). Two qualifying pairs for the same numerator satisfy \(q\mid c'k-ck'\). The determinant bound on \((k,\rho c)\), \((k',\rho c')\) gives \(|c'k-ck'|\le q/H<q\). Thus the cusps agree, and primitivity with positive denominator makes the pairs identical, including at equality in (3).

If \(K<1\), only \(k=0\) is possible. Since \(a\) is a unit, primitivity then forces \((c,h)=(q,a)\). This cusp qualifies exactly when \(q\rho H\le1\), in which case all odd numerators are selected; otherwise the set is empty. In the former case the elementary modular term is independent of \(a\), so its inverse-character sum is \(c_q(N)=0\). The full raw remainder is at most \(q\rho^{-2}e^{-2\pi H}<2^{-b-4}\), as justified below. Therefore return zero in both branches, with the stated accuracy.

If \(K\ge1\), then \(q\rho H\ge H^2>1\), hence \(C<q\), and \(k=0\) cannot occur. All following sums are in this branch. The weight-two transformation gives
\[
 B_c(k)=\frac1{24}-\frac{q^2}{24(k+i\rho c)^2}
                      -\frac{icq}{4\pi(k+i\rho c)}.             \tag{4}
\]
The error per selected numerator is at most \(2q^2e^{-2\pi H}\): indeed \(|k|\ge1\) and \(\sum_{n\ge1}\sigma_1(n)e^{-2\pi nH}\le2e^{-2\pi H}\). At most \(q/2\) numerators are selected, so the raw total error is at most \(q^3e^{-2\pi H}<2^{-b-4}\). For the preceding \(k=0\) branch, replace \(q^2/|k+i\rho c|^2\) by \(\rho^{-2}\), giving its claimed bound. Cancellation below concerns (4); this error bound controls the full transformed \(E_2\) remainder without assuming it cancels. [Weight-two transformation](../simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Zagier, printed p.736](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

## Primitive even denominators do not all cancel

Write \(c=2^v c_0\), with \(c_0\) odd and \(0\le v<m\). For odd \(a\), (3) has \(k=2^v k_0\) with \(k_0\) odd. Primitivity requires \(\gcd(c_0,k_0)=1\), and for \(v>0\) also requires \(h\) odd. For \(v=0\), the one numerator is \(a\equiv\bar c k\pmod q\), with weight \(e_q(Nc\bar k)\).

For \(v\ge1\), the primitive lifts at fixed \(c,k\) form one odd residue class modulo \(q/2^{v-1}\), containing \(2^{v-1}\) numerators. To see this directly, the equation \(c_0a-2^{m-v}h=k_0\) and oddness of \(h\) specify \(a\) modulo \(2^{m-v+1}\); coprimality of \(h,c_0\) is equivalent to that of \(k_0,c_0\). Inversion sends this class to one inverse class of the same size. Its \(e_q(N\bar a)\) sum is zero for \(v\ge2\), since \(N\) is odd. Primitive \(h\)-parity is essential: there are half as many primitive lifts as unrestricted lifts.

For \(v=1\), the surviving numerator is \(a\equiv\bar c_0(k_0+q/2)\pmod q\). Since \((k_0+q/2)^{-1}\equiv\bar k_0+q/2\pmod q\), its weight is **minus** \(e_q(Nc_0\bar k_0)\). The ellipse now has threshold \(4H\), and
\[
 B_{2c_0}(2k_0)=\frac1{24}-\frac{q^2}{96(k_0+i\rho c_0)^2}
                         -\frac{ic_0q}{4\pi(k_0+i\rho c_0)}.    \tag{5}
\]
For \(\lambda\in\{1,1/4\}\), define
\[
 \Phi_{H}^{(\lambda)}=
 \sum_{\substack{c>0\ {\rm odd},\ k\ne0\ {\rm odd}\\
                  \gcd(c,k)=1,\ k^2+\rho^2c^2\le q\rho/H}}
 e_q(Nc\bar k)
 \left[\frac1{24}-\frac{\lambda q^2}{24(k+i\rho c)^2}
                  -\frac{icq}{4\pi(k+i\rho c)}\right].          \tag{6}
\]
The exact elementary part of (1) is
\[
 \Phi_H^{(1)}-\Phi_{4H}^{(1/4)}.                               \tag{7}
\]
All denominator valuations \(v\ge2\) were removed algebraically. Terms at \(k\) and \(-k\) are conjugates, so (6) and (1) are real. Formula (7) remains valid if the second ellipse is empty.

## Sum the cusp denominator first

Fix an odd \(0<k\le\lfloor K\rfloor\). In (6) the phase \(e_q(N\bar k c)\) is **linear in \(c\)**. Its positive range ends at the exactly computable integer
\[
 C_{H,k}=\left\lfloor\rho^{-1}\sqrt{q\rho/H-k^2}\right\rfloor.  \tag{8}
\]
Enforce \(\gcd(c,k)=1\) by \(\sum_{d\mid\gcd(c,k)}\mu(d)\). For each odd \(d\mid k\), put \(c=dj\) with \(j\) odd and \(1\le j\le C_{H,k}/d\). The remaining problem is one rational function times one linear character on an arithmetic progression. The modulus is still \(q\); no complete-character or unpriced incomplete-reciprocal sum is being assumed.

The pole in the complex \(c\)-plane is \(ik/\rho\). Partition \([0,C_{H,k}]\) into a central interval of length at most \(k/\rho\) and dyadic intervals thereafter, then split each into sixteen panels. At real midpoint \(c_0\), a disk of radius \(\max(k/\rho,c_0)/2\) remains a positive fixed fraction of that distance from the pole; the real half-panel has at most half this radius. On these disks the bracket in (6) has modulus at most \(C_0(1+q^2+q/\rho)\), for an absolute constant \(C_0\). Taylor degree \(O(b+m+B_\rho)\), with sufficiently large constants, therefore gives pointwise error \(2^{-b}q^{-O(1)}\), also after the rational progression substitution. Panel endpoints and disk centers are rational, and their bit lengths are polynomial in the stated inputs.

Sieve all divisors and Möbius values through \(\lfloor K\rfloor\). Their total appearances are \(O(K(1+\log(2K)))\). Before Möbius cancellation, the number of sites counted with multiplicity is at most
\(C\sum_{k\le K}\tau(k)=O(CK(1+\log(2K)))=O(q(1+\log(2q)))\).
Thus polynomial guard precision pays every signed term. Polynomial times linear-character interval sums are computed by binary interval concatenation and binomial shifts, as in the linked predecessor; their bit cost is polynomial in the polynomial degree, endpoint bit lengths, and requested absolute accuracy. In particular, this terminal does not scan the numerical interval length. Approximate \(\pi\) and the explicit roots of unity to the same guarded precision. Sum both ellipses, use conjugacy for negative \(k\), and allocate the remaining error below \(2^{-b-2}\). Together with the modular error this proves (2).

## Rational critical height and the same-mask conjugacy

For the critical coefficient receiver, take \(N\ge3\) odd, \(L=\lceil\log_2(2N)\rceil\), \(m=L+\lceil\log_2(L+1)\rceil+9\), and \(q=2^m\), as in the linked receiver. Choose the rational height
\[
 \rho=\frac1{16m},\qquad u=\frac{2\pi\rho}{q},\qquad
 t=\frac{2\pi}{q\rho}=\frac{32\pi m}{q}.                     \tag{9}
\]
The complete scalar is \(S_\rho(N)=\sum_{n\ge1}\sigma_1(n)\mathrm{Kl}_q(N,n)e^{-un}\), equal to the complete version of (1). The same exact modular projection as in the receiver yields
\[
 -\frac{e^{tN}}{128qm^2}S_\rho(N)
 =\sum_{j\ge0}(-1)^j\sigma_1(N+jq/2)e^{-tjq/2}.               \tag{10}
\]
Here \(q/N\ge1024(L+1)\ge128m\), so \(tN\le\pi/4<1\). The alias ratio is \(e^{-16\pi m}=q^{-16\pi/\log2}\), giving alias error below \(1/16\) by \(\sigma_1(n)\le n^2\). Raw error \(qm^2\) contributes less than \(e/128<1/32\) in (10). The multiplier has a polynomial-bit accuracy invoice exactly as in the receiver. Thus the rational choice preserves the single-scalar receiver, without asserting that (2) supplies its complete scalar. At the precision threshold \(H=\Theta(b+m+\log m)\), its acquired high-cusp portion costs
\[
 \left(1+\sqrt{\frac{q}{16mH}}\right)\operatorname{poly}(b,m). \tag{11}
\]
For bounded \(b\) this is still a numerical square-root-scale inventory, up to powers of \(m\). [Single Kloosterman coefficient receiver](../a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md)

The companion's conjugacy observation gives an exact check on the mask and elementary terms. Choose \(a'\equiv-\bar a\pmod q\) and an integer \(b'\) with \(aa'+qb'=-1\). The matrix with rows \((a',b')\), \((q,-a)\) sends \(\tau_a\) to \(\tau'_{a'}=(a'+i/\rho)/q\). Modular-height membership is unchanged, and direct transformation gives
\[
 A(\tau_a)=\left[\frac{1+\rho^{-2}}{24}-\frac{q}{4\pi\rho}\right]
                  -\rho^{-2}A(\tau'_{a'}).                  \tag{12}
\]
The restricted scalar therefore equals the bracket in (12) times \(\sum_{a'\in\mathcal C_{1/\rho,H}}e_q(-Na')\), minus \(\rho^{-2}\) times the corresponding restricted linear-projector heat sum. **The constant term retains the same mask.** Its unrestricted Ramanujan cancellation does not justify discarding the masked sum. Here \(\mathcal C_{1/\rho,H}\) denotes the same modular-height definition at the new height; no \(\rho\le1\) contractor is invoked at \(1/\rho\). At the level of cusp pairs the conjugacy sends \((c,k)\) to \((-k,c)\), with a common sign changed when necessary to make the new denominator positive; the ellipse height is preserved. The original-table proof above directly pays that mask and primitive parity.

Neither the complete Ramanujan series for \(\sigma_1(N)/N\) nor evaluation of individual \(E_2\) points acquires the missing complementary inverse-table sum. The remaining operation is a signed contraction on those omitted numerators, or an alternative complete-table contraction with its own accuracy and inventory proof. No bound on arbitrary algorithms or on other representations is asserted here.
