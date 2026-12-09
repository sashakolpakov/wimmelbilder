# Whole residue classes of divisor-weighted modes in a large Gaussian cusp row

Let \(H=3^h\) with \(h\ge1\), \(M=H^2\), and \(q\) even, with \(q/M\) bounded above and below by fixed positive constants. Set \(m=\lceil\log_2 q\rceil\ge12,\ W=8\sqrt m,\ 8m\le V\le16m\). Supply \(V\) rational or use \(2\pi m/\log 2\). Let \(N\) be an integer with \(0<N\le q/(64m)\). Write \(e(v)=\exp(2\pi i v)\), \(G(s)=\exp(-s^2/(2W^2))\), \(t=2\pi V/q\), and \(A(\tau)=\sum_{B\ge1}\sigma_1(B)e(B\tau)\).

At denominator \(M\) the full Gaussian row sums \(G(s)e(-Na/q)A((a+iV)/q)\) over units \(x\bmod M\) and odd \(a\in\mathbb Z\), where \(s=a-qx/M\). Fix a unit residue \(r\bmod H\). Keep all nonconstant terms in the modular expansion at \(x/M\) whose positive index \(B\) satisfies \(B\equiv r\bmod H\). Denote this unnormalized, signed, complex contribution by \(Z(r)\). The coefficient at each retained index is the actual \(\sigma_1(B)\). No factorization of \(B\) or table of the progression is an input. [Gaussian row and modular expansion](gaussian-cusp-rows-with-prime-square-denominators.md#poisson-summation-on-the-odd-numerators)

For example suppose \(q=2M,\ (N,3)=1\). **The whole class \(B\equiv N\bmod H\), which contains the target index \(B=N\), can be evaluated to absolute error \(2^{-b}\) in deterministic bit work polynomial in \(m,b+1\) and the written input lengths.** Still taking \(q=2M\), let \(y\) be any unit modulo \(H\) such that \(r\equiv N y^{-2}\bmod H\), and supply \(d\ge1,\ a_0\in\mathbb Z\) with \(k=dy-a_0H\) small, choosing \(0\le y<H\). The same price is polynomial also in the numerical \(d,|k|+1\). Both root signs have the same cost. A residue with no stationary roots contributes zero. For \(r=[N]_H\) choose \(y=d=1,a_0=0\). These statements concern a mode restriction in a row with \(M\asymp q\). The earlier full-row evaluator with small prime bases requires \(c\le\sqrt{q/m}\). [Earlier full-row range and costs](semiprime-recovery-2026-12-01/full-gaussian-cusp-rows-at-factored-small-base-moduli.md)

## Stationary roots on the progression

For integers \(D,B\) let \({\rm Kl}_M(D,B)=\sum_{x\bmod M}^*e((Dx+B\bar x)/M)\). Splitting \(x=u+Hj\) and summing over \(j\bmod H\) gives
\[
 {\rm Kl}_M(D,B)
 =H\!\!\sum_{\substack{u\bmod H\ {\rm unit}\\Du^2\equiv r\bmod H}}
          e((Du+B\bar u)/M),\qquad B\equiv r\pmod H.
 \tag{1}
\]
Use any unit lift of \(u\) modulo \(M\) and its inverse there. Indeed \(H^2=M\) and the linear term in \(j\) has multiplier \(D-Bu^{-2}\bmod H\). For \(3\nmid D\) simple-root lifting from \(3\) returns zero or two roots in \(O(h)\) modular steps. If \(3\mid D\) and \(r\) is a unit, the sum vanishes. For a root, let \(y\) be an integer representative of its inverse modulo \(H\), and put \(C_u=e((Du+r(\bar u-y))/M)\). Its term in (1) is \(C_u e(yB/M)\). This constant phase retains the lift of the inverse.

Set \(\kappa=q/M,\ z(s)=2\pi i\kappa/[M(s+iV)]\), and let
\[
 T_{J,v}(Z)=\sum_{\substack{B\ge1\\ B\equiv v\bmod J}}\sigma_1(B)e^{-ZB}
                  \quad(\Re Z>0).
\]
For \(dy=a_0H+k\), split \(B\equiv r\bmod H\) into the \(d\) classes \(v_i=[r]_H+iH,\ 0\le i<d,\ J=dH\). The whole heat sum from this root, including the factor \(H\), is exactly
\[
 H C_u \sum_{i=0}^{d-1}e(a_0v_i/(dH))T_{dH,v_i}\bigl(z(s)-2\pi i k/(dM)\bigr).
 \tag{2}
\]
This follows from \(y/M=a_0/(dH)+k/(dM)\). It also works when \(3\mid d\) and when \(v_i\) shares a factor with \(d\). The negative root can use \(-y,-a_0,-k\) with the same \(d\). A supplied upper bound on \(d,|k|\) suffices to find such a description by checking \(d\)'s and taking the nearest integer to \(dy/H\).

## Evaluating the projected heat series

Filtering the defining series by the finite additive characters modulo \(J\), group the characters by their reduced denominator \(c\mid J\). The weight-two transformation gives
\[
 \begin{split}
 J T_{J,v}(Z)
 &=\sum_{c\mid J} c_c(v)
      \left(\frac1{24}-\frac1{2Z}+\frac{\pi^2}{6c^2 Z^2}\right)\\
 &\quad-\frac{4\pi^2}{Z^2}
   \sum_{c\mid J}c^{-2}\sum_{n\ge1}
         \sigma_1(n){\rm Kl}_c(v,n)e^{-4\pi^2n/(c^2 Z)} ,
 \qquad c_c(v)=\sum_{\alpha\bmod c}^* e(v\alpha/c).
 \end{split}
 \tag{3}
\]
The residues \(\alpha/c\) in the filter carry \(e(-v\alpha/c)\); the transformed \(n\)-th coefficient carries \(e(-n\bar\alpha/c)\). Substitution \(\alpha\mapsto-\alpha\) gives the sign convention above. The conductor one uses the trivial finite sums. This argument holds for every positive \(J\) and complex \(\Re Z>0\). It extends the projected positive-time heat identity; absolute convergence holds on both sides at each such \(Z\). [Projected heat identity](positive-anchor-divisor-moments-on-one-progression.md#split-at-a-positive-heat-time) · [Transformation at a rational cusp](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive)

Write \(s=x+i\eta\), \(V'=V+\eta>0\), and \(Z=z(s)-2\pi i k/(dM)\). The smallest dual decay rate, obtained at \(c=dH\), has the exact value
\[
 \frac{4\pi^2}{(dH)^2}\Re(1/Z)
   =\frac{2\pi\kappa V'}{(d\kappa-kx)^2+k^2(V')^2}.
 \tag{4}
\]
Indeed \(Z=2\pi i[d\kappa-k(s+iV)]/[dM(s+iV)]\), and \(\Re Z=2\pi\kappa V'/[M(x^2+V'^2)]\). In particular the inverse of the right side of (4) is
\[
 O\!\left(d^2/m+k^2(m+(T+1)^2/m)\right)
 \quad\text{on }|x|\le T+1,\quad V/2\le V'\le 2V .
 \tag{5}
\]
Once \(T\) is fixed, (3) can be computed to absolute error \(2^{-p}\) on this domain in polynomial work in \(m,T+1,p+1,d,|k|+1\) and the node bit length for rational evaluation nodes (or computable elementary nodes at that price). To see this explicitly, set \(L=1+d^2/m+k^2(m+(T+1)^2/m)\). Use dual indices through \(C L[p+m+\log(2+d+|k|+T+L)+1]\). The elementary bound \(\sum_{n>J_0}n^2e^{-c_0n/L}\ll(1+L)^3e^{-c_0J_0/(2L)}\) pays the tail since \(|{\rm Kl}_c|\le c,\ |1/Z|\le1/\Re Z\ll M((T+1)^2+m^2)/m\). The factors \(H\) and the number of terms in (2) cost \(O(m+\log(2+d))\) guard bits. Constants depend only on the fixed comparison bounds.

A sieve supplies the required dual \(\sigma_1(n)\). Factor the numerical \(d\) by trial division. The number of conductors of \(dH\) is at most \((h+1)\tau(d)\), and all their prime bases are at most \(\max(3,d)\). Complete sums at odd prime powers are given by the stationary lift, including nonunit arguments, with numerical cost polynomial in this prime-base bound. At a dyadic prime power dividing \(dH\) one may simply enumerate its units, since it divides \(d\). Combine local factors by CRT with logarithmic guards for the local moduli, and compute \(c_c(v)\) exactly. For the exponentials use absolute evaluation, reducing the imaginary phase with enough guard bits for its argument and discarding certified exponentially small terms. The reciprocal bound above and the dual cutoff give polynomial input and working bit lengths. No numerical \(H\)-long conductor or progression loop enters (2)–(5). [Local finite sums and CRT precision](semiprime-recovery-2026-12-01/full-gaussian-cusp-rows-at-factored-small-base-moduli.md#complete-kloosterman-values-at-a-known-odd-prime-power)

## A commensurate even modulus and an input-defined class

Take \(q=2M\). Every offset at a unit \(x\bmod M\) is \(s=a-2x\in1+2\mathbb Z\), with precisely the same offset grid at every numerator. The projector contributes \(e(-Ns/q)e(-Nx/M)\); the transformed \(B\)-mode contributes \(e(-B\bar x/M)e^{-z(s)B}\). Summing \(x\) and using simultaneous negation gives
\[
 Z(r)=\frac{q^2}{M^2}\sum_{s\in1+2\mathbb Z}
       \frac{G(s)e(-Ns/q)}{(s+iV)^2}
       \sum_{\substack{B\ge1\\ B\equiv r\bmod H}}
              \sigma_1(B){\rm Kl}_M(N,B)e^{-z(s)B}.
 \tag{6}
\]
Both series converge absolutely in this order and also after taking absolute values in both indices. In fact \(\sum_{B\ge1} B^2 e^{-uB}\ll (1+u^{-1})^3\), and at real \(s\), \(u^{-1}=M(s^2+V^2)/(2\pi\kappa V)\). With \(|{\rm Kl}_M|\le M\), a Gaussian times this polynomial majorant is summable. Truncating to \(|s|\le T=CW\sqrt{b+m+1}\) costs less than \(2^{-b-3}\) using half the Gaussian for the cutoff. Use (2) at each of the \(O(1+T)\) offsets with the precision for the remaining prefactors and summation. With (5) this proves the asserted all-precision source. Multiplying by \(2e^{tN}/q\) has polynomial bit cost under the standing guard.

The whole row in (6) before the mode restriction has genuine arithmetic content on **every** input \(N\) coprime to \(3\). Choose \(h\) so \(M=9^h\) is the smallest such power above \(256N\lceil\log_2(2N)\rceil\), using bounded small inputs separately. Then \(M\asymp N\log N\) and \(64mN\le 2M\) for large \(N\). Summing all unit classes \(r\bmod H\) includes every possible positive mode, by (1) with \(3\nmid N\). Nonunit \(B\) cannot meet its stationary congruence. The elementary modular term also vanishes after summing the numerators on each offset: its multiplier is the Ramanujan value \(c_M(N)=0\).

Alternatively group the full row by a single physical odd address \(a\bmod q\). Its Gaussian multiplier is \(J(a)=\sum_{j\in\mathbb Z,\,3\nmid j}G(a-2j)\). Poisson summation writes this as the difference of the period-two and period-six Gaussian combs. Each has constant term \(\sqrt{2\pi}W/2\) and \(\sqrt{2\pi}W/6\), respectively. Their nonzero frequencies give
\[
 C_0=\sqrt{2\pi}W/3,\qquad
        \sup_a |J(a)/C_0-1|\ll e^{-2\pi^2W^2/36}.
\]
Since \(|A((a+iV)/q)|\ll(1+q/V)^3\), replacing \(J(a)/C_0\) by one after normalization costs \(o(1)\). The resulting odd-grid projection equals \(\sum_{n\equiv N\bmod(q/2),\,n\ge1}(-1)^{(n-N)/(q/2)}\sigma_1(n)e^{-t(n-N)}=\sigma_1(N)+o(1)\), since \(N<q/2\) and \(V\ge8m\). Thus \(2e^{tN}\sum_r Z(r)/(q C_0)\) determines \(\sigma_1(N)\) by rounding for large \(N\). This calculation is the commensurate version of the large prime-power row receiver discussed for coprime moduli. The source in (6) has priced particular whole classes, including \(r=[N]_H\). The signed sum over **all** classes remains to be obtained. [Correlated-mode product and the coprime large-row receiver](semiprime-recovery-2026-12-01/correlated-gaussian-modes-over-divisors.md#a-receiver-for-the-missing-full-mode-aggregate)

## Other even moduli and the number of named classes

For general \(q\asymp M\), Poisson summation in the odd offsets gives the same inner \(B\)-sum as (6) in the \(j\)-th integral, with \(D=N+jq/2,\ v_j=N/q+j/2\). The integral has prefactor \((-1)^j q^2/(2M^2)\), and integrand on the real axis \(G(s)e(-v_js)/(s+iV)^2\) times that inner sum. To justify this, apply odd-grid Poisson summation first to each mode, shift its transform contour by \(-\operatorname{sign}(v_j)i V/2\), then bound the sum of absolute mode integrals on the shifted line. On this line \((\Re z)^{-1}\ll Mm(1+x^2/m^2)\); the summed positive-mode envelope costs \(O((Mm)^3(1+x^2/m^2)^3)\) before the bound \(M\) on its finite sum. The Gaussian and Fourier factors give in addition \(e^{V^2/(8W^2)-\pi V|v_j|}\) times the real Gaussian. This proves absolute convergence and bounds the sum of **all** \(j\ne0\) by
\[
 O\!\left(\operatorname{poly}(m)q^4e^{\,m/2-4\pi m+O(1)}\right)<2^{-10m-3}
\]
for sufficiently large \(m\). In particular, through \(b=10m\), only the central stationary roots and their prices are needed, without a commensurability assumption. For larger \(b\), retain \(|j|\le C(1+b/m)\). Charge (2) separately for the roots and supplied slope descriptions of every retained alias that is nonzero. Bounded small \(m\) can retain these extra aliases at bounded cost for \(b\le10m\).

For each retained integral restrict \(|s|\le CW\sqrt{b+m+\log(2+|j|)}\) with the same real majorant and a guard for the alias count. On real panels of length at most \(1/4\), enlarged disks of fixed radius stay within the strip, giving the same polynomial-in-\(q,T\) bound for the original \(B\)-sum and growth \(e^{O(1+|j|)}\) for the linear Fourier factor. Real-node polynomial interpolation and termwise integration at degree polynomial in the work parameters therefore achieve the required absolute accuracy. Equations (2)–(5) supply the node values. For instance equispaced nodes on a panel of length at most one eighth of its disk radius give a geometric error by the real interpolation remainder, and the Lagrange basis costs only \(O(n)\) guard bits at degree \(n\). This argument allows cancellation among the roots and in the integral.

For fixed unit \(D\) there is a direct inventory for all residues certified by \(1\le d\le D_0<H,\ |dy-a_0H|\le K_0\). For fixed \(d\), let \(g=(d,H)\). The signed remainder \(k\) must be a multiple of \(g\) and cannot be zero for a unit \(y\) since \(d<H\). Each of at most \(2\lfloor K_0/g\rfloor\) possible remainders gives at most \(g\) solutions \(y\bmod H\) by one linear congruence. Keep units and remove duplicates after mapping \(r=D y^{-2}\bmod H\). Thus at most \(2D_0K_0\) classes are named, and the inventory, including their sum at shared absolute precision, is polynomial in \(D_0,K_0,b,m\) for (6). The number of unit classes with a stationary root is \(\varphi(H)/2\). A cardinality comparison alone gives no bound on the signed contribution from the remainder.
