# Stationary tempering on symmetric Fejér factor arcs

Let \(m=pq\), let \(b=mr\), and suppose \(p,q,r>3\) are distinct primes. Assume \(H\ge b^2\). Choose \(a\) uniformly among units modulo \(b\). Given \(a\), choose \(\alpha=a/b+\beta\) by any rule satisfying \(Hb|\beta|\le1/4\). This includes sampling eligible ternary grid points on this arc. At a positive integer height \(h\le H\), set
\[
 w_h(x,y)=\frac{K_h(xy\alpha)}{x^2y^2},\qquad
 K_h(t)=\frac1h\left|\sum_{j=0}^{h-1}e^{2\pi ijt}\right|^2,
 \qquad \pi_h=w_h/Z_h .
\]
The operands are positive integers prime to three, and \(Z_h\) is the total mass. An operand is split if its gcd with \(m\) is \(p\) or \(q\). Write \(C\) for pairs with exactly one split operand. The crossing criterion and individual conditional samplers come from the [single-height joint law](conditional-sampling-on-symmetric-fejer-factor-arcs.md).

List \(J\) heights coprime to \(b\), and fix positive weights \(\omega_h\) of sum one independently of \(a,\beta\). For each realized angle the stationary law is \(\Pi=\sum_h\omega_h\delta_h\pi_h\). Allow any time-dependent transition kernels preserving this law that leave both operands fixed or change at most one. These include one-coordinate Gibbs draws and valid stationary temperature moves. A state-dependent choice of updates must itself preserve the law. The bounds also allow exact access to the normalizers needed by a temperature move.

Let \(\mu_0\le D\Pi\) pointwise for a uniform \(D\), and let \(I_0\) be the probability of an initial split operand. Put \(L_b=\log(2b)\), \(B_1=p^{-1}+q^{-1}\), \(B_2=p^{-2}+q^{-2}\). Averaged over the numerator, the detuning rule and the transitions, the probability of seeing any split by step \(T\) is at most
\[
 I_0+O\!\left(\min\left\{
 DT L_b^{5/2} B_1,\ 
 \big[J+\sqrt{DT}\,(\textstyle\sum_h\sqrt{\omega_h})L_b^{5/2}\big]B_1
       +DT L_b B_2\right\}\right). \tag{1}
\]
Both implicit constants are absolute. At the cold planted start \((H,1,b)\) one can take \(I_0=0\), \(D=O(1/\omega_H)\) when \(H\) is listed. At the hot start with height one and operands drawn jointly from \(\pi_1\), take \(D=1/\omega_1\) and \(I_0\le2B_2\). The deterministic hot start \((1,1,1)\) has \(I_0=0\), \(D=O(1/\omega_1)\). For a uniform mixture, the second expression in (1) is \(O(J(1+\sqrt{T}L_b^{5/2})B_1+JT L_b B_2)\) at each of these starts.

## Crossing mass at one height

Two positive witnesses give \(Z_h\ge c h/b^2\) and \(Z_h\ge4\|h\alpha\|^2/h\), where \(\|\cdot\|\) denotes distance to the nearest integer. The first uses \((1,b)\) and \(|h b\beta|\le1/4\). The second uses \((1,1)\) and the sine formula for \(K_h\).

Suppose \(p\mid y\), \(q\nmid y\), and \(x\) is unsplit. First take \((x,m)=1\) and put \(y=py'\), \(n=xy'\), \(s=b/p=qr\). Then \(s\nmid n\). For \(n\le b^2\), the phase \(np\alpha\) differs from \(na/s\) by at most \(1/(4s)\). Its distance to the integers is at least three quarters of \(\|na/s\|\). Define
\[
 U_c(v)=\sum_{c\nmid n,\ n\ge1}
            \frac{\tau(n)}{n^2\|vn/c\|^2},\qquad (v,c)=1 .
\]
The small products have raw mass at most \(C_1 U_s(a)/(p^2 h)\). For the rest, \(K_h\le h\) bounds their raw mass by \(O(h L_b/(p^2 b^2))\). Here and below \(\sum_{n>X}\tau(n)n^{-2}\ll(1+\log(2X))/X\) follows by partial summation of \(\sum_{n\le z}\tau(n)\le z(1+\log z)\).

Next take \(m\mid x\), write \(x=mx'\), \(y=py'\), and group by \(n=x'y'\). The new angle is \(mp\alpha=pa/r+mp\beta\). For \(r\nmid n\le b^2/p\), the phase displacement is at most \(1/(4r)\). Thus these terms contribute at most \(C_1 U_r(pa)/(m^2p^2 h)\). The other terms have raw mass at most
\[
 O\!\left(\frac{h}{m^2p^2}\left[r^{-2}+p L_b/b^2\right]\right).
\]
For the multiples of \(r\) this uses \(\tau(rj)\le2\tau(j)\). Divide the high-product and multiple-of-\(r\) errors by the first lower bound for \(Z_h\), and the low-product masses by the second lower bound. Write \(S_p=U_s(a)+U_r(pa)\). The stationary probability of these two cases is at most
\[
     C_2 L_b/p^2+
         \min\!\left(1,\frac{C_2 S_p}{p^2\|h\alpha\|^2}\right). \tag{2}
\]
The low-product contribution on its own is bounded both by one and by the quotient inside the minimum. Swapping \(p,q\) and the operands accounts for \(C\).

Conditioning on \(a\bmod s\) fixes \(S_p\). The \(p-1\) allowed CRT lifts of \(a\) give, under \(ha/b\bmod1\), a shifted \(p\)-grid with one point removed, since \(p\nmid h\). Also \(|h\beta|\le1/(4b)\) for every realized lift, even for a detuning chosen after seeing \(a\). Hence for any \(x>0\), the conditional probability of \(\|h\alpha\|\le x\) is \(O(x+1/p)\). Integrating this inequality at thresholds \(z/\sqrt t\), \(0<t<1\), gives
\[
   \mathbb E\big[\min(1,z^2/\|h\alpha\|^2)\mid a\bmod s\big]
        \ll z+1/p                                                   \tag{3}
\]
for any fixed \(z\ge0\). In fact \(\|h\alpha\|\ge3/(4b)\), since \((h,b)=1\).

For uniform \(v\) among the units of \(c\), with \(c=s\) or \(r\), one has \(\mathbb E\sqrt{U_c(v)}\ll\log^{5/2}(2c)\). Indeed for \(c\nmid n\) put \(c'=c/(n,c)>1\). The reduced \(vn/(n,c)\bmod c'\) is uniform among its units, and \(c'/\varphi(c')\le2\) since \(c'\) has at most two prime factors exceeding three. The first and second inverse-distance moments are \(O(\log(2c))\) and \(O(c)\), by comparison to all nonzero \(c'\)-grid sites. For \(n\le c\), bound the square root of the sum by the sum of square roots and use \(\sum_{n\le c}\sqrt{\tau(n)}/n\ll\log^{3/2}(2c)\) by Cauchy–Schwarz and \(\sum_{n\le c}\tau(n)/n\le(1+\log c)^2\). For \(n>c\), Jensen and the second moment give \(O(\sqrt{\log(2c)})\). This proves the claim and \(\mathbb E\sqrt{S_p}\ll L_b^{5/2}\). Equations (2) and (3) now give \(\mathbb E\pi_h(C)\ll L_b^{5/2}B_1\) uniformly at every listed height.

## Stationary trajectories and initialization

Condition on the realized angle throughout the trajectory. Invariance carries the initial domination \(\mu_0\le D\Pi\) to each subsequent marginal. At the first split after an unsplit start, the unchanged operand is unsplit, so the new pair belongs to \(C\). A union bound gives the initial error plus \(\min(1,DT\sum_h\omega_h\pi_h(C))\). Averaging gives the first bound in (1). For the second, put \(A_h=DT\omega_h\), bound the minimum by \(\sum_h\min(1,A_h\pi_h(C))\), and apply (2) to its components. The high-product errors cost \(O(\sum_h A_h L_b B_2)\). For each low component in (3) use \(z=\sqrt{C_2 A_h S_p}/p\), then sum over the heights. This takes the numerator average only after accounting for the entire path.

For the cold start, \(w_H(1,b)\ge4H/(\pi^2 b^2)\). To bound \(Z_H\) from above, the products divisible by \(b\) contribute at most \(8 H b^{-2}\sum_{n\ge1}\tau(n)n^{-2}\), since \(\tau(b)=8\). Nonmultiples \(n\le H\) contribute \(O(b^2/H)\), by \(n|\beta|\le1/(4b)\). On every block of \(b\) consecutive integers above \(H\), the phases \(n\alpha\) have pairwise circular separation at least \(1/b-b|\beta|\ge3/(4b)\). Consequently the block sum of \(K_H\) is \(O(H+b^2/H)=O(H)\), bounding its largest term by \(H\) and the others by the inverse-square distance estimate. With \(\tau(n)\le2\sqrt n\), the entire tail costs \(O(H[H^{-3/2}+1/(b\sqrt H)])=O(H/b^2)\). Thus \(\pi_H(1,b)\gg1\). At height one the operands are independent with marginal proportional to \(x^{-2}\) on ternary units. The probability that either operand is divisible by \(p\) or \(q\) is at most \(2B_2\), and the mass at \((1,1)\) is an absolute constant. These facts prove the initial bounds.

For preassigned changing stages with mixtures \(\Pi_i=\sum_h\omega_{i,h}\delta_h\pi_h\), one may pay the domination changes explicitly. Start with \(\mu_0\le D_0\Pi_0\), take each transition \(i\) to preserve \(\Pi_i\), and require the support of \(\omega_{i-1}\) to be contained in that of \(\omega_i\). Then \(D_i=D_{i-1}\max_{h:\omega_{i-1,h}>0}(\omega_{i-1,h}/\omega_{i,h})\) gives \(\mu_i\le D_i\Pi_i\). In the two bounds above use \(A_h=\sum_{i=1}^T D_i\omega_{i,h}\), replacing \(DT\) by \(\sum_h A_h\) and \(\sqrt{DT}\sum_h\sqrt{\omega_h}\) by \(\sum_h\sqrt{A_h}\). Count the union of occupied heights for \(J\). This prices the change even when the product of ratios is large. A resampling or adaptive schedule without the stated domination needs its own analysis.

There is also an exact accounting for nested rejection without operand mutations. If \(g\mid h\), grouping the length-\(h\) exponential sum into blocks shows \(K_h/h\le K_g/g\). Reject from \(\pi_g\) using their ratio, accepting with probability \((Z_h/h)/(Z_g/g)\) to obtain \(\pi_h\). The product of acceptance probabilities along a divisibility ladder from one to \(H\) is \(\Theta(b^{-2})\). More generally \((1,b)\) has cold probability bounded below and hot probability \(\Theta(b^{-2})\). An algorithm that must output one of its independent hot pairs thus requires \(\Omega(b^2)\) expected proposals to sample the cold law even at a sufficiently small fixed total variation error. For adaptive stopping this follows by summing the probabilities of drawing \((1,b)\) before stopping, bounded by its hot probability times the expected draw count. This last cost concerns selection from hot pairs. It does not enter the first-split estimate for stationary tempering.
