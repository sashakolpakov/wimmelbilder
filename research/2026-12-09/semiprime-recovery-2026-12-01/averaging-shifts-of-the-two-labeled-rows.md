# Averaging shifts of the two labeled rows

Write \(P(a,\lambda)=A_\lambda(a)\overline{B_\lambda(a)}\) for the two real crossed rows with the wide smoothed window, \(X=\lceil\sqrt N\rceil\) and \(3<p<q<2p\). The output address \(a\) is on the \(U\)-cycle. Its two nuisance labels are \(\lambda=(c\bmod C,t\bmod T)\), at powers of 3 and 2 of size \(\asymp X\). Their uniform law \(\mu\) gives \(\mathbb E_\mu P=4\cos(2\pi a(p+q)/U)\). The issue is the gain with which this cosine can be retained in a bounded reading. [Rows, smoothing and the one-label law](two-labeled-thresholds-for-the-factor-sum.md)

Allow \(m\) distinct shifts \(\eta_j\) and complex weights \(d_j\) with \(\sum_jd_j=1\), selected using \(N\) and kept fixed across addresses and base labels. At one draw the combined row is \(Y(a,\lambda)=\sum_jd_j P(a,\lambda+\eta_j)\). This includes signed cancellations and averaging a full subgroup of shifts. Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). For \(m\le\exp(O(Q_N))\) we have
\[
 \mathbb E_{a,\mu}|Y|^2\gg X^2\sum_j|d_j|^2,\qquad
 \mathbb E_{a,\mu}|Y|\gg\frac{X}{(1+m)^2\sqrt{1+\log(2m)}}.
 \tag{1}
\]
The shift set may depend on the input; all constants in the estimates are independent of that set and the coefficients. Expectations in \(a\) are uniform.

## Orthogonality on spatial pairs

On the support of the two rows write \(W=w(x)w(y)\), with \(x\) odd and \(3\nmid y\). Their joint label is
\[
 (k,\tau)=(x+y,\;x-N/y\bmod C,\;N/x-y\bmod T).
\]
Let \(\chi_\eta(\tau)=e_C(\eta_1\tau_1)e_T(\eta_2\tau_2)\). Character orthogonality in \(a,\lambda\) gives
\[
 \mathbb E|Y|^2=\sum_{k,\tau}
     \left(\sum_{(x,y)\mapsto(k,\tau)} W\right)^2
     \left|\sum_jd_j\chi_{\eta_j}(\tau)\right|^2
 \ \ge\sum_{x,y}W^2\left|\sum_jd_j\chi_{\eta_j}(\tau)\right|^2 .
\]
Here all spatial weights are nonnegative. The diagonal entries of the resulting \(m\times m\) Gram matrix are \(\asymp X^2\) by the plateau of \(w\).

For two distinct shifts let \(D=D_2D_3>1\) be the order of their difference, where \(D_2\mid T,D_3\mid C\). Its entry factors into an \(x\)-sum and a \(y\)-sum. Native completion bounds their product by \(O(X^2/\sqrt D)\), since the inverse labels have gcds \(T/D_2,C/D_3\) with their moduli. This uses the window \(w^2\); the bounded Fourier one-norm for a linear twist of \(w\) extends to \(w^2\) by convolution of the twisted and untwisted expansions. The support has diameter smaller than either native modulus, so periodization gives the actual squared window.

A second bound is \(O(XD)\). If \(D_3>1\), the periodic sequence in the \(x\)-sum has mean zero over period \(\max(2,D_2)D_3\): the odd-unit inverse phase is binary and the independent ternary linear character is nontrivial. If \(D_3=1\), then \(D_2>1\) and the \(y\)-sum has mean zero over period \(3D_2\). Partial sums over any interval of this mean-zero sequence are \(O(D)\). The squared window has absolute variation at most two, since the symmetric interval convolutions are unimodal and bounded by one (successive symmetric averaging preserves unimodality). Summation by parts bounds that row by \(O(D)\), and the other row costs \(O(X)\).

Combining the bounds gives \(O(X^{5/3})\) uniformly in the order of the difference, splitting at \(D=X^{2/3}\). Thus the total off-diagonal contribution in absolute value is \(O(mX^{5/3}\sum_j|d_j|^2)\). Since \(m=X^{o(1)}\), the diagonal gives the first inequality in (1).

## The large values cannot carry all the energy

For each shift let \(g_j=\gcd(t+\eta_{j,2},T)\gcd(c+\eta_{j,1},C)\) and \(P_j=P(a,\lambda+\eta_j)\). The collision estimate for the two labeled rows gives, uniformly for every pair of shifts \(i,j\),
\[
 \mathbb E_{a,\mu}|P_j|^2\mathbf1_{g_i>G}
 \ll X^2(1+\log G)/G+X\log^4(2X).                       \tag{2}
\]
For clarity, on the event \(d_2\mid t+\eta_{i,2}\), \(d_3\mid c+\eta_{i,1}\), the label of \(P_j\) is uniform on a translated subgroup. Averaging the squared coefficient of \(P_j\) at \(k\) imposes the same two tag equalities as averaging on the untranslated subgroup, modulo \(T/d_2,C/d_3\). Each surviving term acquires only a phase of magnitude one. Taking absolute values gives the same bound \(O(X+d_2d_3\log^2(2X))\) per \(k\) by the factored-congruence count. That count holds for every \(k\), since the residue-count proof uses only the number of square roots of \(N\) at powers of 2 and 3. At most \(O(X)\) frequencies occur because \(k=x+y\) on the support. Apply Parseval and sum over \(d_2d_3>G\) with weights \(1/(d_2d_3)\) to obtain (2). [Factored congruences and valuation tail](two-labeled-thresholds-for-the-factor-sum.md#the-size-of-the-shared-response)

By Cauchy–Schwarz, \(|Y|^2\le\|d\|_2^2\sum_j |P_j|^2\). On the union of all \(m\) exceptional events, sum (2) over \(i,j\). Choose \(G=C_0(1+m)^2(1+\log(2m))\) with a sufficiently large absolute \(C_0\), so that the first contribution is less than a quarter of the lower bound in (1). The second contribution is \(o(X^2\|d\|_2^2)\) since \(m^2\log^4(2X)=o(X)\). The complementary event therefore still carries \(\gg X^2\|d\|_2^2\). There \(|Y|\ll X\sqrt{Gm}\|d\|_2\) by the two native row bounds. Dividing the retained second moment by this supremum gives
\[
 \mathbb E|Y|\gg X\|d\|_2/\sqrt{Gm}\ge X/(m\sqrt G),
\]
as claimed.

## Consequence for a bounded reading

The mean of the grouped row at each address is the original cosine times four. Suppose a proposal \(\nu_a\) may depend on the address and covers all nonzero grouped summands. Suppose its output has absolute value at most one, and given \(a,\lambda\) its expected value is \(g\mu(\lambda)Y(a,\lambda)/\nu_a(\lambda)\) for one common gain \(g\). Necessarily \(|g|\,\mathbb E_\mu|Y(a,\lambda)|\le1\) at every address. Equation (1) bounds the gain by \(O((1+m)^2\sqrt{1+\log(2m)}/X)\). Even with a quarter-sized group of shifted readings, the bound is \(N^{-1/2+o(1)}\). A fresh binary output of this law has total variation \(o(1)\) from fair-coin outputs over a quarter-sized number of adaptive requests if only the bits are revealed, by the one-bit entropy bound. A single shifted row already attains gain of order \(1/X\).

The hypothesis specifies how the grouped summands are preserved. Address-dependent choices of shifts, learning from the actual row amplitudes, and nonlinear functions of multiple labels have other output laws. The proof gives an accuracy bound for this averaging procedure and leaves the cost of extracting useful information from those other laws open.
