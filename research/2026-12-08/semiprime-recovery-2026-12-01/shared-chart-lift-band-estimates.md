# Shared chart estimates for weighted lift readings

A common chart draw across all table words cancels the unit-weight part of a four-arm reading except on events of probability \(O(1/p+1/q)\). The estimate keeps the exact physical lifts. It extends to a weighted lag sum by paying for the lags evaluated, or by a public importance draw from the lag kernel. Subtracting the unit weight in a zero-sum combination of unit lags gives a separate exact estimator for the lift correction.

Let \(N=pq\) for distinct odd primes \(p,q\ge11\). Keep a good two-column naming table with words \(b\in\{0,1\}^2\), least positive representatives \(u_b\), and a fixed nonzero tag \(\sigma_b\) selecting a proper prime conductor \(s\). Use the four-arm product \(T\) from the companion note, with \(T(K/N)=|F(K/N)|^4\) on the grid and diagonal form
\[
 Q_b(X)=x_0^2+x_1^2-x_2^2-u_bx_3^2.
\]
Let \(B_b\) be its polar bilinear form with \(B_b(X,X)=Q_b(X)\). For integer \(|\ell|\le N\) and integer \(J\ge N^4\), write
\[
 M_\ell=NJ\int_0^1 T(\xi)|D_J(N\xi)|^2 e(-\ell \xi)\,d\xi .
\]
Expansion defines its exact lift weight \((1-|j|/J)_+\) when the least nonnegative coordinates give the integer \(\Delta=Q_b(X)\) with \(\Delta-\ell=jN\). [The four-arm center identity and lift expansion](coherent-four-arm-lift-readings.md)

## Nine charts with common coordinates

Over \(R=\mathbb Z/N\), use \(E=(1,0,1,0)\), \(L=(1/2,0,-1/2,0)\), \(C=(0,1,0,0)\), \(D=(0,0,0,1)\). The first two are isotropic with \(B_b(E,L)=1\), and the last two form an orthogonal pair of norms \(1,-u_b\) perpendicular to \(E,L\). For \(t=0,\ldots,8\), set
\[
 U_t=tC+t^2D,\qquad E_t=E+U_t-\tfrac12 Q_b(U_t)L,\qquad
 C_t=C-tL,\qquad D_t=D+u_bt^2L .
\]
These are unit basis changes and
\[
 Q_b(aL+vE_t+cC_t+dD_t)=2av+c^2-u_bd^2 .
\]
Thus chart \(t\) covers exactly the points with \(a=B_b(X,E_t)\) a unit. For any \(X\) that is nonzero at both primes as a vector, \(B_b(X,E_t)\) is a nonzero polynomial in \(t\) modulo each prime, of degree at most four. If identically zero, its degree-four coefficient forces \(B_b(X,L)=0\), and its other coefficients then force \(B_b(X,E)=B_b(X,C)=B_b(X,D)=0\). Nondegeneracy would give \(X=0\) at that prime. Each prime therefore excludes at most four of the nine indices, giving coverage. Every point on a unit-lag fiber is nonzero at both primes.

Choose \(\omega=(t,a,c,d)\) uniformly from the nine indices and \(R^3\). If \(a\) is a unit, for each word \(b\) and lag \(\ell\) compute
\[
 v=\frac{\ell-c^2+u_bd^2}{2a},\qquad
 X_{b,\ell}=aL+vE_t+cC_t+dD_t,\qquad
 m_{b,\ell}=\#\{j\in\{0,\ldots,8\}:B_b(X_{b,\ell},E_j)\in R^*\}.
\]
Put \(H_{b,\ell}=9/m_{b,\ell}\), and put \(H_{b,\ell}=0\) when \(a\) is a nonunit. Each point has one preimage in each of its \(m_{b,\ell}\) valid charts. Multiplication by \(H_{b,\ell}\) therefore assigns it mass \(1/N^3\) in expectations, without drawing an extra correction coin. Write \(w_{b,\ell}\) for the physical lift weight at that point, setting the output to zero on a failed \(a\)-gate. The shared-word output is
\[
 Y_\ell=\tfrac14\sum_b \sigma_b H_{b,\ell}w_{b,\ell}.
\]
Its mean is exactly \(M_\ell\) at every unit lag. Modular inversions, gcds, lifts and weights use expected polynomial bit work in \(\log N+\log J\). Gcds are tests in the reference law. An actual proper gcd can instead end the computation with a factor.

## Second moments and weighted lag sums

Fix \(t,b,\ell\). For a backup index \(j\), put \(x=j-t\), \(y=j^2-t^2\), and \(\delta=x^2-u_by^2\). Direct expansion gives, when \(a\) is a unit,
\[
 4a B_b(X_{b,\ell},E_j)
  =4a^2-\delta(\ell-c^2+u_bd^2)+4a(xc-u_b yd).
\]
This is a polynomial of degree at most two with nonzero \(a^2\) coefficient at both primes. Among uniform \(a,c,d\) its local zero probability is at most \(2/p\) or \(2/q\). The union bound over all four words and all nine indices shows that, except on a set of probability \(O(1/p+1/q)\), either the common \(a\)-gate rejects all words or every word has \(H_{b,\ell}=1\). On the latter event \(\sum_b\sigma_b=0\) cancels the unit part of the lift weights pointwise.

Put \(\rho=1/p+1/q\) and \(\lambda=N^2/J\). The integer exponents in \(\Delta\) give \(|j|=O(N^2)\) on the stated lag range, so \(|1-w_{b,\ell}|=O(\lambda)\). The output is \(O(\lambda)\) off the exceptional set and is bounded by nine everywhere. Hence
\[
 \mathbb E|Y_\ell|^2\ll\rho+\lambda^2 .                            \tag{1}
\]
The proof allows arbitrary correlation of the word outputs. For unit \(\ell\) the corresponding unit-weight mean is \(c_s(\ell)/s^2=-1/s^2\), and the lift correction is \(O(\lambda)\). For balanced semiprimes at \(J\ge N^4\), (1) gives sufficient sample count \(O(N^{3/2})\) for the independent trial mean at root-mean-square error a fixed fraction of \(1/s^2\).

For any finite weights \(\alpha_\ell\) on unit lags with \(|\ell|\le N\), use the same \(\omega\) on each lag that is evaluated. The zero-lag extension below can be used separately and has its stated omission error. With \(Z_{b,\ell}=H_{b,\ell}w_{b,\ell}\), the variance of \(\sum_\ell\alpha_\ell Y_\ell\) is exactly
\[
 \frac1{16}\sum_{\ell,m,b,b'}\alpha_\ell\overline{\alpha_m}\sigma_b\sigma_{b'}
    \left(\mathbb E[Z_{b,\ell}\overline{Z_{b',m}}]
          -\mathbb E Z_{b,\ell}\,\overline{\mathbb E Z_{b',m}}\right).
\]
In particular the entire variance is at most \(O(\rho+\lambda^2)(\sum_\ell|\alpha_\ell|)^2\) by the triangle inequality in \(L^2\) applied to the centered variables. This counts all covariance terms by an upper bound and does not assume independently sampled lags. Explicitly evaluating this output charges each of its lags.

Alternatively set \(\Lambda=\sum_\ell|\alpha_\ell|\), draw \(\ell\) independently of \(\omega\) with probabilities \(|\alpha_\ell|/\Lambda\), and output \(\Lambda(\alpha_\ell/|\alpha_\ell|)Y_\ell\). Its exact variance is \(\Lambda\sum_\ell|\alpha_\ell|\mathbb E|Y_\ell|^2-|\sum_\ell\alpha_\ell\mathbb E Y_\ell|^2\), with the same upper bound and only one coupled lag evaluation. The draw must be paid. For an explicit rational list this uses its cumulative masses after reading the list. For a compact sum of triangular components of the form
\[
 \alpha_\ell=\sum_i \gamma_i e(\theta_i\ell)
                          (1-|\ell-c_i|/W_i)_+ ,
\]
with integer centers \(c_i\), integer widths \(W_i\), and coefficients \(\gamma_i\) of supplied rational magnitudes, choose component \(i\) with mass proportional to \(|\gamma_i|W_i\). Draw two independent integers uniformly in \([0,W_i)\) and add their difference to \(c_i\). Use the output scale \(\sum_i|\gamma_i|W_i\) and the selected component's phase. This charges the number and written lengths of the components in setup and polynomial work in \(\log W_i\) per selected component. It gives the same bound with \(\Lambda\) replaced by that component mass sum. A unit-only band screens both the stated range \(|\ell|\le N\) and the unit condition, and outputs zero on excluded lags. Alternatively each triangular component may be supplied with support entirely in the stated range. A proper gcd can terminate with a factor. For rational phase arguments one can compute output phases to a requested precision at polynomial bit cost, allocating error using the known output bound.

## Center cancellation in a zero-sum unit band

On a unit lag let \(Y_\ell^{(1)}\) denote the same shared draw with every lift weight replaced by one. Its mean is the same constant \(-1/s^2\) at every such lag. Thus for any combination of unit lags with \(\sum_\ell\alpha_\ell=0\), replacing \(Y_\ell\) by \(Y_\ell-Y_\ell^{(1)}\) preserves the desired mean. The residual is bounded by \(O(\lambda)\) on every draw, including the exceptional chart events, since \(H_{b,\ell}\le9\) and the exact triangular weights differ from one by \(O(\lambda)\). Using either paid summation or public lag sampling as above gives variance \(O(\lambda^2\Lambda^2)\), with the component mass sum in place of \(\Lambda\) for the triangular mixture. In particular the rescaled carry output \((J/N^2)(Y_\ell-Y_\ell^{(1)})\) is bounded by an absolute constant and has mean \((J/N^2)(M_\ell+1/s^2)\).

There is also an anchor version for a public band followed by unit screening, where the sum of weights surviving that screening might be unknown. Fix a public unit lag \(\ell_0\). On each screened unit lag \(\ell\) evaluate both residuals with shared chart randomness and use their difference. The unit-weight means cancel within each pair, so this estimates \(M_\ell-M_{\ell_0}\) and can be averaged over the public band without computing its surviving weight sum. The same variance bound holds up to constants. The anchor version estimates a difference of readings.

## Zero-lag normalization

The nine charts at \(\ell=0\) cover exactly the points nonzero as a vector at both primes. The same estimator then gives the primitive contribution and has second moment (1). The omitted points vanish as a vector at one of the primes. At the other prime their norm-zero count is at most twice the cube of that prime by the degree-two bound, so the omitted scaled contribution is \(O(p^{-3}+q^{-3})\), also with the physical lift weights. For the unit-weight reading the full mean is \(\varphi(s)/s^2\). Its omitted signed part is exactly \(\varphi(s)/(s^2 (N/s)^3)\). Indeed, for a point vanishing at the other prime, the local selected-prime count of \(2av+c^2-u_bd^2=0\) is
\[
 s^3+s(s-1)\chi_s(u_b).
\]
This follows by counting \((a,v)\), with count \(s-1\) for a nonzero product and \(2s-1\) for zero. A point vanishing at the selected prime contributes zero after signed averaging, as does the all-zero point. At large \(J\) on balanced semiprimes the primitive estimator therefore measures the zero-lag normalization to fixed relative root-mean-square error using \(O(\sqrt N)\) trials, including its omission bias. It does not supply the normalization at the requested exponent.

These estimates concern the specified shared-chart outputs and the weighted sums they estimate. They give no bound for other estimators or for methods that obtain nonunit lags in a different way.
