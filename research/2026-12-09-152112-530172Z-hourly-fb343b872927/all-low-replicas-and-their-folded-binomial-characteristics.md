# All-low replicas and their folded binomial characteristics

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\ge8\), and \(X=2L\). Write \(D=p^e\parallel n\) for a whole prime-power component and put \(P=n/D\). Components in this notation are used in proofs, not supplied to the global algorithm. Consider the globally normalized law
\[
 \Pr(u,J_1,J_2)\ \propto\ |F_n(u+nJ_1)F_n(u+nJ_2)|^{2m},\qquad
 F_n(v)=\sum_{z^2=1\bmod n^2}e_{n^2}(vz),\qquad
 W=2(J_1-J_2)\bmod n,                                      \tag{1}
\]
where \(m\ge1\) is binary and now **all** \(u\bmod n\) are admitted. The unit-low law restricts \(u\) to the units. The [global replica coordinates](heavy-cofactors-in-globally-normalized-same-low-replicas.md#exact-factorization-of-the-globally-tilted-law) remain a CRT bijection with all lows admitted.

This note proves three facts. The all-low law has an exact folded-binomial characteristic with every alias retained. After removing primes through \(X^{128}\), its \(W\)-marginal differs from the unit-low marginal by less than \(X^{-122}\), uniformly for **every binary \(m\)**. Each local all-low characteristic at a supplied integer \(D\) has a deterministic polynomial-bit evaluator without factors of \(D\); direct enumeration is used only in polynomially bounded branches. The product over the unknown whole components remains unacquired. The alias identity, comparison and local contractor were developed with ROOT and the two replica-source reviewers.

## Exact aliases and the unit subtraction

Use centered residues \(r,x,y\bmod D\), put
\[
 w_D(r,x)=\cos^{2m}\!\left(\frac{\pi(x+r/D)}D\right),\qquad
 A_D^{\rm all}=\sum_r\left(\sum_xw_D(r,x)\right)^2.
\]
The independent local triples have weights \(w_D(r,x)w_D(r,y)/A_D^{\rm all}\), and
\[
                  W=\sum_{D\parallel n}(n/D)(x_D-y_D)\pmod n. \tag{2}
\]
The local character at the global integer frequency \(k\) is therefore \(e_D(k(x-y))\).

Define, with zero coefficients outside \([-m,m]\),
\[
 c_a=4^{-m}\binom{2m}{m+a},\qquad
 B_M(t)=\sum_{a\equiv t\bmod M}c_a,\qquad
 N_M(k)=\sum_{\substack{t\bmod M\\t\equiv k\bmod D}}B_M(t)^2
 \quad(D\mid M).                                           \tag{3}
\]
For the cyclic difference \(\delta=x-y\bmod D\), the bijection \(z=r+Dx\bmod D^2\) gives the unnormalized weight
\[
 C_D(\delta)=\sum_{z\bmod D^2}
  \cos^{2m}(\pi z/D^2)\cos^{2m}(\pi(z-D\delta)/D^2)
 =D^2\sum_{t\bmod D^2}B_{D^2}(t)^2e_D(t\delta).
\]
Expand the two cosine powers and impose \(a+b=0\bmod D^2\). Evenness permits either sign of \(t\). Orthogonality in \(\delta\) proves
\[
 A_D^{\rm all}=D^3N_{D^2}(0),\qquad
 \Phi_D^{\rm all}(k)=\mathbb E e_D(k(x-y))
       =\frac{N_{D^2}(k)}{N_{D^2}(0)},\qquad
 \mathbb E e_n(kW)=\prod_{D\parallel n}\Phi_D^{\rm all}(k).     \tag{4}
\]
If \(2m<D^2\), the indices in \([-m,m]\) are distinct modulo \(D^2\), giving the ratio of binomial-square sums on \(a=k\bmod D\) and \(a=0\bmod D\). Otherwise the cross terms in \(B_{D^2}(t)^2\) remain.

For unit lows, \(p\nmid r\) is equivalent to \(p\nmid z\), and the exponential sum over those \(z\)'s is
\[
 D^2\mathbf1_{D^2\mid a+b}-(D^2/p)\mathbf1_{D^2/p\mid a+b}.
\]
Since \(D\mid D^2/p\), the exact unit characteristic is
\[
 \Phi_D^{\rm unit}(k)=
 \frac{N_{D^2}(k)-p^{-1}N_{D^2/p}(k)}
      {N_{D^2}(0)-p^{-1}N_{D^2/p}(0)}.                       \tag{5}
\]
This identity does not recommend subtracting nearly equal numbers at a very large \(m\).

## Uniform comparison of the lag marginals

Suppose every prime of \(n\) exceeds \(X^{128}\). Fix \(D\), write \(\alpha=m/D^2\), and for \(-1/2\le\eta\le1/2\) put
\[
 Z(\eta)=\sum_{|x|\le(D-1)/2}\cos^{2m}(\pi(x+\eta)/D),\qquad
 F=Z^2,\qquad I=\int_{-1/2}^{1/2}F(\eta)\,d\eta.
\]
Conditioning the all-low triple on \(p\nmid r\) gives exactly the unit-low triple. The intervals \(x+[-1/2,1/2]\) tile \([-D/2,D/2]\), so \(\int|Z'|\le2\). For \(\alpha\ge1\), Gaussian domination gives \(\sup Z\le4\), hence \({\rm Var}(F)\le16\). On \(|\eta|\le1/(4\sqrt\alpha)\), the \(x=0\) term gives \(F(\eta)\ge e^{-\pi^2/4}>1/12\), so \(I\ge1/(24\sqrt\alpha)\).

Each raw midpoint sum, on the \(D\)-grid or the \(D/p\)-grid of nonunits, has error at most \({\rm Var}(F)\). If \(D\ge768\sqrt\alpha\), division gives
\[
             \Pr_{\rm all}(p\mid r)
                \le 2/p+768\sqrt\alpha/D.                   \tag{6}
\]
For \(0<\alpha\le1\), Gaussian periodization instead gives \(\sup Z\le4/\sqrt\alpha\) and \({\rm Var}(F)\le16/\sqrt\alpha\). Also
\(\int Z=D\,4^{-m}\binom{2m}{m}\ge D/(2\sqrt m)\).
Jensen gives \(I\ge1/(4\alpha)\), and the same argument yields \(2/p+128\sqrt\alpha/D\) whenever \(D\ge128\sqrt\alpha\). These are midpoint sums because \(D\) and \(D/p\) are odd.

Thus throughout \(\alpha\le200\log X\), roughness makes the excluded-low probability at most \(X^{-124}\). This compares the **whole local triple** in that range. If \(\alpha>200\log X\), use instead
\[
 \Pr_{\rm unit}(x\ne y)\le1024e^{-\alpha},\qquad
 \Pr_{\rm all}(x\ne y)\le1024e^{-\alpha}.                    \tag{7}
\]
The first is [the reference-weight bound](heavy-cofactors-in-globally-normalized-same-low-replicas.md#disagreement-after-global-low-tilting). Its proof gives the second too: its Gaussian numerator already sums all rows, and the all-low denominator is at least the unit denominator used there. Both **difference laws** are consequently close to the point mass at zero. Their low marginals need not be close.

There are at most \(L=X/2\) components. Couple the active triples and inactive differences and apply (2). Then
\[
 d_{\rm TV}(W_{\rm all},W_{\rm unit})
 \le LX^{-124}+2048LX^{-200}<X^{-122}.                       \tag{8}
\]
This is uniform in \(m\). At the useful power menu, it loses less than \(X^{-122}\) from the visibility theorem's cofactor mass \(X^{-90}\). No comparison of the inactive common lows is used.

## A supplied local factor is finely computable

Supply an odd integer \(D\ge9\), binary \(m\ge1\), a residue \(k\bmod D\), and \(b\ge1\). The local characteristic in (4) is computable to absolute error \(2^{-b}\) in deterministic time polynomial in \(b,\log D,\log m\). Reducing a longer written frequency has its ordinary input-bit cost. Here \(D\) need not be a prime power. The finitely smaller odd \(D\)'s can be enumerated directly.

First let \(m<D^2\). Divide all coefficients by \(c_0\), leaving the ratio unchanged, and call the result \(h_a\). Its product formula gives
\[
 h_a\le e^{-a^2/(2m)}\quad(|a|\le m),\qquad h_0=1.
\]
Choose \(B=64(b+\lceil\log_2(2mD)\rceil+16)\), and keep \(|a|\le T=\lceil\sqrt{mB}\rceil\), clipped at \(m\). The discarded one-norm is at most \((2m+1)e^{-B/2}\). Folding cannot increase it. The total error in any restricted folded-square sum is therefore at most \(27m^2e^{-B/2}<2^{-b-30}\). The exact denominator in this normalization is at least one.

If \(D^2\ge64B\), then \(2T<D^2\). No retained fine aliases collide, and each class \(a=k\bmod D\) has only \(O(1+\sqrt B)\) retained indices. Evaluate those \(h_a^2\)'s and the analogous \(k=0\) sum. If \(D^2<64B\), then \(m<64B\); enumerate the polynomially many coefficients and their actual folding pattern. Binary factorial-log evaluation prices each retained \(h_a\), with no length-\(m\) loop; the logarithm guards and certified Stirling remainders are those of [the compact binomial-label construction](sampling-two-physical-lags-at-one-hidden-low.md#drawing-the-labels-without-a-numerical-m-inventory). Polynomially many absolute bits control the positive sums and their ratio. This covers real fine aliases in the enumerated regime.

Now let \(\alpha=m/D^2\ge1\). Put \(T=64(b+\lceil\log_2D\rceil+16)\). If \(\alpha\ge T\), (7) permits the answer 1. Otherwise \(1\le\alpha<T\). Work with the **ordinary** difference \(d=x-y\), and put \(z=r+Dx\). Its exact mass is
\[
 C_d=\sum_{a_d\le z\le b_d}
  \cos^{2m}(\pi z/D^2)\cos^{2m}(\pi(z-Dd)/D^2),\qquad
 a_d=-\frac{D^2-1}{2}+D\max(d,0),\quad
 b_d=\frac{D^2-1}{2}+D\min(d,0).                             \tag{9}
\]
Use \(K=\lceil4T\rceil\). Keep only \(|d|\le K\) and \(|z-Dd/2|\le KD\), intersected with (9). A summand is at most
\[
 \exp\{-\pi^2\alpha[2(z/D-d/2)^2+d^2/2]\}.
\]
There are \(D^3\) original triples. The two omissions are bounded by \(2D^3e^{-\pi^2K^2/2}<2^{-b-30}\). Cyclic characters are still exactly \(e_D(kd)\). The retained normalizer is at least one, from \(d=z=0\).

If \(D\le100T^2\), enumerate the polynomially many triples using fine binary powering. Otherwise the retained cosine arguments have modulus \(O(T/D)<1/10\). Expand \(\log\cos\) on this fixed interior disk. After multiplication by \(2m\), the logarithm of a retained weight has magnitude \(O(\alpha T^2)=O(T^3)\). The convergent log-cosine series followed by an exponential Taylor polynomial therefore approximates that weight by a rational polynomial in \(z\), of degree polynomial in \(T,b,\log D,\log m\). Request pointwise error \(2^{-b-40}/((2K+1)D^2)\); add the \(\log m\) guard before multiplying the logarithm and \(O(T^3)\) bits for the exponential approximation. Sum the polynomial exactly on each integer interval by power sums. No unit-multiple subtraction is needed.

Fine \(\pi\) and character evaluations with the same population guards finish \(\sum_d C_de_D(kd)\) and \(\sum_dC_d\). Charge tails and absolute errors before dividing by the retained lower bound one. This is the explicit positive-weight version of [the local Taylor contractor](five-state-scalars-of-globally-normalized-replica-differences.md#fine-coefficients-with-the-factorization-supplied), now with a polynomial list of differences. The two regimes together prove the uniform binary-parameter invoice.

## The remaining global operation

All fine aliases and the potentially tiny unit-low normalization have been removed from the local acquisition problem. But (4) still needs a separately normalized factor at each unknown whole \(D=p^e\parallel n\). Replacing them by one convolution at modulus \(n\) changes the law: at \(m=1\) with two odd whole components greater than two, the true characteristic at \(k=1\) is \((1/4)^2\), while the single-modulus expression is \(1/4\). Independent labels at hidden components cannot be replaced by a common public label using a binomial identity.

The local contractor supplies neither the components nor an aggregate Euler-product evaluator on unfactored \(n\). The all-low replacement also does not supply the full conic scalar or commute powering with a square pushforward. The cold Fejér-label and Gaussian-cofactor suppliers remain missing. A future global source must retain its uniform work cap at every queried menu entry, even though comparison (8) is itself uniform. This note establishes no \(L[1/4,O(1)]\) factoring algorithm.
