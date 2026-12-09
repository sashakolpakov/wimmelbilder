# Large Fourier bins at a shared random stride

Let \(N=pq\) for distinct odd primes and let \(J\) be uniform modulo the named prime \(p\). Suppose an available procedure has already produced a transcript \(Y\) for this harmonic, with at most \(s\) continuing outcomes after fixing its public coins. Draw one uniform \(D\bmod N\), independently of the preceding record, and disclose it. The reference returns bins \(h_i\bmod U_i\), conditionally independent given \(J,Y,D\), with probabilities
\[
 \left|D_{U_i}(Dc_iJ/p-h_i/U_i)\right|^2,\qquad
 D_U(x)=U^{-1}\sum_{z=0}^{U-1}e^{2\pi izx}.
\]
The integer templates \(c_i\) and positive widths \(U_i\) may depend on \(Y\), and are fixed before drawing \(D\). Put
\[
 T=\left\{\sum_i c_i z_i:0\le z_i<U_i\right\},\qquad R=|T|.
\]
Assume \(\operatorname{diam}(T)<p\), which a public lower bound for \(p\) can certify. The public procedure retains \(Y\), draws \(D\) as specified, and independently draws **one** uniform \(Z\bmod N\). It samples all the bins at phases \(c_iZ/N\) and outputs \(Y,D,(h_i)_i\). Sharing \(Z\) preserves correlations between the new bins. The total variation error is at most
\[
                    \tfrac12\sqrt{(R_{\max}-1)s/p},                 \tag{1}
\]
where \(R_{\max}\) bounds \(R\) over continuing outcomes. An error in the initial transcript and the numerical errors of the bin draws add to (1). An earlier factor exit ends its record.

## Repeated site sums and the joint law

At a continuing \(y\) of positive probability, let \(\pi(j)=\Pr(J=j\mid Y=y)\), \(\widehat\pi(w)=\sum_j\pi(j)e^{2\pi iwj/p}\), and \(C_y=\sum_j\pi(j)^2\). On the \(K=\prod_iU_i\) rectangle sites \(z\), take the vector with entries \(K^{-1/2}e^{2\pi iD(\sum_i c_i z_i)j/p}\). The squared moduli after a unitary product Fourier transform give exactly the stated bin probabilities. Group sites of the same sum \(a\in T\), using their normalized indicator vectors as an orthonormal basis. If \(\alpha_a\) is the proportion of sites of sum \(a\), the averaged outer product has entries
\[
 M_{ab}=\sqrt{\alpha_a\alpha_b}\,\widehat\pi(D(a-b)).
\]
For the simulator the matrix is \(\operatorname{diag}(\alpha)\), by orthogonality modulo \(N\). This computation retains every multiplicity, including sums shared by many rectangle sites.

The output probabilities are the diagonals after embedding these matrices back into the site space and applying the product transform. Hence their TV distance is at most half the trace norm of their difference \(E\). Indeed for any Hermitian matrix the sum of the absolute diagonal entries is at most the sum of the absolute eigenvalues. A nonzero \(a-b\) is a unit modulo \(p\). Thus \(D(a-b)\) is uniform there and Parseval gives
\[
 \mathbb E_D\|E\|_F^2=(1-\sum_a\alpha_a^2)C_y,\qquad
 \mathbb E_D d_{\rm TV}\le\tfrac12\sqrt{(R-1)C_y}.
\]
Here \(\|E\|_1\le\sqrt R\|E\|_F\) for the trace norm and \(\sum_a\alpha_a^2\ge1/R\). The average includes the disclosed stride because its marginal is the same in both laws. Finally, with \(w_y(j)=\Pr(Y=y\mid J=j)\),
\[
 \sum_{y\ {\rm continuing}}\Pr(y) C_y
  =p^{-1}\sum_{y\ {\rm continuing}}\frac{\sum_jw_y(j)^2}{\sum_jw_y(j)}
  \le s/p .
\]
The sums omit outcomes of probability zero. Cauchy–Schwarz gives (1) with the original probabilities of reaching the continuing records. If the prefix procedure promises a single undifferentiated factor flag, use that flag in this comparison.

## Two sharper bounds for Fourier-sparse posteriors

Write \(A_y=\operatorname{supp}(\widehat\pi)\subseteq\mathbb F_p\), \(L_y=\sum_w|\widehat\pi(w)|\), and let \(H\) be the nonzero differences of \(T\) reduced modulo \(p\). For \(R>1\) the matrices agree **exactly** unless \(D\bmod p\) lies in
\[
 \{0\}\ \cup\ \{u/h:u\in A_y\setminus\{0\},\ h\in H\}.
\]
The exceptional probability is at most \(\min(1,[1+(|A_y|-1)|H|/2]/p)\). Both sets of nonzero residues are closed under negation, and each \((u,h)\) has a distinct mate \((-u,-h)\) with the same ratio. This assertion is conditional on \(y\) and averages over the actual fresh \(D\). The procedure can draw the public bins without testing this exceptional set. For \(R=1\) the error is zero. In particular, with no prior observation and uniform \(J\), every \(D\) nonzero modulo \(p\) gives the exact fresh joint law.

A separate bound uses the sizes of the coefficients. The trace norm of a matrix is at most the sum of the absolute values of its entries, by expansion in matrix units. Averaging each off-diagonal entry yields
\[
 \mathbb E_D d_{\rm TV}\le
 \frac{[(\sum_a\sqrt{\alpha_a})^2-1]L_y}{2p}
 \le \frac{(R-1)L_y}{2p}.                                         \tag{2}
\]
Alternatively, bound the distance by one when \(D=0\bmod p\) and sum only the nonzero coefficients on the other strides. This gives \([1+((\sum_a\sqrt{\alpha_a})^2-1)(L_y-1)/2]/p\).
For a cosine transcript of depth at most \(t\), the likelihood on each realized leaf is \(|\sum_{x\in\Lambda_y}b_x e^{2\pi ixj/p}|^2\), using distinct subset sums modulo \(p\). Its normalized posterior coefficients are autocorrelations divided by \(\sum_x|b_x|^2\). Consequently
\[
 L_y\le\frac{(\sum_x|b_x|)^2}{\sum_x|b_x|^2}\le|\Lambda_y|\le2^t,
 \qquad |A_y|\le3^t.
\]
These estimates apply to each retained leaf of the existing adaptive sampler, even when its public lags and phases depend on previous answers. That sampler prices the prefix by a signed-sum screen in \(\widetilde O(3^{\lceil t/2\rceil})\) ring operations, plus policy work. [Adaptive same-phase cosine transcript](adaptive-shared-phase-binary-transcripts.md)

As another initial observation, take a single Fejér bin of width \(U<p\) at a prescribed lag nonzero modulo \(p\). Under uniform \(J\) each output has probability \(1/U\), so its marginal can be drawn publicly. On each emitted bin, the likelihood has \(U\) distinct amplitude frequencies and at most \(2U-1\) difference frequencies. Thus \(L_y\le U\) and \(|A_y|\le2U-1\). Both (2) and the exact-agreement bound apply. For the variant with \(J\ne0\), replacing the original uniform prior changes the entire reference experiment by at most \(1/p\).

## Two nearly factor-width bins

For \(p<q<2p\) use \(P=\lfloor\sqrt{N/2}\rfloor\le p\), \(0<\delta\le1/4\), and \(W=\lfloor\delta P/(3\cdot2^t)\rfloor\). Take \(W\ge2\). After the acquired cosine transcript choose \(c=(1,2)\) and \(U_1=U_2=W\). The sums fill \([0,3W-3]\), so \(R=3W-2\), while there are \(W^2\) pairs of bins. Their two ideal phases are \(DJ/p,2DJ/p\). Formula (2) bounds the joint mathematical error on every continuing leaf by \((3W-3)2^t/(2p)\le\delta/2\). Price each public Fejér draw to TV error \(\delta/4\) using dyadic rejection at its known center. The expected bit work per draw is polynomial in \(\log N+\log(1/\delta)\). For \(t,\log(1/\delta)=O(Q)\), \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\), the prefix and both bins cost \(\exp(O(Q))\) with a policy of that cost. The individual widths are \(\sqrt N\exp[-O(Q)]\). [Fejér rejection and the original fixed-stride small-span calculation](paired-frequency-readings-and-cyclic-masks.md)

The earlier fixed-stride calculation proves exact fresh Fejér sampling when all unscaled site sums lie in an interval of length less than \(p\). Here the diameter condition is on the templates before multiplication by \(D\), and the estimates retain the earlier transcript. The folded-address results use interval bins of a dyadic residue, including prescribed small windows, a common random dilation, and a bounded initial reading followed by fresh affine masks. The present bounds concern Fejér readings on the true \(p\)-grid and include a disclosed fresh common stride. A prescribed resolving stride depends on a different joint law. [Prescribed folded windows](rotation-spacing-for-joint-folded-harmonic-bins.md) · [Common dyadic dilation](random-dilations-for-joint-folded-harmonic-readings.md) · [Fresh masks after an initial reading](fresh-binary-readings-after-a-prescribed-harmonic-block.md)
