# The precision cost of positive-time heat filters on a divisor progression

Consider \(k\) real times \(t_i\ge0\), complex coefficients \(c_i\), and an integer spacing \(q\ge1\). The responses on successive progression sites are
\[
                   F_j=\sum_{i=1}^k c_i e^{-jq t_i},\qquad j\ge0.
\]
Suppose \(|F_0-1|\le1/4\), and \(|F_j|\le\epsilon\) for \(1\le j\le J\), where \(J\) may be infinite. Write \(\alpha=\log(1/\epsilon)\), using natural logarithms, and take \(\alpha\ge32\). Give the \(i\)th normalized reading an absolute error allowance \(2^{-p_i}\), with \(p_i\ge0\). Assume the independent error budget
\[
                         \sum_i |c_i|2^{-p_i}\le\eta,\qquad 0<\eta\le1/8.
                         \tag{1}
\]
Each node can have its own precision. The estimates below apply to every chosen list and allocation satisfying these conditions.

For comparison with direct modular evaluation, charge a node
\[
                     I_i=(1+p_i)(1+q^2t_i).
                     \tag{2}
\]
The two quantities represented here are the mantissa precision and the usual absolute-tail cutoff of the conductor-\(q\) series. In the weight-two Eisenstein transformation at real heat time \(t\), the dual exponential at conductor \(d\mid q\) is \(\exp[-4\pi^2 n/(d^2t)]\). Cutting this factor to \(p\) bits at \(d=q\) uses a length on the scale \(q^2t(1+p)\), with further logarithmic guards for coefficients and summation. Formula (2) counts that displayed prescription. An algorithm that skips conductors, contracts indices together, or certifies correlated errors has a different cost model. The proof below only uses (1) and (2). [Cusp formula](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Projection onto a single dyadic residue](one-dyadic-residue-of-broad-divisor-resolvents.md#projecting-before-the-bessel-sum)

At least one node incurs the following charge, with absolute implied constants:
\[
 \begin{array}{ll}
   \max_i I_i=\Omega(q\log(1+\alpha)),&J=\infty,\\[2mm]
   \max_i I_i=\Omega\bigl(\min\{q,\sqrt{\alpha J}\}\bigr),
             &64(\alpha+1)\le J<\infty .
 \end{array}                                                     \tag{3}
\]
The bounds hold regardless of the number of nodes or the signs of their coefficients.

## A test with absolutely summable coefficients

On the open unit disk let
\[
 P(z)=(1-z)^3\exp[-\alpha z/(1-z)]=\sum_{j\ge0}a_jz^j .
\]
Then \(a_0=1\) and \(\Re(z/(1-z))>-1/2\). Differentiation gives \(|P'(z)|\le(12+2\alpha)e^{\alpha/2}\). Parseval on circles of radii tending to one therefore bounds \(\sum j^2|a_j|^2\) by the square of that quantity. Cauchy–Schwarz with \(\sum_{j\ge1}j^{-2}<2\) gives the coefficient bound
\[
              \sum_{j\ge0}|a_j|\le B=40(1+\alpha)e^{\alpha/2}.
\]
In particular \(\epsilon B<1/4\) and \(\log B\le\alpha\) in the stated range. The series extends continuously to \([0,1]\), with \(P(1)=0\). For \(u>0\),
\[
                 |P(e^{-u})|\le \exp[-\alpha/(e^u-1)] .
                 \tag{4}
\]

For infinitely many tested sites, summing \(a_jF_j\) gives a quantity of modulus at least \(1/2\). By absolute convergence it equals \(\sum_i c_iP(e^{-u_i})\), where \(u_i=qt_i\). Thus \(\sum_i |c_i|\,|P(e^{-u_i})|\ge1/2\). Comparing termwise ratios against the positive error weights \(|c_i|2^{-p_i}\) in (1) gives a node with \(2^{p_i}|P(e^{-u_i})|\ge1/(2\eta)\). At this node \(u_i>0\), and
\[
             (\log2)p_i\ge\alpha/(e^{u_i}-1)+\log(1/(2\eta)).
             \tag{5}
\]
This comparison uses the entire error budget once. If \(u_i\ge\tfrac12\log(1+\alpha)\), the \(q u_i\) factor in (2) gives the first bound in (3). Otherwise \(u_i/(e^{u_i}-1)\ge e^{-u_i}\), so \(u_i p_i\ge \alpha/((\log2)\sqrt{1+\alpha})\), which also suffices.

## Testing a finite run of sites

Let \(\delta=2\sqrt{(\alpha+1)/J}\le1/4,\ s=1-\delta\), and \(\tau=-\log s\), so \(\delta\le\tau\le4\delta/3\). Use the polynomial \(W(x)=\sum_{j=0}^J a_j s^j x^j\). Its constant coefficient is one. Summing its coefficients against the available \(F_j\) again gives modulus at least \(1/2\). For \(u\ge0\) comparison with \(P(se^{-u})\) gives
\[
 |W(e^{-u})|\le \exp[-\alpha/(e^{u+\tau}-1)]
                  + B(se^{-u})^{J+1}
             \le e^{-\alpha/(e^{u+\tau}-1)}+e^{-\tau J/2-Ju}.
             \tag{6}
\]
The last estimate uses \(\tau J\ge2\sqrt{(\alpha+1)J}\ge16(\alpha+1)\). By (1) there is a node with \(2^{p_i}|W(e^{-u_i})|\ge1/(2\eta)\). At that node,
\[
    (\log2)p_i\ge
      \min\{\alpha/(e^{u_i+\tau}-1),\,\tau J/2+Ju_i\}
               +\log(1/(4\eta)).
\]
If \(u_i<\delta\), both entries of the minimum are at least a constant times \(\sqrt{\alpha J}\), using \(e^{u_i+\tau}-1\le5\delta\). The precision alone suffices in (2). If \(\delta\le u_i\le1\), the first entry is at least \(\alpha/(25u_i)\) by \(u_i+\tau\le7u_i/3\). The second is at least \(\sqrt{(\alpha+1)J}\ge\alpha/u_i\). Thus \(u_i p_i\) is bounded below by an absolute constant. If \(u_i>1\), (2) already exceeds \(q\). These three cases prove the finite bound. The polynomial test allows \(t_i=0\) in the abstract finite response model. The full positive divisor heat series requires \(t_i>0\).

## When the hypotheses come from divisor weights

Take \(1\le r<q\) and \(n_j=r+jq\). The normalized positive heat reading for the full class is
\[
           e^{r t_i}\sum_{n\equiv r\ (q),\,n\ge1}\sigma_1(n)e^{-nt_i}
           =\sum_{j\ge0}\sigma_1(n_j)e^{-jq t_i}.
\]
If raw readings have independent absolute errors, use the coefficients \(c_i e^{r t_i}\) when budgeting those errors. This can only strengthen (1) for the same requested raw precisions. The actual coefficient of the filtered sum at \(n_j\) is \(F_j\). A sufficient hypothesis for the infinite-site bounds is a certificate \(\sum_{j\ge1}\sigma_1(n_j)|F_j|\le C_0\), together with the stated central normalization. Since \(\sigma_1(n_j)\ge n_j\ge q\), it implies \(\epsilon=C_0/q\) whenever this meets the specified smallness condition. A bound on the magnitude of the signed aggregate alone permits cancellation among different \(j\). Uniform \(\epsilon\) alone also requires separate tail control to upper-bound the infinite absolute leakage.

On the integer square \(1\le x,y\le D\) with mark \(x\), the same implication holds through \(J=\lfloor(D-r)/q\rfloor\) when \(D\ge r\). For each \(1\le j\le J\) the site \((n_j,1)\) contributes \(n_j\) to the off-target absolute mass with multiplier \(|F_j|\). Thus a bound \(C_0\) for that mass gives the same \(C_0/q\) bound on these responses. Offsets above \(D\) need their own physical multiplicity analysis. The second line of (3) applies only when the available \(J\) satisfies its stated size condition. Precision of the central coefficient itself must also be paid when rounding a divisor sum. The result concerns certificates of the indicated kind for positive-time readings. It supplies no lower bound on computing a general divisor scalar by another representation.
