# Listing outside bits from approximate symmetric matrix actions

Suppose a written affine chart over \(\mathbf F_2\) gives the bits of two positive integers \(X,Y\) of width at most \(L\). We seek a short list containing the outside bits of every divisor \(X\) on that chart with \(XY=N\). This note gives a classical enumeration algorithm and an explicit way to certify its input error. The matrix relations can have a nonzero error even on the true assignments.

## Obtaining a uniform error certificate

Write \(\chi_v(w)=(-1)^{v\cdot w}\). Form the exact integer Walsh coefficients of \(F=4(XY-N)\) from the affine readouts. Each operand has at most \(L+1\) frequencies, so the product has at most \((L+1)^2+1\). Fix \(r\ge1\) written character features \(b_j=\chi_{v_j}\) and \(m\) requested character signs \(\chi_i\). Restore the known affine bit constants on output. Supply real symmetric rational matrices \(M_i\) and written rational Walsh polynomials \(G_{ij}\). Compute
\[
\delta_{ij}=\big\|\widehat{\chi_i b_j-(M_i b)_j-G_{ij}F}\big\|_1,\qquad
T=\frac1r\sum_{i,j}\delta_{ij}^2 .
\]
Combine all coincident frequencies before taking absolute values. Construct the full sums of the multiplier supports with the support of \(F\), including frequencies outside the feature list. All coefficients and frequency labels are explicit. On any true assignment \(F(w)=0\), \(x=b(w)/\sqrt r\) is a unit vector and
\[
\sum_i\|(M_i-\chi_i(w)I)x\|^2\le T.
\]
For prescribed rational row budgets, one can also *find* \(M_i,G_{ij}\) on fixed written supports by rational linear feasibility. Use both linear inequalities for each absolute coefficient, sum their bounds per row, and impose matrix symmetry as linear equalities. Standard rational linear programming prices feasibility and a solution in polynomial bit work in the full written program. Budgets and dictionaries chosen by a separate search incur its cost. The counting results below also apply to any other valid uniform squared-error certificate.

## A classical prefix test

For each sign prefix \(\sigma\) of length \(k\), set \(H_\sigma=\sum_{i\le k}(M_i-\sigma_i I)^2\). Retain the prefix exactly when \(H_\sigma-TI\) fails strict positive definiteness. A true point's vector certifies retention at every depth. Children add a positive semidefinite matrix, so pruning a prefix prunes all its descendants. Exact rational elimination or Sylvester's leading-minor criterion handles equality. All matrix additions, products and tests have polynomial bit cost in the written input and \(m\). Rebuilding from the original matrices or using a common denominator gives polynomial intermediate heights. At depth \(k+1\) there are at most twice as many tests as retained parents.

Two bounds on the number \(K_k\) of retained prefixes hold at every depth:
\[
K_k\le r\exp(2T+e^{-4})(k+1)^{T/4},\qquad
K_k\le r\left(\frac{1+T/2}{1-T/2}\right)^2\quad(0\le T<2).
\]
For fixed total squared error, the number of retained prefixes is polynomial in the number of requested bits and linear in the feature count. The bit cost also includes the rational matrix test at every attempted prefix. If the error is bounded strictly below two by a fixed margin, the second count is independent of depth. Both results allow noncommuting matrices.

For the first bound let \(s\ge2\). The Golden–Thompson trace inequality applied separately to each child gives
\[
\sum_{\pm}\operatorname{tr}\exp[-s(H_\sigma+(M_{k+1}\mp I)^2)]
\le c(s)\operatorname{tr}\exp(-sH_\sigma),
\]
where \(c(s)=\sup_a(e^{-s(a-1)^2}+e^{-s(a+1)^2})\). Indeed the sum of the two local exponential matrices is at most \(c(s)I\) by the spectral theorem. For \(a\ge1-1/s\) the farther term is at most \(e^{4-4s}\) and the other at most one. For \(0\le a\le1-1/s\) their sum is at most \(e^{-1/s}+e^{-s}\le1\), since \(1-e^{-1/s}\ge1/(s+1)\ge e^{-s}\). Symmetry handles \(a<0\). Sum over the entire tree to bound the total trace at depth \(k\) by \(r c(s)^k\). Every retained prefix contributes at least \(e^{-sT}\). Set \(s=2+\log(k+1)/4\) to obtain the first displayed count. For \(r=1\), \(M_i=1\) and \(T=4j\) with fixed nonnegative integer \(j\), the retained words have at most \(j\) minus signs. Their number grows as \(k^j\). This attains the exponent for those budgets in the matrix test. [Forrester and Thompson on the Golden–Thompson inequality](https://arxiv.org/abs/1408.2008)

For the second bound define complementary positive contractions
\[
E_i^\pm=(I\pm M_i)^2[2(I+M_i^2)]^{-1}.
\]
With \(Vx=(x,0)\), realize them on the same doubled real space as complementary projections. For \(E=E_i^+\), take the positive-sign projection with diagonal blocks \(E,I-E\) and both off-diagonal blocks \(\sqrt{E(I-E)}\). Take its complement for the other sign. Then \(V^*P_i^\pm V=E_i^\pm\). For a retained word there exists a unit \(x\) with \(x^*H_\sigma x\le T\). The sum of the wrong-projection probabilities at the initial vector \(v=Vx\) is at most \(t=T/2\), since \(E_i^{-\sigma_i}\preceq(M_i-\sigma_i I)^2/2\).

Write \(v_0=v,\ v_i=P_i^{\sigma_i}v_{i-1}\), \(z=\|v_k\|\). Telescoping \(1-\langle v,v_k\rangle\) gives the sum of the inner products of the wrong projections of \(v\) and \(v_{i-1}\). By Cauchy–Schwarz and the squared-norm drops, \(1-z\le\sqrt{t(1-z^2)}\). Hence \(z\ge(1-t)/(1+t)\) for \(t<1\). With \(K_\sigma'=P_k^{\sigma_k}\cdots P_1^{\sigma_1}\), the compressed positive operators \(V^*(K_\sigma')^*K_\sigma' V\) over all sign words sum to \(I_r\). Each retained word contributes trace at least \(z^2\) using its own witness. This proves the second count. Both the dilation and the heat-trace argument are used only to bound the work of the rational prefix test. [O'Donnell and Venkateswaran on sequential projection bounds](https://arxiv.org/abs/2103.07827)

## A strict gain with fixed supports

Take \(X=3+2^a u+4v,\ Y=5,\ N=15\) for independent bits \(u,v\) and \(a\ge4\). The only feature is one, the only multiplier frequency is zero, and the requested sign is \(\chi_u\). Here \(F=20(2^a u+4v)\). With \(M=1,\ G=-1/(10\cdot2^a)\), the residual equals \(8v/2^a\), whose Walsh coefficient norm is \(8/2^a\). The test retains exactly the positive sign. An exact relation with the same supports would have to cancel the nonzero \(v\)-coefficient with a constant multiple of \(F\), forcing that multiple to zero and leaving the \(u\)-coefficient. This example establishes a difference between exact and approximate certification for the specified features. It has explicit operands.

## Completing a divisor

For an odd \(N\) of bit length \(L\) and a divisor of exact length \(\alpha\), choose a contiguous window of \(\lfloor(\alpha-1)^2/L\rfloor\) unknown bits. Each retained outside pattern can be completed and checked in polynomial bit work by the small-root receiver. Charge every attempted length, dictionary, prefix, outside pattern and unsuccessful completion. If the total dictionary and certificate construction and the resulting search meet \(\exp(O(Q_N))\) work, \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), this gives a factor on any qualifying member containing a proper pair. A randomized acquisition needs a joint per-input cost and verified-success bound. The theorem here gives a checkable condition. Whether actual multiplication inputs admit a suitable construction at that cost remains open. [Exact outside-bit lists](full-product-relations-and-outside-bit-lists.md) · [Small-root completion and its uniform bit cost](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)
