# Damping required by a heat filter with arbitrary phases

Let \(q\ge1\) be an integer. A list of \(k\ge1\) complex heat nodes has progression responses
\[
     F_j=\sum_{i=1}^k c_i\lambda_i^j,\qquad
     \lambda_i=\exp(-u_i+i\phi_i),\qquad u_i=q\,\Re t_i\ge0 .
\]
Here the \(t_i\) are finite, the phases are arbitrary real numbers, and the coefficients are arbitrary complex numbers. Suppose \(|F_0|\ge3/4\) and \(|F_j|\le\epsilon\) for \(1\le j\le J\), with \(0<\epsilon<1\). Write \(D=\lceil k\log(2k)\rceil\) with natural logarithms. If \(J\ge kD\), then
\[
       \sum_i u_i\ \ge\
       \log\frac{3/4}{e^2\epsilon\sqrt{kD+1}}.                 \tag{1}
\]
This tests a finite set of progression sites and uses no coefficient-height or precision assumption. Repeated nodes and undamped nodes are allowed in the algebraic statement.

## A polynomial vanishing at the nodes

Put \(s=e^{-1/k}\) and form the degree-at-most-\(kD\) polynomial
\[
   G(z)=\prod_{i=1}^k\left[s(z-\lambda_i)
                   \sum_{j=0}^{D-1}(s^2\overline{\lambda_i}z)^j\right].
\]
It vanishes at every \(\lambda_i\), and \(|G(0)|=\exp(-1-\sum_i u_i)\). On \(|z|\le1\), the quotient
\[
  \frac{s(z-\lambda_i)}{1-s^2\overline{\lambda_i}z}
\]
has modulus at most one. Indeed, with \(w=sz,\ a=s\lambda_i\) the difference \(|1-\bar a w|^2-|w-a|^2=(1-|a|^2)(1-|w|^2)\) is nonnegative. The finite geometric sum multiplies this quotient by \(1-(s^2\overline{\lambda_i}z)^D\). Consequently
\[
    \sup_{|z|\le1}|G(z)|\le(1+s^{2D})^k\le e ,
\]
using \(s^{2D}\le(2k)^{-2}\). Write \(G(z)=\sum g_jz^j\). Parseval on the unit circle and Cauchy–Schwarz give \(\sum |g_j|\le e\sqrt{kD+1}\). Summing \(c_iG(\lambda_i)=0\) over the nodes yields
\[
       \tfrac34 e^{-1-\sum_i u_i}\le |g_0F_0|
          \le\epsilon\sum_{j=1}^{kD}|g_j|
          \le e\epsilon\sqrt{kD+1},
\]
which proves (1). The polynomial certifies the inequality even when its coefficients are never computed.

## The common-cusp cutoff

Consider the ordinary heat reading \(\sum_{n\equiv r\pmod q}\sigma_1(n)e^{-t n}\) at \(\Re t>0\). After multiplying by \(e^{rt}\), its amplitude at \(n=r+jq\) is \(e^{-jq t}\). A full divisor sum with the weight-two Eisenstein transformation uses all additive frequencies \(a/q\) of the residue projector. Suppose the evaluator chooses one rational base cusp \(A/C\) in lowest terms for this node, translating that same cusp by \(a/q\) for every frequency. Some translated cusp has exact denominator \(P=\operatorname{lcm}(C,q)\). To see this, put its numerator over \(P\) in the form \(AP/C+aP/q\). At a prime dividing \(P/q\) the first term is a unit. At every other prime dividing \(P\), the step \(P/q\) is a unit and the prime divides \(q\), so choose \(a\) to avoid the one forbidden residue. The Chinese remainder theorem gives a simultaneous choice modulo \(q\). The case \(P=1\) is immediate.

Let \(y=\Re t/(2\pi)\), and let \(\xi\) be the real discrepancy between the node's phase in turns and the chosen base cusp, using the sign appropriate to the heat exponential. At a translated cusp of denominator \(d\), the transformed imaginary part is \(y/[d^2(\xi^2+y^2)]\), by the fractional linear transformation formula. The dual exponential therefore has decay length \(d^2(\xi^2+y^2)/(2\pi y)\). At the denominator \(P\) this is at least \(q^2\Re t/(4\pi^2)\). A direct evaluator charging a cutoff of at least one decay length there incurs this scale even before extra accuracy and coefficient guards. The formula also applies if one common cutoff is charged at every written node. [Eisenstein cusp formula and simultaneous twists](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive)

Suppose now \(J\ge q\) and \(\epsilon\le C_0/q\) for a fixed \(C_0>0\). For sufficiently large \(q\) the list either has \(k=\Omega(\sqrt{q/\log(2q)})\), or its separately charged cutoffs obey \(\sum_i q^2\Re t_i=\Omega(q\log q)\). Indeed \(kD>q\) implies the node-count alternative. When \(kD\le q\), (1) has right side at least \(\frac12\log q-O_{C_0}(1)\). A single cutoff stored or processed only once is forced by this argument to have length at least a constant times \(q\sum_i u_i/k\). An additional factor \(k\) requires a per-node charge. Individually selected cusps for different additive frequencies, exact zeros, Hecke simplifications and joint contractions require their own analysis.

For \(1\le r<q\), a bound \(C_0\) on \(\sum_{j\ge1}\sigma_1(r+jq)|F_j|\) implies the required pointwise bound on all positive offsets. On a finite square \(1\le x,y\le B\) with mark \(x\), the physical site \((r+jq,1)\) gives the same implication for \(j\le\lfloor(B-r)/q\rfloor\). Invoking the \(J\ge q\) consequence from that row alone requires \(B\ge r+q^2\). An absolute-weight certificate supports these deductions even for complex coefficients. A small signed aggregate can arise through cancellations and supplies no such individual estimates. The conclusions concern the written lists and direct cutoffs above. [Positive-time precision bound and physical support](positive-heat-filters-on-a-divisor-progression.md#when-the-hypotheses-come-from-divisor-weights)
