# Shifted Gaussian pairs with zero integer determinant

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), for a fixed bound \(R\). Put \(H=n^{1/4}\), \(L=\lceil\log_2(n+1)\rceil\), and
\[
 M=4\lceil\sqrt n/4\rceil,\quad \ell(x,y)=x+My,\quad
 T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\quad
 B_0=I+T^{\mathsf T}T/n,\quad B=B_0/\sqrt{\det B_0}.
\]
Write \(\|v\|_B^2=v^{\mathsf T}Bv\). The Euclidean and \(B\)-norms are equivalent with absolute constants, \(T^2=nI\), and \(\|Tv\|_B=\sqrt n\|v\|_B\). For centers \(c,d\in\mathbb Q^2\), give integer pairs \((v,w)\) with \(\det(Tv,w)=0\) weight
\[
 W_c(v)W_d(w),\qquad W_c(v)=\exp(-\pi\|v-c\|_B^2/H^2).
\]
A proper label means that \(\gcd(\ell(v),n)\) or \(\gcd(\ell(w),n)\) is strictly between 1 and \(n\).

Two different shift sizes have explicit conclusions. The normalized law can be sampled in expected \(\exp(O_R(K^2))\operatorname{poly}(L+\text{center bits})\) bit work when the nearer of \(c,d\) has \(B\)-norm at most \(KH\). At distance of order \(H\sqrt L\) there is a constant public bank of center pairs for which some member has a proper label with probability at least \(1-n^{-2}\). The second conclusion is an occupancy and probability bound for the shifted law. At that distance the displayed exact sampling invoice is exponential in \(L\). [Centered determinant sampler and geometry](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

## Sampling at moderate shifts

For \(r\mid n\), put \(\Lambda_r=\{v:r\mid\ell(v)\}\) and \(E_r(c)=\sum_{v\in\Lambda_r}W_c(v)\). The lattice has determinant \(r\), and \(T\mathbb Z^2=\Lambda_n\). In particular the minimum nonzero length of \(\Lambda_n\) is at least \(c_0\sqrt n\) for an absolute \(c_0>0\). Write \(\lambda_r\) for the shortest nonzero Euclidean length in \(\Lambda_r\), and \(\lambda=\min(\lambda_p,\lambda_q)\). Gauss reduction gives \(\lambda_r^2\le 2r\) for \(r=p,q\), so \(\lambda\le C_R H\). For sufficiently large \(n\) each of these two shortest vectors has a proper label. Bounded exceptions can be factored directly.

A positive envelope for shifted lattice Gaussians suffices. In a Gauss-reduced basis \(b_1,b_2\) let \(b_2=\mu b_1+b_2^*\) with \(|\mu|\le1/2\). Pick an absolute rational \(c_1>0\) with \(\|v\|_B\ge c_1|v|\). Let \(\sigma_j=H/(c_1|b_j^*|)\), where \(b_1^*=b_1\). Choose powers of two \(U_j\) between \(\max(1,\sigma_j)\) and twice that value. Then \(\sigma_2/\sigma_1\le2/\sqrt3\). Write the center in basis coordinates \((a_1,a_2)\), and choose nearest integers \(a'_j\). Propose independent coefficients \(m_j=a'_j+U_j k_j+t_j\), with \(t_j\) uniform on \(0,\ldots,U_j-1\) and \(\Pr(k_j=k)=2^{-|k|}/3\) on \(\mathbb Z\). For the proposed point \(v\) set \(z=c_1|v-c|/H\). The sum \(\sum_j |m_j-a_j|/U_j\) is at most \(2z\), by Cauchy–Schwarz on the two orthogonal coordinates using \(|\mu|\sigma_2/\sigma_1\le1/\sqrt3\). Rounding the center and taking the two floors gives \(|k_1|+|k_2|\le3+2z\). Thus \(128U_1U_2\) times the proposal mass dominates \(W_c(v)\), since \(72\sup_{z\ge0}2^{2z}e^{-\pi z^2}<128\). This bound is independent of the center.

On \(\mathbb Z^2\) this envelope has mass \(O(H^2)\), while \(E_1(c)\gg H^2\) uniformly by summing over an integer square of side comparable to \(H\) about \(c\). On \(\Lambda_n\) its mass is \(O(1)\), since both reduced orthogonal lengths are of order \(\sqrt n\). On \(\Lambda_r\), \(r=p,q\), the lengths are \(\lambda_r,r/\lambda_r\), giving mass \(O_R(H/\lambda_r)\). All these conclusions also hold for the corresponding Gaussian masses as upper bounds.

First impose \(n\mid\det(Tv,w)\), equivalently \(n\mid\ell(v)\ell(w)\). Use public mass bounds for a finite mixture of proposal programs. The two endpoint programs draw the envelopes on \(\Lambda_n\times\mathbb Z^2\) and \(\mathbb Z^2\times\Lambda_n\) at the requested centers. Assign their intersection to the first program. Each bound is \(C_R H^2\). For each dyadic \(1\le D\le C_R H\), include two orientations of a program for \(D\le\lambda<2D\), each with bound \(C'_R H^2/D^2\). When selected, scan the \(O(D^2)\) integer vectors of length strictly between zero and \(2D\) by gcd. A valid bin must produce a factor, by the shortest-vector argument. Upon a split compute both shortest lengths exactly by planar reduction, rejecting a wrong bin. Use the product envelope on \(\Lambda_p\times\Lambda_q\) or its reversal, and exclude either vector in \(\Lambda_n\). These disjoint classes cover the modular condition. Retain a candidate with probability its two Gaussian weights divided by its proposal probability times the reciprocal of its program bound. Also require the actual integer determinant to vanish. Programs are selected in proportion to their bounds, so successful proposals have exactly the specified law. Use effective sufficiently large constants and round the bounds upwards to powers of two.

The sum of bounds is \(O_R(H^2)\). A \(D\)-program costs \(O(D^2\operatorname{poly}(L))\) once selected and is selected with probability \(O_R(D^{-2})\). All other bit work per attempt is polynomial in expectation. In particular the \(k_j\) have geometric tails, the basis and center arithmetic is rational apart from fixed-degree real scales, and squared comparisons determine \(U_j\). Compare a lazy uniform binary number to certified approximations of the acceptance probability. For \(b\) fractional bits an excessively negative log-weight is discarded with absolute error at most \(2^{-b}\), and ordinary fixed-precision exponential evaluation suffices in the remaining range. The needed precision has a geometric tail. This gives exact coins with polynomial expected bit cost. [Fixed-rank Gaussian computation and real-precision details](gaussian-determinant-frequencies-and-the-semiprime-projection.md)

If \(K=\min(\|c\|_B,\|d\|_B)/H\), at least one physical axis has mass \(\gg H^2e^{-\pi K^2}\). This proves the claimed total cost. The raw mass of all pairs with a proper label is \(O_R(H^2/\lambda^2)\) uniformly in the centers. Indeed the modular condition puts them in the two proper complementary classes or pairs of a proper vector with an element of \(\Lambda_n\). Apply the three uniform envelope bounds above. Thus the normalized proper-label probability is at most \(\min(1,C_R e^{\pi K^2}/\lambda^2)\). For fresh conditional draws from at most \(t\) adaptively chosen center pairs satisfying the same bound on \(K\), the union bound multiplies this estimate by \(t\). This statement tests the gcds of the returned labels.

## A finite bank of distant centers

Take \(K=C_R\lceil\sqrt L\rceil\) with a sufficiently large integer constant, and \(S=K\lceil H\rceil\). Choose all points \(e\) at mesh \(1/J\) on the four sides of \([-1,1]^2\), for a sufficiently large fixed integer \(J\). Set \(c\) by rounding \(S e\) in each coordinate and \(d\) by rounding \(Tc/M\) in each coordinate. These are public integer centers. Uniformly throughout the bank their \(B\)-lengths lie between \(c_2 S\) and \(C_2 S\) for absolute positive constants when \(n\) is sufficiently large. This follows from \(\|Tc\|_B=\sqrt n\|c\|_B\), \(\sqrt n\le M<\sqrt n+4\), and bounded rounding errors.

Take a shortest \(v_0\in\Lambda_p\setminus\{0\}\). It has length \(O_R(H)<p\). Its coordinate content is prime to \(p\), so division by that content stays in \(\Lambda_p\) and minimality gives a primitive vector. Also \(\gcd(\ell(v_0),n)=p\). The vector \(w_0=Tv_0/p\) is integral, has length \(O_R(H)\), and has label \(\ell(w_0)=q(v_0)_2\) with \((v_0)_2\) a unit modulo \(p\). Otherwise \(p\) divides both coordinates of \(v_0\). Thus \((v_0,w_0)\) is a proper pair of zero integer determinant.

Some \(e\) in the net is within Euclidean distance \(2/J\) of \(v_0/\|v_0\|_\infty\). For \(h=S/\|v_0\|_\infty\), take nearest integers \(k\) to \(h\) and \(l\) to \(ph/M\). They are positive for all sufficiently large \(n\) at fixed \(R\), since \(h\gg_R K\) and \(p/M\gg_R1\). Both are \(O_R(KH)<p\). Thus \(k v_0,l w_0\) retain their proper complementary labels. The rounding errors obey
\[
  \|c-kv_0\|_B+\|d-lw_0\|_B\le C S/J+C_R H .
\]
For the second term use \(T(hv_0)/M=(ph/M)w_0\) and the bounded norm of \(T/M\). Consequently this pair contributes raw mass at least \(\exp(-C'(K/J)^2-C'_R)\) in that member of the bank.

For every member, the mass of pairs with no proper label and determinant zero is at most the sum of the two axis masses and the mass with a nonzero vector in \(\Lambda_n\). The axes cost \(O(H^2 e^{-c_3K^2})\). Since \(S=o(\sqrt n)\), every nonzero \(\gamma\in\Lambda_n\) satisfies \(\|\gamma-c\|_B\ge\|\gamma\|_B/2\) for large \(n\), and likewise for \(d\). Summing by \(\Lambda_n=T\mathbb Z^2\) bounds the remaining mass by \(O(H^2e^{-c_4\sqrt n})\). First take \(J\) with \(C'/J^2<c_3/2\). Then take \(C_R\) large enough that the nonproper mass divided by the good member's proper lower bound is at most \(n^{-2}/|\text{bank}|\). Small inputs bounded in terms of \(R\) can be handled by trial division.

In particular, one normalized bank member reveals a factor with probability \(1-n^{-2}\) or better. Uniformly choosing a bank member and sampling its normalized law has success at least \((1-n^{-2})/|\text{bank}|\). If instead the joint raw measure on bank members and pairs is normalized just once, its total nonproper mass is at most \(n^{-2}\) times its proper mass. The latter distribution gives success at least \(1-n^{-2}\). These are distinct prescriptions for weighting the centers. The same geometry gives a constant probability of a good direction when the first direction is uniform on the unit circle and the second follows \(T\). For independent directions it suffices that both fall within fixed small arcs about the two proper rays, an event of positive probability depending only on \(R\).

## Coordinate-wise conditional updates

Start at \((0,0)\). In each step choose one vector and resample it conditional on the other, preserving integer determinant zero. Centers can change with the entire history. Suppose both current centers have \(B\)-norm at most \(K H\), with \(K H=o_R(\sqrt n)\), as in the distant bank. For at most \(t\) steps, the probability that a label gcd, a coordinate content gcd with \(n\), or a primitive-direction label gcd gives a proper factor is at most
\[
  t\left[\frac{C_R}{H\lambda}+e^{-c_R\sqrt n}\right].                \tag{3}
\]

If the fixed vector is zero, the fresh vector has the shifted Gaussian on \(\mathbb Z^2\). Any such factor requires the fresh vector to belong to \(\Lambda_p\) or \(\Lambda_q\), even if the coordinate content masks the primitive direction's proper label. The envelope bounds give probability \(O_R(1/(H\lambda))\). This upper bound may count zero as well.

If the fixed vector is nonzero, write its primitive direction as \(t_0\), up to sign. The allowed integers for the other vector are exactly \(j f(t_0)\), with
\[
     f(t_0)=Tt_0/g,\qquad
     g=\gcd((Tt_0)_1,(Tt_0)_2)=\gcd(\ell(t_0),n).
\]
Indeed the two coordinates of \(Tt_0\) generate the same gcd as \(\ell(t_0),n(t_0)_2\), and \(\ell(t_0)\) is coprime to \((t_0)_2\) by primitivity. The description works for updates of either vector since \(T^2=nI\). The direction \(f(t_0)\) is primitive, and its corresponding gcd is \(n/g\) since \(Tf(t_0)=(n/g)t_0\). Until a proper factor has been seen the only possible primitive types are therefore \(g=1,n\), and a nonzero conditional update exchanges them. In particular, a label gcd equal to all of \(n\) on a nonzero line creates no new primitive type. A multiplicity \(j\ne0\) can produce a proper gcd only if \(|j|\ge p\).

The conditional distribution of \(j\) is proportional to \(\exp(-\pi\|f(t_0)\|_B^2(j-\mu)^2/H^2)\), by projection of the new center onto this line. The absolute center \(|\mu|\le KH/\|f(t_0)\|_B\) is at most \(p/4\) for large \(n\), since nonzero integer directions have \(B\)-norm bounded below. Divide the upper tail by the weight at a nearest integer to \(\mu\). For \(|j|\ge p\) the squared-distance excess over this nearest site is at least \(j^2/4\). Summation gives probability at most \(\exp(-c_R\sqrt n)\), since \(p^2/H^2\gg_R\sqrt n\). Returning to zero simply restores the unconstrained update case. Conditional first-hit bounds and the union bound prove (3). The estimate applies to these coordinate updates and the specified gcd readouts. At the distant centers the general exact joint sampler above has expected-work bound \(\exp(O_R(L))\operatorname{poly}(L)\).
