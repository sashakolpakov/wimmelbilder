# Rational additive operand marks in a divisor heat bump

Write \(e(t)=\exp(2\pi i t)\). Let \(M=dH\), where \(H\) is a power of three between fixed positive multiples of \(\sqrt N\), \(d\ge1\) is numerically charged, and \((N,M)=1\). Supply rational frequencies \(\alpha,\beta\) and rational \(\lambda,\mu\), and put \(L_*=1+|\lambda|+|\mu|\). Take \(h=\log(2)/N\), \(w(n)=[4e^{-hn}(1-e^{-hn})]^K\), and \(K\ge C(p+\log(2N L_*))\) for absolute output error \(2^{-p}\), with \(C\) sufficiently large depending only on the fixed multiples. Consider the complex value
\[
 \sum_{\substack{x,y\ge1\\xy\equiv N\bmod M}}
          (\lambda x+\mu y)w(xy)e(\alpha x+\beta y).                    \tag{1}
\]
The following cost applies even when the denominators of the two written frequencies are much larger than \(M\). For \(\theta=\alpha,\beta\), reduce \(\theta\) modulo one, and write \(M\theta=v_\theta+\epsilon_\theta\) with \(v_\theta\) a nearest integer, breaking a tie either way. Set
\[
 C_\theta=M/(v_\theta,M),\qquad
 D_\theta=\min\{C_\theta,\ 1/|\epsilon_\theta|\},
\]
with \(1/0=+\infty\). Then (1) is computable in deterministic bit work polynomial in \(d,K,p,\log(2N),D_\alpha+D_\beta\) and the written mark and frequency lengths. In particular both distances \(\|M\theta\|\ge\delta>0\) suffice at cost polynomial in \(1/\delta\). In a nearest-mode cell with small \(C_\theta\) the same algorithm covers arbitrarily small detunings and its exact resonant point. The choice can differ between the two axes.

## Compact windows at arbitrary frequencies

On any compact window satisfying the polynomial, seam and transition-width hypotheses of the balanced-window theorem, a factor \(e(\alpha x+\beta y)\) costs only polynomially many additional bits in the two frequency lengths. Indeed the complete finite sum on the graph modulo \(M\) remains \({\rm Kl}_M(u,Nv)\), while the integral is now \(\widehat F(u/M-\alpha,v/M-\beta)\). Center the two Fourier cutoffs at \(M\alpha,M\beta\). The envelope and integral tail bounds on each translated integer grid are uniform in its fractional offset, with an absolute adjustment of the cutoff constants. The rational frequencies occurring in the retained polynomial moments include these offsets, so the logarithmic guard for a small nonzero frequency charges their written bit lengths. Integer indices near the new centers cost only their bit lengths. The same argument works if the base compact theorem already uses operand masks and period \(P\), by centering at \(P\alpha,P\beta\) and using that theorem's masked finite sums. [Fine balanced windows on the modular product graph](fine-balanced-windows-on-the-modular-product-graph.md)

## From compact to unrestricted operands

In each axis choose the cheaper rule defining \(D_\theta\). Call the \(1/|\epsilon_\theta|\) rule omission and the \(C_\theta\) rule retention. Set \(\gamma\) to the minimum of 1 and all detunings \(|\epsilon_\theta|\) in omission axes. In particular \(\gamma=1\) when both axes use retention. Use
\[
               A=\left\lfloor\frac{\gamma N}{2MK}\right\rfloor,\qquad
               B=\left\lceil 2C_1N/A\right\rceil                       \tag{2}
\]
with \(B\) needed only for \(A\ge2\) and \(C_1\) a sufficiently large fixed constant. When \(A<2\), \(N=O((dK/\gamma)^2)\). Directly enumerate \(xy\le C_1N\) and use \(\sum_{n>C_1N}L_* n^2 4^K e^{-hKn}<2^{-p-5}\). This uses the numerical \(1/\gamma\le1+D_\alpha+D_\beta\).

For \(A\ge2\), let \(\chi\) be the polynomial step rising from zero at \(A/2\) to one at \(A\), and \(\theta_+\) the corresponding falling step from one at \(B\) to zero at \(2B\). Use the tensor product of \(\chi\theta_+\) on the two axes. Here \(M/A,\ B/A,\ B^2/N\) are polynomial in \(d,K,1/\gamma\). The product-weight approximation and ramp degree in the compact theorem price the joint sum with these gates and arbitrary frequencies to \(2^{-p-O(1)}\). The mark and site count are bounded by \(2L_*B(2+2B)^2\). The logarithm of this bound, the requested bits, and the logarithms of the numerical degree and width parameters suffice to choose the seam order.

Omitting both upper gates now costs less than \(2^{-p-5}\), since on the omitted support \(xy> AB/2\ge C_1N\). Add two one-axis sums, with respective multipliers \(T(x)=1-\chi(x)\) and \(T(y)=1-\chi(y)\). Each other operand runs over the whole positive half-line. Their common small-square correction has absolute size at most \(L_*A^3(4hA^2)^K<2^{-p-5}\). This procedure also computes the hard restriction \(x,y>A\) at the cutoff (2) if one subtracts instead the one-axis sums with multiplier \(T(x)=\chi(x){\bf1}_{x\le A}\) or its transpose. The three small-square terms are bounded by three times the same estimate. These identities hold with the complex mark because \(|e|=1\). [Collar identities and exact boundary ownership](individual-operand-residues-in-a-positive-divisor-heat-bump.md#exact-lower-endpoints-and-the-two-small-operand-sums)

## The detuned small-axis integral

Use \(I(\nu)=\int_0^\infty w(t)e(-\nu t)\,dt\), and \(I_1\) with an extra factor \(t\). For \(x\le A\), \((x,M)=1\), let \(y_x=N x^{-1}\bmod M\). Poisson summation on \(y=y_x\bmod M\) gives the exact row
\[
 \frac{T(x)e(\alpha x)}{M}
 \sum_{l\in\mathbb Z}e(l y_x/M)
 \left[\lambda I\!\left(\frac{l-M\beta}{Mx}\right)
       +\frac{\mu}{x^2}I_1\!\left(\frac{l-M\beta}{Mx}\right)\right].   \tag{3}
\]
The beta-product formula gives \(I(\nu)/I(0)=\prod_{j=K}^{2K}j/(j+2\pi i\nu/h)\) and \(I_1(\nu)=I(\nu)h^{-1}\sum_{j=K}^{2K}(j+2\pi i\nu/h)^{-1}\). Thus \(I(0)\ll N,\ |I_1(\nu)|\ll N |I(\nu)|\) on the real axis. The extension by zero at \(t\le0\) has matching derivatives through order \(K-1\). [Fourier transforms on the positive row](bulk-subtraction-of-small-factors-in-a-positive-heat-bump.md#poisson-summation-on-the-smaller-operand)

For \(l\ne M\beta\) the bound on each normalized transform of \(w\) is
\[
 \frac{|I((l-M\beta)/(Mx))|}{I(0)}
 \ \le\ \min\left(1,\left[\frac{\gamma\log2}{2\pi|l-M\beta|}\right]^{K+1}\right).
\]
Dropping all modes except \(v_\beta\) therefore costs \(O(4^{-K})\) times the zero-frequency envelope, uniformly even at half-integer centers. Indeed the first unretained distance is at least \(1/2\), subsequent distances grow along both integer rays, and \(\log(2)/\pi<1/4\). Under the omission rule \(\gamma\le|\epsilon_\beta|\), so the nearest mode can be dropped at the same cost. Summing the dropped terms in both axes gives \(O(L_*N^2 4^{-K})\). In the doubly nonresonant omission case this completes the calculation.

Under retention, write \(v=v_\beta,\ \epsilon=\epsilon_\beta,\ g=(v,M),\ C_\beta=M/g\). At \(l=v\) the inverse phase is \(e((v/g)N x^{-1}/C_\beta)\), interpreted as one at \(C_\beta=1\). List the unit classes modulo \(C_\beta\) and enforce \((x,M)=1\) by Möbius inversion over divisors of \(M\). Trial division of the numerical \(d\) supplies the factorization, and there are at most \(\tau(d)(1+\log_3 H)\) divisors. Every compatible intersection is a known progression with constant inverse phase. The remaining oscillation \(e(\alpha x)\) is linear with the original rational frequency.

Put \(b_j=-2\pi\epsilon/(Mh j)\). As functions of positive real \(x\), the normalized nearest integral is \(\prod_{j=K}^{2K} x/(x+i b_j)\). Its first marked moment has the additional multiplier \(h^{-1}\sum_{j=K}^{2K}x/[j(x+i b_j)]\). On every disk \(|x-3u/2|\le 3u/4,\ u\ge1\), one has \(\Re x\ge3u/4\) and \(|x|\le9u/4\). Each factor is bounded by 3, including when \(\epsilon=0\). The factor \(x^{-2}\) is bounded there as well. Hence these expressions have analytic bounds \(O(N^2 3^{K+2})\) before the written mark. On the dyadic panel \([u,2u]\) the Taylor radius ratio is at most \(2/3\). A degree \(O(K+p+\log(2NL_*d C_\beta))\) approximates the row envelope with the additional guards for the number of sites, divisors and residue classes. The real gate \(T\), bounded by one, is multiplied in exactly on its owned pieces after this approximation.

The Taylor coefficients can be computed by products and divisions of truncated power series in \((x-3u/2)/u\). Each divisor has constant term of modulus at least \(3/2\) after scaling by \(u\); the input parameters \(b_j/u\) have polynomial bit length to any specified absolute precision. The series inversions are geometric and their coefficient guards and product guards are polynomial in the degree, \(K\), and the written sizes. Each progression then requires finite sums of powers times \(e(\alpha x)\). For ratio \(z=e(\alpha\,\mathrm{step})=1\) these are polynomial power sums. Otherwise apply \((z\,d/dz)^j\) to the finite geometric sum through the required degree. If \(D\) is the written denominator of \(\alpha\), \(|1-z|\ge c/D\); all exponents can be reduced modulo \(D\). The growth of logarithmic precision from the denominator powers, derivatives and interval endpoints is polynomial. Thus retention charges \(C_\beta\) and the written frequency lengths, uniformly in \(\epsilon\). Interchange \(\alpha,\beta\) and \(\lambda,\mu\) for the \(y\)-small axis. Choosing fixed additional output guards across the compact, small-axis and tail estimates proves the claim for (1).

## Two high-conductor real readings

Suppose first \(\beta=v/M,\ \|M\alpha\|\ge\delta>0,\ \mu=0\). The **uncut real part** of (1) costs polynomial work in \(1/\delta\) and the other original parameters, independently of \(C_\beta\). Use \(A=\lfloor\delta N/(2MK)\rfloor\) with \(0<\delta\le1/2\). In the \(y\)-small axis omit all modes. In the \(x\)-small axis only \(l=v\) matters, and its envelope is the constant \(\lambda I(0)/M\) times \(1-\chi(x)\). Reflect the positive units to both signs. The real part of the resulting phase sum equals half the full signed-axis sum with the even compact envelope \(1-\chi(|x|)\). Indeed the character \(e(\alpha x+v N x^{-1}/M)\) conjugates under \(x\mapsto-x\). For \(M>1\) there is no unit at zero; \(M=1\) has bounded \(N\) here. One-dimensional Poisson summation of the even compact envelope, shifted by the rational \(\alpha\), uses the same Markov bound and polynomial moments as the compact theorem. Its coefficient at frequency \(u/M\) is \({\rm Kl}_M(u,vN)\). The minimum transition width is \(A/2\), so the inventory costs polynomially in \(M/A\) and the required degree. The transposed statement holds for \(\lambda=0\).

There is a second uncut real reading for arbitrary integers \(u,v\), with both frequencies exactly resonant. Set \(D_M(x)=1-\cos(2\pi x/M)\), and multiply the summand in (1) at \((\alpha,\beta)=(u/M,v/M)\) by the nonnegative taper \(D_M(x)D_M(y)\). Its real part is computable with polynomial work in the original parameters and just the bit lengths of \(u,v\). Choose \(\gamma=1\) in (2). The compact term uses the at most nine shifts from expanding the two cosines. In the \(x\)-small term leave \(D_M(x)\) intact and expand only \(D_M(y)\). For each resulting \(v+j\), \(j=-1,0,1\), the only retained mode is that same integer. Its inverse phase is \(e((v+j)N x^{-1}/M)\); the common envelope, including the small-axis gate, is
\[
   \frac{1-\chi(x)}{M}\left[\lambda I(0)D_M(x)
              +\mu I_1(0)\frac{D_M(x)}{x^2}\right].
\]
Both factors in brackets extend to even entire functions with the removable value \(D_M(x)/x^2=2\pi^2/M^2\) at zero. On \([-A,A]\), \(A/M=O(1)\). The cosine Taylor series, with the two powers removed in the quotient, therefore gives a common even polynomial approximant of degree \(O(p+\log(2N L_*d)+1)\) with enough uniform guard for the mark, site count and beta moments. The even small-axis gate has matching jets, including the outer seams and the constant neighborhood of zero. The same one-dimensional complete-sum calculation then gives twice the desired real positive-axis reading before division by two. Transposing the axes finishes the second correction. The higher aliases and the compact and small-square errors are bounded as before since \(0\le D_M\le2\). At \(M=1\) the taper vanishes on every integer.

These last two formulas use a smooth uncut correction, reflection of a real cosine, and in the doubly resonant case a specified taper. The main complex theorem applies to the original untapered observable with its displayed detuning or effective-conductor costs. All of these measurements include products in the entire congruence class \(N\bmod M\).
