# Residual-ideal concave parameter selection

This note selects energy coefficients from a supplied eligible parameter box. It does not construct a successful box on every input. The signed prime-panel receiver and fine polynomial-energy moments are existing sources. The extra property is that energy perturbations vanishing on every true pair make the unnormalized signed middle score concave in its parameters.

## Data, scores, and the successful-parameter condition

After primality and small-input preprocessing, let N≥9 be odd and composite, L=bitlen(N), B=2^L, and n=L+2. Use the folded physical domain
\[
 \mathcal D=\{(x,y)\in\mathbb Z^2:1\le x<B,\ x\text{ odd},\ 0\le y<4B\},
\]
optionally intersected with a supplied convex rational polygon and affine lattice coset. All sections are complete. Fix a rational ordinary polynomial p, allowing rational real and imaginary coefficients. Put v=(x−1)(y−1)p; clear a common denominator in its two real components. Then m=|v|² is integer-valued and at least one on its nonzero support. Degrees and heights are charged. Empty support is detected exactly. The numerator is fixed; a finite written list can be tried with its entire size charged.

Remove zero-width axes of the supplied rational parameter box and normalize it to u∈[−1,1]^r. The energies are
\[
 q_u(z)=q_{\rm ref}(z)+\sum_{j=1}^r u_j\psi_j(z),\qquad
 \psi_j(z)=(xy-N)R_j(z).                                  \tag{1}
\]
The reference q_ref incorporates the original box center, and the R_j include its halfwidths. Every q_u in the box must be eligible for the fine quasiconvex-polynomial-energy source on the real domain. A valid whole-box certificate is supplied or separately verified with its cost charged; checking only queried points is insufficient. A concrete convex cubic certificate appears below. Dimension zero uses the sole buffered score directly.

Choose t>2n distinct numerical primes, testing gcds with N first; a proper gcd is an output. Otherwise each prime is coprime to N. Define
\[
 A(z)=t^{-1}\sum_\ell 1_{xy\equiv N\pmod\ell},\quad
 \alpha=n/(4t),\quad
 \sigma_o=A-8\alpha,\quad \sigma_m=A-7\alpha,\quad
 \sigma_s=A-6\alpha.                                      \tag{2}
\]
Here |xy−N|<2^(2n). If a nonzero residual has k distinct prime divisors, then 2·3^(k−1)≤|xy−N|; using log₂3>3/2 and n≥2 gives k≤floor(3n/2). Thus false points have A≤6α, σ_m≤−α, and σ_s≤0. True points have A=1. All three scores have absolute value at most one. Set
\[
 G(u)=\sum_z m(z)e^{-q_u(z)},\qquad
 S_a(u)=\sum_z\sigma_a(z)m(z)e^{-q_u(z)}\quad(a=o,m,s).       \tag{3}
\]
Assume nonempty support, so G>0. The successful-parameter condition is the existence of u_* in the supplied box with S_o(u_*)≥0. The algorithm returns a verified proper factor if this holds. If it ends without a factor, it excludes this condition throughout the box. It can also find a factor when the condition is absent; no exact arbitrary transcendental sign decision is claimed.

## Concavity and actual fine queries

Every ψ_j vanishes on the true set. Therefore
\[
 S_m(u)=C_{\rm true}-\sum_{xy\ne N}b_z
 e^{-q_{\rm ref}(z)-u\cdot\psi(z)},\qquad
 b_z=-\sigma_m(z)m(z)\ge0.                               \tag{4}
\]
The unknown true contribution is constant in u. This proves concavity; it does not supply that contribution as an oracle. The actual gradient is
\[
 \partial_jS_m(u)=-\sum_z\sigma_m(z)m(z)\psi_j(z)e^{-q_u(z)}. \tag{5}
\]
For each prime ℓ, the agreement set is the union of ℓ−1 affine cosets x=a,y=N/a mod ℓ, a≠0. Intersect these with the supplied coset by integer linear algebra, and similarly with physical MSB-prefix rectangles. Thus (3) and (5) are acquired by fine signed polynomial moments on actual polygon/coset domains. The first t primes have total chart count O(t² log t); arbitrary supplied panels charge their actual sum of ℓ−1. Derivative calls add a factor r+1.

At each rational parameter query the source acquires exactly
\[
 \mu(u)=\min_{z:m(z)\ne0}q_u(z),\qquad
 1\le \widetilde G=e^{\mu(u)}G(u)\le|\mathcal D|\max m.       \tag{6}
\]
The upper bound has polynomial bit length. A derivative or clipped mark has support contained in m≠0, so its own minimum μ′ is at least μ. Translating its fine signed moment to the common scale uses only exp[−(μ′−μ)]≤1. Empty supports are exact; tiny multipliers can be discarded below the requested error. The common exp(−μ) is never expanded into a huge rational. Hence
\[
 f(u)=S_m(u)/G(u),\qquad g(u)=\nabla S_m(u)/G(u)             \tag{7}
\]
are acquired to prescribed absolute errors in polynomial bit work. Division is by the normalized denominator bounded below by one, never by the signed score. Coefficient/word-count guard bits are charged, but no numerical energy-range bound is required. Notice that g is not ∇f.

Compute a rational K≥1 bounding ||ψ(z)||₂ on the box by coefficient sums and coordinate bounds. Its logarithm has polynomial size. Under the law proportional to m exp(−q_u),
\[
 \nabla f=-\mathbb E[\sigma_m\psi]
 +\mathbb E[\sigma_m]\mathbb E[\psi],\qquad
 \|\nabla f\|_2\le2K.                                    \tag{8}
\]

## A cut or a factor

At a rational u inside the cube, acquire fhat with error at most α/8. If fhat≥−3α/8, then f≥−α/2, and
\[
 S_s(u)/G(u)=f(u)+\alpha\ge\alpha/2.                        \tag{9}
\]
This is a known margin for a score nonpositive at every false point. Apply the existing signed MSB-prefix descent at this fixed energy. There are at most 2n binary stages. All clipped sums use the same exp(−μ(u)) scale; (6) and (9) give a known positive starting value. Absolute errors of order α·2^(−2n), with a fixed extra constant factor, preserve positivity at the chosen leaf. Its proper mask is nonzero and xy=N; verify by division. This prices actual acquisition and descent, rather than assuming a true-word Gram.

Otherwise f(u)<−α/4. Let Kpos={w∈[−1,1]^r:S_m(w)>0}. Concavity implies, for every w∈Kpos,
\[
 g(u)\cdot(w-u)>\alpha/4.                                 \tag{10}
\]
Approximate each gradient coordinate within α/(32r). Since ||w−u||₁≤2r, the rational vector ghat satisfies
\[
 \widehat g(u)\cdot(w-u)>3\alpha/16.                        \tag{11}
\]
The central cut ghat·(w−u)≥0 retains Kpos. If ghat is zero, (11) certifies Kpos empty. Queries outside the cube get exact violated-coordinate cuts before any energy call. This separator comes from the actual residual-ideal identity (4), not from a generic membership-to-separation assumption.

## Known inradius, rational ellipsoid, and cost

If S_o(u_*)≥0, then f(u_*)≥α. Put
\[
 \rho=\alpha/(64Kr).                                      \tag{12}
\]
Clamp u_* into [−1+4ρ,1−4ρ]^r. The displacement is at most 4ρ√r. The radius-ρ ball around the clamped point is inside the cube, and all its points are within 5ρ√r of u_*. Equation (8) gives f≥α−10Kρ√r≥3α/4 there. Thus original success supplies a known positive inradius even at a parameter-box boundary; the center is not supplied.

Start a central-cut ellipsoid containing the cube, for example the radius-r ball for r≥1; dimension one can use interval bisection. Use the cuts above and outward rational rounding of updates. The standard finite-precision construction retains the cut half-ellipsoid and contracts volume by at least exp[−1/(8r)] per step. A cap
\[
 J=O\!\left(r^2\log(8r/\rho)\right)                        \tag{13}
\]
therefore makes its volume smaller than a radius-ρ ball, after enlarging the absolute constant for conservative rounding. A successful parameter forces the factor branch before this cap.

This is a rational algorithm: centers, shape matrices, and cuts use polynomially many bits in J,r, initial data, and the rational cut-height bounds. Matrix inversion, square-root approximation, and outward rounding are polynomial-bit operations. The normalized source requests O(log K+log r+log(1/α)) output bits beyond its polynomial coefficient/word-count guards. When Kpos is nonempty, (11) bounds a valid cut away from zero relative to the cube diameter; no division by an arbitrarily tiny gradient is hidden. The rational central-cut containment and volume analysis is given by Grötschel–Lovász–Schrijver, [*The ellipsoid method and its consequences in combinatorial optimization*, printed pp. 173–175](https://www.zib.de/userpage/groetschel/pubnew/paper/groetschellovaszschrijver1981a.pdf#page=5).

Total work is polynomial in the written domain, energy, and numerator data, numerical degrees, r, t, and log K, using the stated first-prime panel; other panels pay their actual chart inventory. This includes rational query heights, derivative and coset calls, and final prefix descent. Whole-box eligibility verification has its separate stated cost. A capped failure excludes all original-nonnegative parameters by the inradius/volume argument. It does not decide exact zeros of an arbitrary transcendental function.

## Checkable cubic instance and limitations

Consider
\[
 q_c=q_0+(xy-N)(c_0+c_1x+c_2y),                            \tag{14}
\]
with q_0 of degree at most three and a supplied rational coefficient box. The Hessian is a symmetric 2×2 matrix affine in physical x,y and separately affine in the parameters. Positive semidefiniteness at the four physical rectangle vertices and eight parameter-box vertices implies it throughout both boxes by successive convex combinations. These are 32 rational 2×2 PSD tests with binary heights charged. A supplied polygon instead uses its written vertices. This certifies convexity and hence source eligibility. It is a concrete sufficient certificate; the general r-dimensional theorem does not hide 2^r tests in polynomial work.

The scalar numerator stays fixed. A finite list costs its number of members. Taking a largest generalized eigenvalue over unknown coherent numerator coefficients does not automatically preserve concavity and is not included. Energy directions not vanishing on true words, arbitrary moving centers, and uncharged eligibility tests are also outside this theorem. Isolation is unnecessary for (4): every true contribution is constant at once, although an already supplied AP-isolated domain is allowed.

The original threshold may be nonnegative, including equality, because the middle/safe thresholds supply known slack. The algorithm selects coefficients by actual computed cuts. All-input factoring would additionally require an affordable construction of an eligible region containing an original-successful energy; this note does not prove that existence statement.

Sources: [fine moments and exact support minima for quasiconvex polynomial energies](../fine-moments-of-quasiconvex-polynomial-energies.md); [computable folded-digit bank selection and signed prime-panel descent](computable-bank-selection-on-the-folded-digit-rectangle.md); [prime-residue isolation preserving the fine Gaussian source](prime-residue-isolation-preserving-fine-gaussian-sums.md). The signed-score receiver, moment acquisition, and ellipsoid method are credited to these sources. The present reduction uses residual-ideal concavity together with a normalized, buffered parameter search.
