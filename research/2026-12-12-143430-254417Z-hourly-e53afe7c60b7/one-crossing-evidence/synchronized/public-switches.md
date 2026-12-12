# Public switches of the ternary-front cutoff on a semiprime

Alexander Kolpakov — Thanksgiving 2026

Let n=pq for distinct odd primes different from 3, L=bitlength(n), D=3ᵃ, and L⁸≤S=n/D<3L⁸. Suppose min(p,q)>100L⁸. The following exact comparator uses only n,D and four public primes. Fix normalized addresses x=ℓ/S in [1/1024,1/4]. For an admissible prime ℓ coprime to 3n, its measured height is

    2J(nDℓ) = min_{e|nD} (nD/e + ℓe).

Between primes consider the real envelope given by the same right side. This definition permits branch comparisons at rational points and at integer powers of three. At a composite abscissa the real envelope is the object being evaluated.

## Where the envelope changes its minimizing line

Write C=nD and t=√(C/ℓ)=D/√x. One has 2D≤t≤32D. The objective equals 2√(Cℓ) cosh(log(e/t)), so it suffices to minimize absolute logarithmic distance. In each of the infinite sequences p·3ʲ and q·3ʲ, j∈ℤ, a nearest point e to t in that distance has t/√3≤e≤√3t. This puts e between 2D/√3 and 32√3D. For either native label d, the inequalities d≤n/min(p,q)<.03D and d≥min(p,q)>32√3 imply d<e<dD. Hence every nearest point of each infinite sequence belongs to the legitimate finite sequence with 0<j<a.

For any such nearest mixed point the two operands have size at most √(3x)n≤√3 n/2<n. Pure choices e|D give C/e≥n, and choices n|e give ℓe≥n since ℓ>1 for sufficiently large inputs. A pure pair has an operand at least n while its two operands have the same product as the closer mixed pair. The strict monotonicity of the larger operand, or of the hyperbolic cosine, in absolute log displacement excludes pure minimizers. Therefore throughout the interval the minimizers can be determined from precisely the two unrestricted geometric sequences.

Their logarithms form two disjoint arithmetic progressions of step log 3, since p/q is not an integral power of 3. In increasing order their labels alternate and every second element is the first multiplied by 3. For two adjacent e<e′ the midpoint in the logarithmic metric occurs at ℓ=C/(ee′). Their product has the form n·3ᵐ, so each switch has prime-coordinate abscissa 3^(a−m). Between two successive adjacent pairs the product increases by exactly a factor 3. As the two infinite sequences have no finite endpoint, these switches are exactly the integer powers of 3 in the stated band. At a switch two distinct mixed lines minimize. At all other abscissae there is a unique line.

## Prices and signs

Index the open periods as 3ⁱ<ℓ<3^(i+1). Denote their active slopes by Eᵢ, meaning that the extrapolated height at any interrogation point y is C/Eᵢ+yEᵢ. As the address increases, Eᵢ strictly decreases. EᵢEᵢ₊₁=C/3^(i+1), and Eᵢ₊₂=Eᵢ/3. The same identities apply to clipped edge periods by extending the two infinite grids, whose active lines agree with the finite envelope throughout the band.

For two prime samples in each of periods i<j, the secants are exactly those two lines. Their native labels differ if and only if j−i is odd. In that case the physical crossing in prime-coordinate units is

    C/(EᵢEⱼ) = 3^((i+j+1)/2).

The exact sign of the first extrapolated line minus the second at any public rational y is the sign of y minus that integer power of 3. For a normalized interrogation point z substitute y=Sz. Prime samples and interrogations need no native factors. Rational comparisons, integer powering and period indexing take polynomial bit work. For two segments from the same open period the extrapolated difference is identically zero. When two distinct periods have even index separation, the native labels agree and Eⱼ=Eᵢ/3^((j−i)/2); their crossing still contains the unknown Eᵢ².

## Fixed finite check

The synchronized sampler team derived the ternary-front scale identity. The present check isolates its semiprime orientation consequence. The preceding first-cutoff secant theorem supplies the measurement convention. [Source](https://github.com/sashakolpakov/wimmelbilder/blob/fabd8cf8503e0b2cd55a9b2b98bd93cb637d12a0/research/2026-12-12-140238-380371Z-hourly-c5cb2580b5a6/factor-recovery-from-comparisons-of-first-cutoff-secants.md).

The standalone switch_check.py first predicts switches, orientation bits and signed comparisons from the public input, then opens the separate grading file and computes each envelope by divisor enumeration. On the 239-bit fixture the interval [1/64,3/16] meets four periods. Its four opposite-label pairs gave 28 correct signs, including four exact ties. The larger interval [1/1024,1/4] meets six periods. Its nine opposite-label pairs gave 63 correct signs, including nine exact ties, with index differences 1, 3 and 5. These ranges overlap; their totals describe two separate checks. All four rational band endpoints and all interior real-envelope switches passed. The enumeration uses the supplied factors only for grading. Run python3 -B switch_check.py from this folder with python-flint available.
