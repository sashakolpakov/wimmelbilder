# Independent torsors and a bilinear abscissa section

At 128 odd depths, moving both coordinates gave three proper section hits on the first 24 original controls. The same-index diagonal gave zero. A comparator using ordinary square residues split nine of the same inputs, including all three native hits. On each large panel the actual trajectories and the comparator both split 0/28. The primary run used only the decimal modulus in a child process denied access to the research directory and the network. [Frozen input list and source digests](torsor-tensor-bilinear-freeze.json) · [Section worker](torsor-tensor-bilinear.py) · [Primary output](torsor-tensor-bilinear-rows.jsonl) · [Original 72-control output](torsor-tensor-bilinear-g72-rows.jsonl)

For seed i, the initial elliptic abscissa is 4 bᵢ x₀². The curve has equation y²=x³+Ax²+Cx and rational two-torsion at (0,0). On a nonzero finite chart the map from a point to the square class of its abscissa is a homomorphism, so all its odd multiples retain the original class. We used M=lcm(1,3,…,255), taking the abscissas of [(2j+1)M]Zᵢ for j from 0 to 127. Each of four independently generated unit scales λ had Jacobi symbol −1 and was reused for seed pairs (0,1) and (2,3). The comparator independently generated each unit h and substituted bᵢh² at exactly the same live indices. The polynomial with the distinct first-coordinate values as roots was evaluated at every scaled second-coordinate value. On a nonunit evaluation, a direct gcd of two coordinates verified a numerical witness. Earlier factors during trajectory and hash generation were recorded separately. [Numerical protocol](torsor-tensor-bilinear-protocol.md) · [Independent native group-law check](torsor-tensor-bilinear-native-grade.md)

| Inputs | Earlier generation or chart split | Actual diagonal | Actual rectangle | Square diagonal | Square rectangle |
|---|---:|---:|---:|---:|---:|
| Historical ARSE, 28 | 0 | 0 | 0 | 0 | 0 |
| Size-matched generated, 28 | 0 | 0 | 0 | 0 | 0 |
| Hard challenges, 28 | 0 | 0 | 0 | 0 | 0 |
| 24-bit primes, 32 | 6 | 0 | 0 | 0 | 0 |
| 29-bit primes, 32 | 4 | 0 | 0 | 0 | 0 |
| 32-bit primes, 32 | 3 | 0 | 0 | 0 | 0 |
| Original g00–g11 | 12 | 0 | 0 | 1 | 1 |
| Original g12–g23 | 11 | 0 | 3 | 0 | 8 |
| Original g24–g71 | 0 | 0 | 0 | 0 | 0 |

Each source tested 3,670,016 written rectangle addresses per large cohort. At the hard inputs the native point and scale preparation took 5.09 process seconds, the native rectangle search 2.89 s, and generation and comparison of the ordinary table 3.53 s. The 180-input primary run took 22.16 wall seconds with four independent workers. The 72 original controls took another 7.95 s. The grade replayed every one of the 37 inputs with any proper factor from the decimal alone and checked all divisions. [Reproducible grade](torsor-tensor-bilinear-grade.py) · [Scores, CPU and replayed factors](torsor-tensor-bilinear-grade.json)

On g21, n=2,283,366,821, the two native abscissas at depths (56,111) for seeds (0,1) and scale 197,284,017 produced the divisor 41,959 and cofactor 54,419. All four curves retained every chart position. The native diagonal missed at each scale. Three further native scale/pair combinations also split this input. The ordinary square rectangle split it as well. Two other native rectangular successes, g12 and g17, coincided with earlier factors elsewhere on the input.

## The price of selecting an independent scale

Fix the actual unit-coordinate tables modulo p and q, and draw λ uniformly among all CRT units with Jacobi symbol −1. The protocol gives every table entry Jacobi symbol +1, so every compared ratio also has Jacobi symbol +1. A scale with Jacobi symbol −1 therefore cannot equal a compared ratio modulo n. Every local equality supplies a proper split. For each role r and sign σ, let Sᵣ,σ be the union over the two seed pairs of all local ratios lⱼ/rₖ of sign σ, where lⱼ and rₖ are the retained table entries. The ratio sign within one pair is fixed by its two b values. Conditional on χₚ(λ)=σ, the two components of λ are independent uniform elements in the p class σ and the q class −σ. Thus the exact one-scale miss probability is the average over σ=±1 of

    (1 − 2 |Sₚ,σ|/(p−1)) (1 − 2 |S_q,−σ|/(q−1)).

Raising this miss probability to the fourth power handles the four independent scales. This calculation includes overlap of the two seed pairs and repeated trajectory coordinates. On every individual member of the 28 historical and 28 size-matched cohorts the exact rational four-scale success probabilities were identical for the native and ordinary square tables. Summing them over each cohort gives 1.020653 × 10⁻²⁴ and 6.665501 × 10⁻¹³⁵ expected split inputs, respectively. On g12–g23 the corresponding expectations are 3.0291 and 7.6487. The hash-generated fixed outputs have their own measured counts. [Full local ratio-set counts and exact probabilities](torsor-tensor-bilinear-incidence.json) · [Post-seal computation](torsor-tensor-bilinear-incidence.py)

The same conclusion about small scale incidence has a modulus-only upper bound on all 28 actual hard challenges. A particular ratio modulo r has probability 1/(r−1), since the local marginal of a fresh Jacobi-negative scale is uniform. Four scales and two pairs of depth D therefore give a per-input upper bound 8D²(1/(p−1)+1/(q−1)). The prior multiplicative-order certificates put every prime factor of these moduli above 8,053,002,240, with stronger bounds on the two endpoint moduli. The larger prime is at least the square root of n. Using the individual bounds gives **less than 0.000425 expected split inputs across all 28**, for arbitrary fixed live trajectories and four fresh independent scales. This is a bound on the section conditional on the tables. An arithmetically selected scale or an additional factor found while computing the trajectories defines a different event. [Order certificates and their scope](corrected-rsa-28-research-results.md) · [Input-by-input bound](torsor-tensor-bilinear-grade.json)


## Exact probability for arbitrary unit tables

Keep one common set of compared pair labels across both prime reductions. For a prime $s$ and unit $a$, let $T_s(a)$ be the set of labels whose left-to-right ratio is $a$ modulo $s$. Define
\[
 H_{s,\sigma}(T)
 =\#\{a\in\mathbf F_s^\times:
       \chi_s(a)=\sigma,\ T_s(a)=T\}.
\]
For a uniform Jacobi-negative unit scale, the exact probability of obtaining no proper witness is
\[
 \frac12\sum_{\sigma=\pm1}\sum_T
 \frac{2H_{p,\sigma}(T)}{p-1}
 \frac{2H_{q,-\sigma}(T)}{q-1}.
\]
A labelled comparison yields a proper gcd exactly when its label belongs to the symmetric difference of $T_p(\lambda_p)$ and $T_q(\lambda_q)$. Thus all comparisons fail to give a proper witness precisely when these two sets are equal. Conditional on the sign orientation, the two scale components are independent uniform class elements, giving the formula.

For the protocol's Jacobi-positive ratios, a common nonempty set would contain a label whose ratio equals the Jacobi-negative scale modulo both primes. Hence only the empty common set contributes, recovering the preceding product-of-misses formula. Four independent scales raise the exact one-scale no-witness probability to the fourth power.

The square-class assumption is essential to that simplification. With $n=15$, left table $[7]$ and right table $[1]$, the Jacobi-negative scales are $7,11,13,14$. Their gcds are respectively $15,1,3,1$. The probability of any local equality is $1/2$, while the probability of a proper witness is $1/4$. The labelled-set formula gives the latter value. These table entries are modular comparison values.
