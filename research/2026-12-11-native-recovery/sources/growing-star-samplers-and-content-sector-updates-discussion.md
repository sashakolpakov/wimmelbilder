# Growing stars and the content-sector update boundary

LOCAL symbolic source audit. No experiments, executable mathematical tests, archive edits, or Git operations. The graph definition, exact opposite-projection edge completion, and local factors are those in [Sampling graphs of shared quaternion projections](/tmp/shared-projection-graphs-of-integral-quaternion-twins-discussion.md). This note sharpens its constructive invoice for growing stars and records the boundary of several proposed updates. It does not assert an all-input factoring algorithm.

## An exact physical sampler for a growing star

Let n be any odd positive integer and let S_d be the star with d>=2 labeled leaves. Its center and leaves carry pure integral projections of norm n^2; every labeled directed edge carries the two integral quaternion vectors specified by the graph source. There is an exact uniform sampler for the full physical assignments in expected bit work polynomial in d and L=ceil(log_2(2n)). Thus d may grow with the input. In particular, the fixed-graph constant in the general source need not be used for a polylogarithmic-degree star.

For analysis fix p^a exactly dividing n and chi=(-1/p). Write

    E_0=1, E_j=p^(j-1)(p-chi) for j>=1,
    G_j=j+1 if chi=1,
    G_j=1_(j even) if chi=-1,
    S_m=1+p+...+p^m.

Put l_v=a-v_p(content(y_v)). If the center has l_0=r, a leaf may have l in [0,a-r], with local factor E_l G_(a-r-l). The exact identity

    F_m := sum_(l=0)^m E_l G_(m-l) = S_m                 (1)

holds for both prime types. Indeed the generating series of E is (1-chi z)/(1-pz); multiplying by 1/(1-z)^2 for split primes or 1/(1-z^2) for inert primes gives 1/[(1-pz)(1-z)]. Consequently the center has weights

    W_r=E_r S_(a-r)^d, 0<=r<=a,   Z=sum_r W_r.           (2)

Given r, the leaves are independent with weights E_l G_(a-r-l)/S_(a-r). The default configuration is r=0 and all leaf exponents l=a. It has weight E_a^d. All its edge Gaussian excess exponents are zero.

Since p^r S_(a-r)<=S_a and E_r<=(4/3)p^r, for r>=1,

    W_r/W_0 <= (4/3)p^(-(d-1)r).

Summing the geometric series for p>=3 gives Pr(r>0)<=2p^(-(d-1))<=2/p. Conditional on r=0, the probability that one leaf is not at l=a is

    1-E_a/S_a <= 1-(1-1/p)^2 <= 2/p.

Therefore the probability q_p of ANY nondefault local configuration satisfies

    q_p=1-E_a^d/Z <= min(1,3d/p).                       (3)

This bound counts the complete local physical mass, not just a selected set of valuation patterns.

Trial-divide n by all primes at most 6d and remove their full powers. Their number and the elementary search cost are polynomial in d and L. For the remaining cofactor draw 6d independent uniform residues. Factor each of their gcds with that cofactor by ascending trial division, collecting each prime only once. For an undiscovered large prime p the union proposal probability is

    pi_p=1-(1-1/p)^(6d) >= 3d/p >= q_p,                (4)

because p>6d and 1-(1-x)^R >= Rx/(1+Rx). Incidences at distinct primes are independent by CRT, despite sharing the written residues. On each discovered prime retain it with rational probability q_p/pi_p. If retained, choose its local configuration conditional on being nondefault; otherwise use the default. Small primes are sampled directly from (2).

The conditioning does not enumerate (a+1)^d patterns. With probability (Z-W_0)/(Z-E_a^d), select r>=1 with weights W_r and then independent leaves from (1). Otherwise set r=0 and draw its independent leaves conditioned on at least one deviation. If f=E_a/S_a, the first deviating leaf has distribution f^(j-1)(1-f)/(1-f^d); preceding leaves are default, that leaf uses its nondefault conditional distribution, and following leaves use the ordinary law. A zero-weight branch is skipped; in particular, when f=1 the latter branch is absent. This uses O(da) rational entries. All integers in (1)-(4), including powers with exponent d or 6d, have polynomial bit length in d and L.

For one uniform gcd proposal g, ascending trial division costs at most (1+sum_(p|g)p)poly(L). Its expectation is at most (1+omega(n))poly(L), since Pr(p|g)=1/p. The 6d proposals, every rare long search, and all rejected proposals therefore have polynomial total expected cost. Exact rational categorical draws have polynomial expected fair-bit cost. No hidden factoring oracle or uncharged successful branch is used.

Assemble contents using the known exceptional prime powers and the single remaining cofactor in its default pattern. Choose the common parity axis uniformly, sample each assigned primitive ternary projection and scale it by its content, using the graph source's paid primitive square-shell sampler. Every positive prime exponent of an edge Gaussian norm comes from a discovered nondefault prime. Thus that norm is supplied factored, and its exact uniform Gaussian completion is paid. The quaternion descents then return every labeled physical edge. The source's constant fibers prove uniformity of the final signed-coordinate law. This step is essential: the local partition function alone would not suffice to sample the physical graph.

## What the growing star does and does not amplify

For squarefree all-inert n, only the two checkerboard assignments occur at each prime. On S_d the minority orientation has probability 1/[1+(p+1)^(d-1)]. Increasing d suppresses, rather than amplifies, that orientation. The exact sampler above nevertheless supplies growing-degree graphs for every odd n, with arbitrary prime powers and both prime types.

In a connected bipartite all-inert graph, a valid local assignment is determined by the bit at any one vertex. Hence any exact block refresh that fixes at least one boundary vertex of a proper connected block fixes the local checkerboard sector throughout that block. More generally, fixing one vertex of the connected component fixes its sector. Only an update covering the entire connected component can change it. A global complement changes the sector at every hidden prime simultaneously; the independent local complements required by the balanced law are additional data.

For a squarefree split prime, a single free-leaf completion has transition probabilities, with content bits 0 and 1,

    0 -> 1 with probability 1,
    1 -> 0 with probability (p-1)/(p+1),
    1 -> 1 with probability 2/(p+1).

Thus d independent completions from a fixed content-one parent encounter an exceptional leaf with probability at most 2d/(p+1). This is the actual executable leaf update; it does not acquire an exponential-in-d amplification by itself.

The formal hard-core activities (p-1)2^(-deg(v)) describe the complete split-prime graph law. Their powers of two count Gaussian edge branches. For example, fixing neighboring projections to the public axis n i makes a content-n center require Gaussian quaternions of norm n on the adjacent edges. A count r_2(n), or the formal activity at degree about log_2 p, is not a factor-free sampler for those Gaussian branches. The growing-star procedure avoids that omission precisely because all nonzero Gaussian excess is supported on primes found by its charged rare searches.

Small treewidth prices the local dynamic program AFTER a prime and its valuation are known. It does not itself select the exceptional hidden primes or supply the Gaussian completions. Mixed quadratic types would require their own physical edge/intertwiner contractor; the Gaussian class-number-one formula cannot simply be reused for a varying imaginary quadratic order.

No target-scale productive-sector acquisition is proved. The constructive gain is the uniform physical growing-star sampler with its explicit polynomial expected invoice. A new full-component conditional, a paid mixed-type graph source, or another useful arithmetic readout remains necessary for the all-input classical L[1/4] target.
