# Independent whole-file review: the fixed biquadratic joint kernel

Source: native-signs-and-the-joint-norm-kernel-in-the-fixed-biquadratic-field.md.
14,504 bytes; SHA-256 e87326aba598710097a4e9743a318969aabe08f103e5bed67cc57f2651dd7ec6.

Verdict: whole mathematical PASS. I read the complete final candidate, independently checked the algebra and algorithmic scope, and directly consulted Lemmermeyer's primary Proposition 1 on ambiguous versus strongly ambiguous classes.

The explicit integral basis and discriminant check, including the dyadic local-overorder contradiction modulo (2), are valid. Relative ideal norms can be computed by multiplication with the conjugate and contraction. The native-unit representative sampler avoids at most four residue-field zero conditions at each native prime and has the stated inverse-polynomial success bound. No hidden quartic principal-ideal computation is needed.

The scalar-ratio invariant is unchanged under principal rescaling because both relative conjugations induce the same involution on the reduced real-quadratic algebra. Norms of the two quadratic generators agree, so the ratio is a root of one. The group-ring identity (2) gives exponent two for the joint kernel. In (3), equality of those absolute norms makes the relative element norm exactly one; Hilbert 90 therefore supplies an invariant ideal representative. This is precisely the step needed to eliminate the possible weakly ambiguous unit-norm coset.

I checked the dyadic, split-native, inert-native and ternary ramification cases. The independent ramified classes in K2 force the asserted restrictions, while the explicit native-sign map proves that the only remaining relation is the full native product. Hence K has exactly 2^(omega(N)-1) elements. The capitulation kernels of the two extensions are exactly their stated auxiliary two-torsion groups.

The common-terminal normalization gives r2/r1=kappa(U), including the rational norm factors a1,a2 and w. Both one-sample conversions preserve the exact uniform distributions; their arithmetic uses rank-four ideal operations and principalization only in the two imaginary quadratic fields. The uniform sign gcd selects a divisor without needing its factorization. The full-factor recovery count follows from repeated independent sign partitions and primality certification.

No correction requested. The manuscript explicitly assumes squarefree N coprime to six and does not claim an input-only sampler for a fresh quartic fiber. I did not execute the author's separate prospective PARI enumeration; no such execution is implied by this receipt. Public-clear for preservation with the reviewed source. Reviewer: project trace/recovery audit agent, 2026-12-12.
