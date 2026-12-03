# Deterministic arithmetic keys and shallow dyadic queries

Dependencies: full-word source `1ef5003c4da73e95800a6f8053216352c9019489f339092ee3932ab204294107`; dyadic rule `be8a7280054f4e28b5878943a4b474aadac5c71f2a2fb5f3f898229f46859d12`; birth accounting `7442da2e14ebf6d816a3bfccc16574560da615ffffb4c3cdf26be18422afc0f6`; capped composition `7e05a2aaa3e97da840f0f60daf9031f64588a4b4c84978459621dd5266f7f20c`.

This is an actual arithmetic/cache statement. Sections 1--3 apply with the native dyadic grid. Sections 4--6 use an explicitly different, fixed-global-grid capped policy. No success law is transferred between them. No sampling, factoring, numerical solver, build, or repository edit is used.

## 1. Canonical source key and exact cochain

Fix a field/helper attempt and all its source parameters. A query y chooses sigma_i=sgn(y_i) and forms

    P=product_i (Q_i^(sigma_i))^e,  A=NP,
    Lambda=(A)P^(-2)=product_i (bar Q_i/Q_i)^(e sigma_i).

Use a deterministic short-vector procedure on the canonical rational HNF of Lambda, with fixed exact comparisons/ties and the fixed source metric phase T. This is a valid implementation of 1ef: it is rational scaling by A of reduction in P^(-2). It gives beta0 in Lambda with Q_T(beta0)<=16 sqrt(D). Form J0=(beta0)Lambda^(-1), apply its proper norm-gcd gate, divide its rational content d, and retain

    beta=beta0/d,  J=J0/d,  |Nm beta|=NJ<=Y,
    theta=beta^2/|Nm beta|.

Fix the first embedding of beta positive. The phase, norm, denominator and bit-cost proofs of the source are unchanged. The exact HNF of Lambda is now a public cache key: identical keys give identical J, beta, theta and scalar cochains. Equality of ideal CLASSES is insufficient.

On a common refined oriented basis, an old coordinate maps to tau_j k_j in its private daughter block. Old and new keys agree exactly when

    T_ref sigma_old = sigma_new,

with zero on new coordinates. This uses the free group of fractional ideals and the disjoint unramified oriented supports; alternatively compare rational HNFs directly. Exponent-one splits with transported signs preserve a key. A power extraction need not: the new query uses signs rather than the old multiplicities.

This remains true for NONCONSECUTIVE cache hits. The source is rebuilt from the actual HNF and a fixed metric, not from a historical generator of an equivalent ideal. It returns the same beta exactly, so comparing the two thetas gives 1. Without the chosen global beta sign, the only extra ambiguity is a global minus sign. A repeated key does not itself supply a new unit, a new mixed scalar, or an independent tag.

## 2. Restart from the earliest row

At every genuine basis change, rebase all rows and initialize z at the same earliest retained full-word row f_star. Do not carry old convex weights across the restart. Standalone initialization obtains this row from the known split ideal above 2.

Let B0 be the initial norm bit mass and L0=ceil(log2 Y). The support of f_star is contained in the initial atoms and its primitive child, with logarithmic mass at most B0+L0. New births elsewhere have zero coordinate in this row. Refinement replaces a nonzero coordinate by tau_j k_j times itself.

Its first-query signs therefore transport coherently through exponent-one splits. Only a genuine power extraction within this fixed support can change the first key. The restricted potential bounds these by O(B0+L0). Thus the ENTIRE attempt has at most 1+O(B0+L0) first-query keys, independently of later births. This fact already holds for the native palette-dependent grid.

## 3. Consecutive living keys cannot coincide

For one unchanged-basis dyadic update, write

    D0=||f-z||^2, eta=(||z||^2-z.f)/D0,
    t=q floor(eta/q), z'=(1-t)z+t f.

Suppose ||z'||>=d0 and the next query repeats the same key. Its actual response is again f, so the full-word margin gives z'.f<=-||z'||_1. But

    z'.(f-z)=D0(t-eta)>-D0 q>=-4M^2 q>=-d0/2,

while f-z=(f-z')/(1-t) gives

    z'.(f-z)=(z'.f-||z'||^2)/(1-t)
             <=-||z'||/(1-t)<=-d0.

Contradiction. Thus two consecutive unchanged-basis queries cannot repeat a key before stopping. This excludes neither nonconsecutive repeats nor a long sequence of different keys.

## 4. Fixed-global-grid variant

The native grid depends on current palette size, so unrelated zero coordinates can change rounding. For the following result fix the grid once from the public cap H:

    Rmax=B0+H+1, Mbar=Rmax B,
    dbar=1/[2 Rmax (Rmax B)^Rmax],
    q=2^(-p), where p is least with 2^p>=8 Mbar^2/dbar.

Use dbar as the stopping threshold and the corresponding global h throughout the attempt. All reduction, update and tie choices are deterministic. For r<=Rmax the separator lower bound of be8 is at least 2dbar. Its contraction and bit-cost proofs therefore apply with these looser bounds and finer grid. This remains polynomial in n,Rmax and the written input.

In this variant, adding zero coordinates outside the current convex combination cannot alter its norm, eta, rounded update, threshold test, or next key. The earlier capped complexity theorem still applies, but any success probability is that of this particular policy.

## 5. Actual query-prefix variety

Number arithmetic queries within each restart segment by 1,2,..., including the query whose response changes the basis. Let S_j count distinct keys actually queried at indices at most j over any finite history prefix. S_0=0. Cache hits still undergo the prescribed convex update.

For query index j, let U_j be the set of primes in the initial atom norms, the earliest primitive child, and the child norms of keys queried at indices below j. This set is for analysis; no factoring is performed. Its prime count is at most

    W_j=B0+L0(1+S_{j-1}).

Every row participating in such a prefix is supported on these primes. This follows inductively from its source atoms and its own child. In particular, an active actual atom is wholly supported on U_j. A row supported on U_j is zero on any atom mixing primes of U_j with primes outside it: its nonzero oriented coefficient would otherwise contribute at every prime in that atom.

Project each actual basis norm to its FULL U_j-prime-power part, discarding 1, only for counting. Coprime supports remain coprime. Every old power/orientation replacement projects to an exact decomposition. A proper projected replacement spends the usual Phi potential. Splitting off an outside block may leave the projected atom unchanged; that is not charged as a proper projected change.

The retrospective U_j may intersect a deeper opaque birth at larger exponents than appear in a later shallow norm. Account for that explicitly. Every prime is globally born at most once; its contribution to the logarithm of that first birth is at most L0 because the whole birth is <=Y. Consequently the total logarithmic mass of ALL projected births is at most L0*#U_j<=L0 W_j. The initial projected mass is at most B0. Birth7442 now bounds projected change episodes by O(B0+L0 W_j). This argument neither identifies the primes nor assumes that their first exponents equal their later shallow exponents.

Between projected changes, the coordinate vectors of already available prefix rows are unchanged up to zero insertions and coherent signed permutation. Their active atoms contain no outside primes. The fixed grid makes all their line updates and keys reproducible. The first different query cannot be caused by unchanged previous responses on an unchanged projected active basis.

There is a boundary case to charge: a response below depth j may first occur in a segment that immediately stops after detaching an outside block, before this response participates in an update. Its projected norm may not change. Charge that first availability once to its distinct response key, at most S_{j-1} times. Once retained/refined, its full support is aligned with the palette; later outside-only changes do not alter the row. Short restart segments introduce no other new prefix choices.

It follows, conservatively, that the number K_j of distinct j-th keys and the total S_j obey

    K_j <=4[1+B0+L0 W_j+S_{j-1}],
    S_j <=(4L0^2+5)S_{j-1}
           +4[1+(L0+1)B0+L0^2].

The factor four leaves slack for initialization and partial segments. In particular,

    S_j <=poly(B0+L0) (4L0^2+5)^j.                  (8)

This bounds actual arithmetic key variety, rather than counting all unobserved sign patterns in the final palette.

## 6. Paid consequence and remaining source question

Each key has a single deterministic child. It can cause a fresh birth only once, because its first living child is saturated and retained. Hence fresh bit mass from calls at indices <=k is at most L0 S_k. Standalone initialization can add one further child birth of mass at most L0, so total initialization-plus-shallow mass is at most L0(1+S_k). A cap-crossing call counts its last record as usual.

For polynomial B0 and k=O(n^(1/4)/(log(2+n))^(1/4)), (8) is exp(O(n^(1/4)(log(2+n))^(3/4))). The observed shallow family thus has quarter-scale size and certified mass, regardless of deeper births. A cap larger than L0(1+S_k) can be crossed only by a birth at index >k.

This is NOT free enumeration of future shallow keys. Finding the refinements that reveal them may require the separately paid deeper computation. Every observed output, HNF comparison, cache entry and update remains charged by the capped worker. The statement does not bound terminal depth, deep-birth probability, or total mass across all depths. A useful-unit or support-cap incidence law remains necessary for the full factoring goal.
