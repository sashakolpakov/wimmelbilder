# Repetition and instrumentation of the acquired modulo-four sampler

The objective remains classical expected L_N[1/4,O(1)] factoring. This note evaluates adaptive repetition and inspection of the divisor probes in the acquired [two-prime sampler](two-prime-angular-readings-modulo-four.md). It proves a cost bound for those mechanisms, not a lower bound for factoring or for calculations on the public integer.

Let N=pq, with distinct odd primes p<q, and suppose N=3 or 5 modulo 8. Set H=N-1 and allow any integer B>=16H. An allowed query returns only k modulo 4, from either the full window or one of the two masks on odd rows specified by (2/h)=sigma, sigma in {+1,-1}. Each masked window contains exactly one prime divisor. Calls use fresh randomness.

There is a public exact reference sampler with polynomial expected bit cost for which the following holds. Put a_N=1/p+1/q. For any adaptive transcript using these queries, stopped before a public finite call cap, let T be its number of calls started. Then

    TV(transcript_true, transcript_ref)
       <= min(1, sqrt(200 E_true[T]) a_N).                       (1)

The transcript includes reported residues, requested masks and lengths, and the caller's own coins and computations. It excludes a call's internal execution time, random tape and proposal records. The reference retains the actual nondivisor-row calculation; it replaces only the prime-row correction. For the unmasked window alone the constant 200 can be replaced by 25/2.

For balanced inputs and E[T]=L_N[1/4,O(1)], the right side tends to zero. A constant distinction between these two raw-output experiments requires Omega(N) expected readings on those inputs. This comparison is on the same public input; it does not bound what either experiment, or a separate computation on N, can achieve.

## Public reference laws

For a prime row r, let D_r be its normalized distribution of k modulo 4. Its reference R_r is the pushforward of

    w_0(j)=4/(pi^2 j^2),  j signed and odd,
    k=(rj-1)/2 modulo 4.

The pointwise estimate in the [coarse sampler proof](exact-coarse-angular-readings-at-the-half-input-shift.md), after adding the complementary angular-residue branch, gives

    ||D_r-R_r||_1 <= 5/r.                                       (2)

For odd b modulo 8, summing the inverse-square law gives

    Pr(J=b modulo 8) = 1/[16 sin^2(pi b/8)].

The probabilities are (2+sqrt(2))/8 on each of b=1,7 and (2-sqrt(2))/8 on each of b=3,5. Multiplication by a prime in {+1,-1} modulo 8 preserves these pairs; a prime in {+3,-3} exchanges them. Since one prime has each class, their reference mixture is exactly uniform on the four k residues. For a selected mask its one reference law is public and every atom has mass at least

    c_*=(2-sqrt(2))/8 > 0.073.

Run the same outer rejection loop, with the same factored-row proposals, exact background acceptance coins and angular lifts. On the divisor proposal immediately draw the public reference mixture. No shell probes or prime-row correction are used on that branch. If there are t=1 or t=2 retained prime rows and background mass S, outer acceptance is still (t+S)/(t+E), with E=2(1+ceil(log_2(2H)))^2. This is an actual polynomial-expected-work sampler. Its execution needs neither S nor a factorization of N.

## Relative entropy per query

Write A_j>=0 for the unnormalized background mass at output j in {0,1,2,3}, with sum A_j=S. For the full window,

    P_j=[D_p(j)+D_q(j)+A_j]/(2+S),
    Q_j=[1/2+A_j]/(2+S).

Equation (2) gives ||P-Q||_1<=5a_N/(2+S), while Q_j>=1/[2(2+S)]. Using natural logarithms and KL(P||Q)<=sum_j (P_j-Q_j)^2/Q_j yields

    KL(P||Q) <= 50 a_N^2/(2+S) <= 25 a_N^2.                     (3)

For a mask retaining prime r the analogous denominator is 1+S, with Q_j>=c_* /(1+S). Hence

    KL(P||Q) <= 25/[c_*(1+S)r^2] < 400 a_N^2.                 (4)

These bounds are uniform in the requested length and mask, so they hold conditional on any previous transcript. The relative-entropy chain rule sums (4) over calls until stopping. Subsequent slots contain the same deterministic stopped flag in both experiments. Pinsker's inequality gives (1). The stopping rule and postprocessing are the same functions in the two experiments.

The public finite cap matters for an operational replacement: an expected-call bound under the true law alone would not automatically bound expected calls under the reference. A claimed expected-budget algorithm can first be capped at a constant multiple of that budget, with its Markov loss charged. Each reference call has polynomial expected cost in its written parameters. A bound on the complete reference runtime additionally includes the lengths of those parameters and the caller's own computations.

## Inspecting proposals for direct factor exits

Here T counts calls started, including the final call when the caller stops immediately upon finding a factor. A successful correction probe supplies a factor immediately. The dyadic shell (2^(b-1),2^b] containing either prime is complete inside [2,N-1], since 2q<=N-1. Its length K_r satisfies r/2<=K_r<r. Testing up to four distinct uniform positions hits r with probability

    min(1,4/K_r) <= 8/r.

A full sweep hits either retained divisor with probability at most 8a_N. A call reaches at most one sweep because the divisor proposal always returns an output. Fresh calls, including adaptive masks and coherent lengths, therefore obey

    Pr(a correction probe finds a factor) <= 8 a_N E[T].        (5)

Also expose every completed uniform background-row proposal h, including rejected proposals, and test gcd(h,N). The chance of a proper gcd per proposal is exactly

    (p+q-2)/(N-2) <= a_N.

Conditional on a query, the expected number of background proposals before return is E/(t+S)<=E/t<=E. Summing their conditional success probabilities and (5) gives

    Pr(one of these exposed records gives a factor)
       <= (8+E) a_N E[T].                                     (6)

For balanced inputs this requires Omega(sqrt(N)/log^2(N)) expected calls for constant success through these records. Equation (6) covers completed row proposals, not arbitrary extra outputs from the factored-integer generator, deliberate new candidate choices, batch-product algorithms or other arithmetic computations. The execution that evaluates a prime-dependent correction already has a factor from one of the probes counted in (5).

The remaining useful direction is acquisition of a new factor-dependent reference law or a directly informative correlation. Repetition, adaptive selection among these supported queries and the specified direct factor exits do not furnish that acquisition at the target budget.
