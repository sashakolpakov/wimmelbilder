# Uniform intervals of paired-source lifts do not repair the matching rate

Date: 6 December 2026. Status: ordinary consequence of the stated Pell-counting input and the acquired source law. This concerns the explicitly defined interval policy, not arbitrary parameter selection or integer factoring.

## 1. Policy and fixed source

Keep the accepted label law of `paired-norm-forward-source-and-joint-admission-2026-12-06.md` (7151a523): N is odd with every prime divisor at least 37, r is its number of distinct prime divisors, beta is uniform on S'_N, and |S'_N|=N mu_N/4^r. The canonical anchor b is the unique multiple of four in [0,4N) congruent to beta. Let w_0(beta) be the representative in {1,...,N} satisfying

    w_0 = -(1-beta^2)^(-2)-1/2 mod N.

The source's raw gates and private root pairs are unchanged. Replace its canonical w by the following policy. After seeing beta, choose a finite positive integer J=J(beta), then draw j uniformly from {0,...,J-1} and use

    w=w_0(beta)+jN.                                        (1)

The choice of J precedes this fresh draw. It may depend on earlier public history and independent randomness. Selection failures remain raw failures; they are not removed by conditioning on successful selection. To define a worker with the same declared factor exits, selecting J must not add another factor-return procedure.

No height bound on J is assumed for the probability statement. Its writing and arithmetic costs still have to be paid. A long interval does not make those costs free. This note does not analyze searching an interval and retaining its successful member, arbitrary nonuniform choices of j, or retries that keep one beta until matching succeeds.

For every public choice in (1), the original source identities f(1)=0 and f'(1)=2(P^3-4)/P remain valid because w has the same residue. The positive w and canonical b give the same Eisenstein sextic family. Choosing J and j without the current private roots also preserves their conditional fibers. None of these facts supplies the integer norm-square event

    1+w b^4 is a square.                                   (2)

That event is necessary for the field relation and hence for the declared comparison reader to succeed.

## 2. The counted exceptional w-values

The completed `canonical-paired-source-pell-matching-bound-2026-12-06.md` (102c9a8) imports Diao's stated Theorem 1.3. Write 0<c<=1 for its absolute constant and a=c/36. The needed consequence, valid with absolute constants for all sufficiently large real X, is

    #{1<=w<=X : w nonsquare, epsilon_w<33 X^(5/2)}
        <= C X^(1-a).                                     (3)

Here epsilon_w is the least positive Pell unit for x^2-wy^2=1, with no squarefree restriction. To recall the implication: w<sqrt(X) contributes at most sqrt(X); for w>=sqrt(X) and X>=1089 the height cap is at most w^6. Apply the stated all-nonsquare estimate E_6(X+1)<<X^(1-c/36). The separate asymptotic threshold for fixed theta=6 is included in the threshold for X. This uses [Diao v1, Section 1.3, Theorem 1.3](https://arxiv.org/html/2610.28001v1#S1.SS3), not a new elementary Pell theorem or a new proof of that paper.

For any fixed w, eligible beta satisfy

    (2w+1)(1-beta^2)^2+2=0 mod N.

At an eligible root its derivative -4(2w+1)beta(1-beta^2) is a unit. It therefore has at most 4^r eligible beta-preimages, including prime powers. For each beta and w there is at most one integer j in (1). This is a count on the actual source, not an independent distribution of beta and w.

## 3. Summing interval sizes without a height restriction

First fix the earlier history and all randomness used to choose J; J is then a function on the current label set. Partition labels by

    2^k<=J(beta)<2^(k+1),    k=0,1,2,...,
    W_k=N 2^(k+1).

Each possible (beta,j) in this group has unconditional accepted-source mass at most 1/(|S'_N|2^k), and its w is at most W_k. If (2) holds, w is nonsquare: otherwise the difference of the two integer squares sigma^2-(sqrt(w)b^2)^2 would be one, impossible for b,w>0. It also supplies the Pell solution sigma+b^2 sqrt(w). Since b<4N<=4W_k,

    epsilon_w <= sigma+b^2 sqrt(w) <33 W_k^(5/2).

Thus (3) bounds the possible w-values by C W_k^(1-a). There are at most 4^r eligible pairs (beta,j) for each one. The unconditional probability contributed by this group is at most

    C 4^r W_k^(1-a)/(|S'_N|2^k)
      = C 2^(1-a) (16^r/mu_N) N^(-a) 2^(-ak).              (4)

This is deliberately unconditional on the group: its label set may be much smaller than S'_N, and replacing its denominator by that smaller size would be incorrect.

All W_k>=N, so the same absolute threshold makes (3) valid in every group. Summing (4) over k gives

    Pr[1+w b^4 is square]
       <= [C 2^(1-a)/(1-2^(-a))] (16^r/mu_N) N^(-a).      (5)

There is no bound on the number of groups in this estimate. The geometric series has an absolute finite sum. The acquired rejection bound and distinctness of the input primes give 16^r/mu_N=N^o(1), as proved in 102c9a8. Absorbing that factor and the constant in (5), one may again take eta=c/144 and obtain, for sufficiently large N,

    Pr[the full matching event] <= N^(-eta).               (6)

The constants and threshold are independent of the function J. Averaging over independent policy randomness preserves the bound. For a procedure with selection failures, extend its missing values by J=1 and count their outcomes as failures; this can only increase the upper bound. In particular selection is never conditioned on having found a match.

## 4. Expected-work scope

The unchanged raw source gates have early-factor mass

    f_N<=33 sum_{ell|N}1/ell.

For distinct semiprimes N=pq with p,q>=N^(1/3), this is at most 66N^(-1/3). The reader can succeed only after (2). Hence a raw epoch with the interval policy has conditional success probability O(N^(-eta)), uniformly in earlier public history. This assumes no extra factor-return operation is introduced while choosing J or elsewhere; its cost may be arbitrary but cannot be omitted from a claimed upper bound.

If the worker repeats with a fresh raw source parameter after each failure, this uniform hazard bound yields an expected epoch count Omega(N^eta), even when its interval policy changes with the earlier history. Indeed, if every conditional success probability is at most q_N, survival through k epochs has probability at least (1-q_N)^k. Summing the survival probabilities gives expected count at least 1/q_N. Every epoch has positive bit work. A policy that fails to terminate with a factor does not furnish a smaller expected time to a factor.

Consequently uniform initial intervals of w-lifts, including arbitrarily tall and history-dependent interval lengths, do not produce expected exp(O(Q_N)) factoring work for this declared family on those inputs. This leaves nonuniform or targeted selections, changed anchor-height policies, other field laws, retained-label search policies, additional factor operations and general algorithms outside the statement. In particular it is not a general factoring lower bound.

## 5. Provenance

ROOT derived the dyadic grouping and worker consequence; shared-coefficient independently checked the formulas, geometric-series constant, thresholds and policy restrictions before this note was written. The note uses the completed source and canonical Pell application, whose ordinary reviews remain separate. It asserts no fresh proof of Diao's analytic theorem or formalization.

Only this new file was created. No source/factoring instance, search experiment, C optimization, build, Git operation or historical stopped-task/partial access was used. The canonical source and its frozen count were not changed.
