# Uniform intervals of paired-source lifts do not repair the matching rate

Date: 6 December 2026. Status: ordinary consequence of the stated Pell-counting input and the acquired source law. This concerns the explicitly defined interval policy, not arbitrary parameter selection or integer factoring.

## 1. Policy and fixed source

Keep the accepted label law of `paired-norm-forward-source-and-joint-admission-2026-12-06.md` (7151a523): N is odd with every prime divisor at least 37, r is its number of distinct prime divisors, beta is uniform on S'_N, and |S'_N|=N mu_N/4^r. The canonical anchor b is the unique multiple of four in [0,4N) congruent to beta. Let w_0(beta) be the representative in {1,...,N} satisfying

    w_0 = -(1-beta^2)^(-2)-1/2 mod N.

The source's raw gates and private root pairs are unchanged. Replace its canonical w by the following policy. After seeing beta, choose a finite positive integer J=J(beta), then draw j uniformly from {0,...,J-1} and use

    w=w_0(beta)+jN.                                        (1)

The choice of J precedes this fresh draw. It may depend on earlier public history and independent randomness. Selection failures remain raw failures; they are not removed by conditioning on successful selection. To define a worker with the same declared factor exits, selecting J must not add another factor-return procedure.

No height bound on J is assumed for the probability statement. Its writing and arithmetic costs still have to be paid. A long interval does not make those costs free. Sections 2–4 concern one fresh interval draw at each newly acquired label. Section 5 also allows retaining labels and trying further fresh uniform interval draws, charging for every draw and test. An arbitrary nonuniform selection of j, or an algebraic search that supplies a candidate without those counted uniform draws, is outside the policy.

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

Consequently fresh-source uniform initial intervals of w-lifts, including arbitrarily tall and history-dependent interval lengths, do not produce expected exp(O(Q_N)) factoring work for this declared family on those inputs. Here Q_N=(log N)^(1/4)(log log N)^(3/4). The following extension covers retained labels under the same uniform-draw restriction. Nonuniform or targeted selections, changed anchor-height policies, other field laws, additional factor operations and general algorithms remain outside the statement. In particular it is not a general factoring lower bound.

## 5. Retaining labels and charging expected work

The distinction between a bound on a fixed number of trials and a bound on expected running time matters. A policy could save promising labels, change its interval lengths after failed tests, or devote unusually long runs to rare labels. We now allow all these choices. The only restriction on each lift test is that, after selecting an acquired label beta and a finite interval length J, it draws j freshly and uniformly from {0,...,J-1}, conditional on the entire earlier history. Every source proposal and every such draw-and-test is charged at least one unit of work. All other arithmetic and writing costs are charged as well. The only factor exits are the declared source gcds and the original comparison reader after a successful matching test. Extra factoring procedures or recombination of different labels are not included.

For a fixed label define

    q_J(beta) = #{0<=j<J : 1+(w_0(beta)+jN)b(beta)^4 is square}/J,
    q_*(beta) = sup_{finite integers J>=1} q_J(beta).

The estimate proved in Section 3 is uniform over every function J on the finite set S'_N. It implies

    E_{beta uniform on S'_N} q_*(beta) <= epsilon_N,
    epsilon_N=N^(-eta).                                    (7)

Indeed, for each positive integer M choose, separately at every beta, a J in {1,...,M} maximizing q_J(beta). This is a finite mathematical choice, not an algorithm supplied to the worker. Applying (6) in its stronger necessary-norm-square form gives E max_{J<=M}q_J<=epsilon_N. As M increases these maxima increase to q_*. Taking the limit in the finite sum over S'_N proves (7). No algorithm for finding a maximizing interval, and no attainment of the supremum, is assumed.

Fix an integer work budget B>=1. There can be at most B raw source proposals and at most B lift tests before that budget. At a test involving beta, the conditional probability of the necessary norm-square event is q_J(beta)<=q_*(beta), whatever previous failures or label choices have occurred. Thus the conditional union bound gives at most B q_*(beta) for any norm-square event obtained using that label before budget B.

There is a small sampling issue here: a label seen before a cost deadline need not be uniform, because acquisition time can depend on the label. To avoid conditioning on that deadline, couple the source to its reject-all reference stream. This infinite stream uses fresh raw parameters and, for bookkeeping only, continues through the source's declared factor exits by treating their proposals as rejections. Its successive accepted labels beta_1,beta_2,... are independent and uniform on S'_N. Label creation never includes the controller's later retention or filtering choices. Each actual label completed before budget B is among the first B labels of this reference stream, since each accepted label requires at least one charged raw proposal. Hypothetical labels not reached by the worker are included only in an upper bound. We do not assert uniformity conditional on completion before B.

For a fixed reference label beta_i, condition on its value, the history before its creation and its source-generation data. All later lift draws are still fresh and uniform after their interval is chosen. If the worker never reaches this label or discards it, it contributes zero; otherwise its probability of producing a norm-square by budget B is at most B q_*(beta_i). The union bound over i=1,...,B, followed by (7), therefore gives

    Pr[any necessary norm-square is obtained by work B]
       <= B sum_{i=1}^B E q_*(beta_i)
       <= B^2 epsilon_N.                                  (8)

The controller may use its full public history to decide which acquired label to test next. No independence between retention, the acquisition cost and subsequent success is needed. The reference stream is only a way to count all potential labels before any controller filtering; it is not a claim that unused labels are generated without cost by an implementation.

Each raw source proposal, when made, has fresh source randomness and early-factor probability f_N. A separate conditional union bound over its at most B proposal starts adds B f_N. Since a comparison factor requires the norm-square event, (8) yields

    Pr[a verified factor is returned by work B]
       <= B f_N+B^2 epsilon_N.                             (9)

On N=pq with distinct p,q>=N^(1/3), take

    B=floor(N^(eta/2)/2).

Then B^2 epsilon_N<=1/4 and B f_N<=66B N^(-1/3)=o(1). Here eta=c/144<=1/144, so eta/2<1/3. If T is the total work until a verified factor is returned, with T=infinity on paths that never return one, (9) gives

    E T >= B Pr[T>B] >= (3/4-o(1))B = Omega(N^(eta/2)).     (10)

This is an expected-work statement for every input in the stated semiprime range once N is large enough. It permits arbitrary retention, adaptive interval choices, and heavy tails in the running time. It rules out expected exp(O(Q_N)) work within this class because log N grows faster than Q_N. It does not bound a different source, a nonuniform lift supplier, an additional factor-return algorithm, or factoring in general.

## 6. Provenance

ROOT derived the dyadic grouping and worker consequence; shared-coefficient independently checked the formulas, geometric-series constant, thresholds and policy restrictions before this note was written. The note uses the completed source and canonical Pell application, whose ordinary reviews remain separate. It asserts no fresh proof of Diao's analytic theorem or formalization.

The first frozen version of this note had hash 168933ac08d0d52563ffa222d2d231156ccba014036e144c83752fb0a465bad0. Its entire independent review had hash c72f7a979e6b6627955f0bb2be1a4c9e48cef283acae95421dd2ed63ae9adccb. Both were preserved exactly before the present extension. ROOT derived Section 5; shared-coefficient independently checked the argument, including the need to count reference labels before retention rather than condition on completion within a budget. The whole final note requires its own final review; the earlier review did not cover Section 5.

No source/factoring instance, search experiment, C optimization, build, Git operation or historical stopped-task/partial access was used for this note. The canonical source and its frozen count were not changed. Only this note and its explicit preservation/review records were written.
