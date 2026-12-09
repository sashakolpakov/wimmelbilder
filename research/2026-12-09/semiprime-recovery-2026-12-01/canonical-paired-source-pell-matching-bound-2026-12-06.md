# A joint Pell upper bound for the canonical paired source

Date: 6 December 2026. Status: ordinary deduction from the completed source law and the stated primary Pell-counting theorem. This is an upper bound for one declared source and worker, not a general factoring lower bound.

## 1. Exact source and imported counting theorem

The source is the frozen [forward paired norm-two source](paired-norm-forward-source-and-joint-admission-2026-12-06.md), SHA-256 `7151a523910d96b0dba066bce56ee64dd0686b981ea36a029d9df15232d0191b`, 20,438 bytes. Its complete law, polynomial-cost decision, integral readout, and raw-epoch accounting were read in full before this deduction. That file is unchanged.

After its fixed trial division through 31, write the odd input as

    N = product_{i=1}^r ell_i^{e_i},  ell_i >= 37,

for analysis only. The factorization is not an algorithmic input. Let mu_N be the raw probability that all source gates pass. The accepted public label beta is uniform on

    S'_N = { beta unit modulo N:
             1-beta and 1+beta are unit squares,
             (1-beta^2)^3-4 is a unit }.

For P=1-beta^2, the source chooses the unique b in [0,4N) divisible by four and congruent to beta, and the unique w in {1,...,N} with

    w = -P^(-2)-1/2 modulo N.                              (1)

Since beta is a unit, b>0. Define A=1+wb^4. A useful field relation requires that A be an integer square and that the additional integral trace equation in the source hold. Write delta_N for the exact accepted-label probability of that full event. Let Q_N denote the usual quarter scale (log N)^(1/4)(log log N)^(3/4), when N is sufficiently large.

The external arithmetic input is [Yijie Diao, *On the average of class numbers of indefinite binary quadratic forms*, arXiv:2610.28001v1, Section 1.3, definitions (1.6)-(1.7), Theorem 1.3](https://arxiv.org/html/2610.28001v1#S1.SS3). For every positive nonsquare integer D, the paper defines

    epsilon_D = min { x+y sqrt(D): x,y positive integers,
                                  x^2-Dy^2=1 },
    E_theta(X) = #{ 0<D<X: D nonsquare, epsilon_D <= D^theta }.

Its stated theorem supplies an absolute c>0 such that, for sufficiently large X,

    E_theta(X) << X^(1-c/theta^2),
    3 <= theta <= c sqrt(log X / log log X),                (2)

with an absolute implied constant. This is a count over all nonsquare positive integers, not only squarefree radicands or fundamental discriminants. Decrease c if necessary so that 0<c<=1; this only weakens the estimate and narrows the stated range. We use only the fixed value theta=6, which belongs to that range for sufficiently large X.

This note imports (2) as stated. The author directly read the primary definitions and theorem statement; ROOT also directly read the nonsquare transfer in Section 8.1. Neither this note nor its source review re-proves the full primary theorem or its Lean formalization. The completed local note [bounded Pell multipliers](bounded-pell-multipliers-and-balanced-inputs.md) already used Diao's squarefree dyadic estimate for a different counting problem. Here Theorem 1.3 itself avoids any squarefree-part decomposition. No independent-random-parameter model is used below.

## 2. A fixed w has at most 4^r eligible label preimages

For fixed w, equation (1) implies

    F_w(beta) := (2w+1)(1-beta^2)^2+2 = 0 modulo N.         (3)

If an eligible beta exists, 2w+1 is a unit: its product with the unit P^2 equals the unit -2. At every prime ell dividing N, F_w therefore has degree four. At each eligible root,

    F_w'(beta) = -4(2w+1) beta (1-beta^2)

is a unit, since N is odd and beta,P are units. There are at most four roots modulo ell, and each such eligible root has at most one lift modulo ell^e. The latter follows by solving the successive linear congruence for each next digit, using the unit derivative. Thus each fixed w has at most

    4^r                                                    (4)

eligible beta-preimages modulo N. If 2w+1 fails to be a unit there are none. The other source gates can only remove preimages.

There is also an exact denominator for the accepted beta law. Each beta in S'_N has exactly 4^r original pairs (x,y), and the private circle parametrization has one parameter preimage for each pair. The raw parameter is uniform among the N residues. Consequently

    |S'_N| = N mu_N / 4^r.                                (5)

Both (4) and (5) include arbitrary prime powers. No factorization of N is performed to use these as counting identities. In particular, w is never treated as an independently uniform integer.

## 3. Norm-square success forces a short Pell unit

Let W_N be the set of integers 1<=w<=N for which there exist any positive integer b<4N and positive integer sigma satisfying

    sigma^2 = 1+w b^4.                                    (6)

This enlarges the actual norm-square event: the canonical lift, divisibility by four, modular relation, and trace test are omitted in this counting set.

Such a w cannot be a square. If w=z^2 with z>0 integral, (6) gives

    (sigma-z b^2)(sigma+z b^2)=1,

a product of positive integers whose second factor exceeds one, a contradiction. For nonsquare w, (6) is a positive Pell solution with y=b^2. Hence

    epsilon_w <= sigma+b^2 sqrt(w) < 2sigma
              < 33 N^(5/2).                              (7)

Indeed sigma^2=1+wb^4<1+256N^5<=257N^5, and 2sqrt(257)<33. This argument uses the classical Pell unit of the order Z[sqrt(w)] appearing in the primary definition; it does not assume w squarefree or replace that unit by an unknown maximal-order fundamental unit.

There are at most ceil(sqrt(N)) values w<sqrt(N). If w>=sqrt(N) and N>=1089, then

    33 N^(5/2) <= N^3 <= w^6.

Thus

    |W_N| <= ceil(sqrt(N)) + E_6(N+1).                    (8)

The threshold 1089 justifies this height comparison. Applying (2) additionally requires its sufficiently-large-X condition and admissibility of theta=6. These hold beyond a further absolute threshold. Since c<=1, (8) gives, for sufficiently large N,

    |W_N| << N^(1-c/36).                                 (9)

There is no average over inputs N here. For each fixed input, the canonical source maps into this deterministic exceptional set of w-values in its own interval [1,N].

## 4. The actual joint probability

Every accepted beta passing the norm-square test maps to some w in W_N. The preimage bound (4), with the exact denominator (5), gives

    Pr_{beta uniform S'_N}[1+w(beta)b(beta)^4 is square]
       <= 16^r |W_N| / (N mu_N).                          (10)

This does not multiply by a count of possible b-values: b is already the prescribed function of beta. It does not assume independence between beta, b, w, their local square conditions, or the trace event.

The completed source gives

    mu_N >= (36!/3!)/(r+36)^33.                            (11)

Moreover r!<=N, because the r prime divisors are distinct. For r>=2, the last half of the factors of r! give r! >= (r/2)^(r/2). It follows that

    r=O(log N / log log N),
    16^r / mu_N = exp(O(log N/log log N + log log N))
                = N^o(1),                               (12)

uniformly over these inputs. Inserting (9) into (10) proves

    Pr_{S'_N}[A is square] <= N^(-c/36+o(1)).               (13)

For a fixed convenient exponent, put

    eta = c/144 > 0.

The absolute implied constant in (9) and the subpower factor in (12) are at most N^(c/48) for sufficiently large N. Therefore (10) gives

    delta_N <= Pr_{S'_N}[A is square] <= N^(-eta)           (14)

for every sufficiently large fixed input in the source domain. Replacing the final bound by O(N^(-eta)) covers any desired remaining finite range. No optimization of eta is intended.

Equation (14) constrains the full joint matching event because that event implies the necessary norm-square condition. The trace equation can only reduce its mass. In particular, exp(O(Q_N)) fresh executions of this same canonical source have total matching probability at most N^(-eta+o(1)), by a union bound. This is not a statement about noncanonical lifts, adaptive searches through different w-values, or other field laws.

## 5. Declared early factor exits and a scoped worker lower bound

An upper bound on delta_N alone does not bound the worker's total success, because the source can return a factor at a failed unit gate. ROOT supplied the following additional finite gate count; the author independently checked its polynomials and degrees.

Use the source's raw circle parameter t and set

    D(t)=1+t^2,
    K(t)=t^4-6t^2+1.

The ordered gate failures in the declared epoch are supported on roots, at some prime dividing N, of the following six integer polynomials:

    t, D(t), 1-t^2,
    2t+1-t^2, 2t-1+t^2,
    G(t)=K(t)^6-4D(t)^12.                                 (15)

The first three are the initial unit gates. After D is a unit, the fourth and fifth are the numerators of x and y. Also

    xy = -K(t)/D(t)^2,
    P=(xy)^2=K(t)^2/D(t)^4,
    P^3-4=G(t)/D(t)^12.

Thus the last polynomial accounts for the derivative gate on every path that reaches it. These are implications at the actual ordered gates; failed earlier denominators are already counted rather than inverted.

Their degrees are 1,2,2,2,2,24, whose sum is 33. The degree-24 leading coefficient of G is 1-4=-3, nonzero at every input prime after preprocessing. The other leading coefficients are also units there. At a prime ell>=37 the union of all six zero sets therefore has at most 33 residues. Uniform t modulo N is uniform modulo ell, including when ell divides N to a higher power. A union bound gives the declared early-factor mass

    f_N <= 33 sum_{ell|N} 1/ell.                           (16)

This counts only the gate exits declared in the frozen worker. It is not an upper bound on factors obtainable from arbitrary additional gcds, polynomial algorithms, or other preprocessing.

Now restrict to distinct-prime semiprimes N=pq with p,q>=N^(1/3), after the fixed preprocessing. For sufficiently large N the small-prime scan returns no factor, and the input is not a prime or a perfect power. From (16),

    f_N <= 66 N^(-1/3).

The source's exact raw epoch success is

    s_N=f_N+mu_N delta_N(1-2^(1-r)).

Here r=2, and mu_N<=1. Equations (14) and (16) consequently yield

    s_N <= 66N^(-1/3)+delta_N = O(N^(-eta)),                (17)

since eta=c/144<=1/144<1/3. For independent repetitions of this unchanged canonical worker, the expected number of epochs is 1/s_N. It is finite because the declared first gcd gate has positive factor probability on these inputs. Each epoch uses at least one bit operation, so

    E[bit work] >= E[number of epochs] = Omega(N^eta).      (18)

The cost need not be independent of success within an epoch for this lower bound. It uses only the independent repetition law and the positive work required per epoch. Adding the fixed preprocessing cost cannot reduce the bound.

Thus this particular repeated canonical worker does not have expected exp(O(Q_N)) cost on the stated semiprime range. This conclusion does not lower-bound general integer factoring. It excludes neither alternative field sources, noncanonical or adaptive lifts, additional declared arithmetic operations, other gcd/fallback strategies, nor algorithms beyond the one whose exact epoch was frozen in the source note.

## 6. Provenance and scope of the deduction

The completed 7151 source owns the forward sampler, conditional original-root fiber, decision and readout, and exact renewal identity. The new ingredient here is the fixed-w preimage bound together with a direct application of the stated all-nonsquare Pell theorem, which yields a genuine joint upper under that source's actual law. The source's small-prime preprocessing, canonical lifts, prime-power fibers, and factor exits are retained explicitly.

The Pell estimate is a primary theorem import, not an elementary count newly proved here. The gate-polynomial estimate is ROOT's contribution, independently verified in this note. No result from a historical stopped task or partial is used. No source/factoring instance, numerical experiment, optimizer, build, Git operation, or change to any source law was performed. Only this new proof file was created, exclusively; existing sources and reviews were not edited.
