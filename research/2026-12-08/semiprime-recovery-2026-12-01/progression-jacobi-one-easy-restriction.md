# One easy nonempty restriction is sufficient

The [rare-encoding reduction](progression-jacobi-rare-encoding-events.md) can use a weaker structural event than a small global mixed quadratic parameter. Only one of exponentially few affordable coordinate restrictions needs to have both a survivor and a low-rank residual system. This note gives the exact, paid contract. It establishes no such event for the Jacobi circuit itself.

Keep the actual full-range progression law, its candidate predicate H, and Q_N from that note. Let G be the event that every survivor has a proper gcd with N. Its failure probability is at most delta_N=(9/16)^6 N^(-kappa), kappa=log_2(128/81)>0. Every dataset has at least one survivor.

## A computable restriction test

An exact constructor writes a Boolean quadratic system whose projection onto L original candidate bits is exactly H. All system variables are explicitly listed and their number is charged in the written input size; a succinct header declaring exponentially many unused variables is not this interface. The constructor also supplies a list S of b distinct system coordinates. Original candidate bits start as named system coordinates or supplied affine readouts, and remain explicitly tracked under every subsequent substitution. Choosing S is part of the charged construction; mere existence of a useful list is insufficient.

For a supplied assignment s to S, substitute it and normalize the remaining degree-two equations over F_2. Row-reduce their quadratic coefficient vectors; combinations with zero quadratic part are affine constraints. Solve all those constraints, or certify inconsistency. Parameterize the consistent affine solution space injectively using free Boolean variables, substitute in the other equations and reduce squares by x^2=x. Repeat when additional affine constraints appear. Each nontrivial affine substitution removes a variable, so this normalization uses polynomial work in the written system size. A contradictory constant equation rejects the branch. If no free variables remain, evaluate the constants directly.

Let r(s) be the rank of the quadratic coefficient rows after this fixed normalization. On a consistent normalized branch, the remaining independent equations can be expressed using r(s) quadratic equations after affine elimination. Expanding their joint indicator requires 2^r(s) Boolean quadratic Gauss sums, each evaluable exactly in polynomial bit-work. The integer solution count has at most one more bit than the original number of variables. Thus a supplied rank cap R gives a paid test: reject if r(s)>R; otherwise compute exact nonemptiness in 2^R times polynomial work. This counts auxiliary solutions, which is enough for existence even when projection fibers have variable size.

Each original candidate bit is now an affine function of the free variables. Requiring a candidate prefix adds affine equations. Subsequent affine substitution applies a linear map to quadratic parts, so it cannot increase their row rank. The same rank cap therefore prices the full adaptive sequence of at most L+1 nonemptiness queries. A nonempty branch can be searched to a complete original candidate without rebuilding or assuming a new favorable event for each prefix.

## The weaker actual-law condition

Suppose the constructor and every attempted computation have deterministic exp(CQ_N) bit-work caps, including the full written size, aborts, coordinate selection, normalization, count calls, readout and gcd verification. Let b_N,R_N=O(Q_N) be public computable caps, with |S|<=b_N on every non-aborted output. Let E_N denote the following event under the joint law of the actual records and constructor coins:

    Some assignment s to the supplied S has a nonempty branch
    and has r(s)<=R_N after the stated normalization.

Assume Pr(E_N)>=exp(-AQ_N) uniformly for all sufficiently large odd composite N. No claim is made that E_N itself can be recognized within the cap. Instead choose a fresh uniform assignment to S, run the paid branch test, and abort on inconsistency, excessive rank, zero count or a failed final gcd verification.

For each dataset and constructor output in E_N and G, at least one assignment succeeds. The fresh assignment hits such a branch with conditional probability at least2^(-b_N). Therefore

    Pr(checked proper factor in one attempt)
      >= 2^(-b_N) Pr(E_N and G)
      >= 2^(-b_N) [ exp(-AQ_N)-delta_N ]
      >= 2^(-b_N-1) exp(-AQ_N)

for all sufficiently large N. The intersection is taken before the random restriction. No independence of the structural event and the good-filter event is assumed. A branch need not contain a designated prime: on G every survivor is useful.

Fresh capped retries have expected exp(O(Q_N)) work. The finite-exception race with deterministic trial division and the verified recursive splitting argument in the rare-encoding note give the same conditional all-input classical expected L_N[1/4,O(1)] complete-factorization result. The constants and all constructor and branch contracts must be uniform at every recursion node. This is a representation theorem to prove, not an achieved arithmetic algorithm.

## Relation to the global parameter

A small global mixed parameter implies this condition, with paid selection of S by the capped three-way search in the encoding note. Fixing that S leaves quadratic rank at most its residual label rank on every branch, and affine propagation cannot increase it. Since the whole system is nonempty, some branch is nonempty.

The converse fails for fixed written coordinates, even when there are no initially affine equations. For i=1,...,r take

    u_i=a x_i,    y_i=u_i v_i.

All variables are Boolean. The distinct quadratic coefficient labels are independent. Their input-pair graph is the star with center a and leaves x_i, together with r disjoint edges u_i v_i. The literal mixed parameter is its vertex-cover number r+1. But after the single restriction a=0, affine propagation gives every u_i=0 and then every y_i=0. All x_i,v_i remain free and the residual quadratic rank is zero. The one-bit restriction is nonempty and easy, while the global parameter grows with r. This demonstrates only a strict distinction between two sufficient conditions; the displayed system's nonemptiness is itself trivial.

The corresponding concrete Jacobi question is now narrower: can a charged constructor choose O(Q_N) coordinates such that, on exp(-O(Q_N)) of the actual datasets, one nonempty restriction becomes rank O(Q_N) after exact affine consequences are propagated? The generic polynomial-size graph encoding does not answer this question. Nor does a small branch found using an unknown factor without paying to locate or sample it.
