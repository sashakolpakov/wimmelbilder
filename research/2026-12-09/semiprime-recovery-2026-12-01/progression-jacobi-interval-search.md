# A simpler public progression law for the interval-search target

The record construction can be simplified when the objective is any checked proper factor, rather than isolation of one hidden character. This note supersedes that part of the research target without modifying the earlier notes. It does not construct an interval evaluator at quarter cost. Here Q_N=(log N)^(1/4)(log log N)^(3/4) for sufficiently large N; the finite small range is handled directly.

## Records and a constant-success filter

Handle even integers and primality by exact polynomial-bit procedures. Let N be any remaining odd composite, including a prime power. Put L=ceil(log_2 N), let B be the least power of two at least16N, and set m=2(L+3). Generate independent public records

    z_i uniform in {0,...,B-1},    W_i=1+N z_i,    i=1,...,m.

This requires polynomial bit work and O(log^2 N) output bits. No unit rejection, square roots, retained generators, rank event, or unknown factor is used. Every prime p dividing N is a proper eligible candidate and has Jacobi(W_i,p)=1 deterministically.

Eligible candidates are odd nonsquares with1<c<N. For any such c coprime to N, multiplication by N permutes residues modulo c. The distribution of W_i modulo c is within c/B<=1/16 of uniform. Its Jacobi character is nonprincipal, including when c is not squarefree. Under uniform residues its plus probability is phi(c)/(2c)<=1/2, so

    Pr(Jacobi(W_i,c)=1) <= 9/16.

Let H(c) be one precisely when c is eligible and all m signs are positive. Record independence and a union bound give

    Pr(exists coprime eligible c with H(c)=1) <= N(9/16)^m < 1/8,

since (9/16)^2<1/2 and 2^(L+3)>=8N. Thus with probability at least7/8 every survivor gives a proper gcd with N, while at least one proper prime survives on every dataset. Perfect-power preprocessing is unnecessary for this assertion.

There is a stronger population description. Write c=c_parallel c_perp, splitting prime support on N from the part coprime to N. Jacobi(W_i,c_parallel)=1. If the odd-exponent squarefree kernel sf(c) contains a prime outside N, c_perp is nonsquare and the same bound applies. With probability at least7/8, all survivors therefore have the form

    c=d s^2,    1<d squarefree,    every prime of d divides N.

For those candidates the exact test is Jacobi(W_i,c)=1 if gcd(W_i,s)=1, and zero otherwise. Some ray members are removed; prime divisors themselves always survive. Neither this description nor the existence guarantee finds the supported rays.

## The interval theorem still missing

On these actual records define C(I)=sum_{c in I}H(c), with H zero outside the eligible range. An always-correct decision whether C(I)>0 supports dyadic descent to a survivor. On a good dataset its gcd is a proper factor; all returned factors are checked even on bad datasets.

The missing cost theorem is expected exp(O(Q_N)) bit work for the entire adaptive attempt under this specified progression law, including generation, all interval calls and failed searches, with almost-sure termination. An early checked factor is allowed. Fresh complete attempts then have expected work at most8/7 times the expected attempt work. The renewal identity does not assume independence of success and running time. Checked recursive splitting gives the all-input goal if this cost theorem is proved.

An evaluator whose cost was established only for the earlier random-rank or uniform-square record laws would not automatically satisfy this new premise. If one wants the earlier weighted-mass separation instead, the larger m=128(L+4) can be retained with X=1, but that is a different dataset size and work promise.

Pointwise H(c) is cheap, as is the pre-existing pointwise test gcd(c,N). A useful new theorem must price specific arithmetic processing of intervals; rewriting the search predicate or describing its survivors is not by itself a complexity improvement.

## A weaker pruning guarantee would also suffice

Fix, for proof only, the least prime divisor p of N. It survives every generated record, so no good-dataset conditioning is necessary for the following alternative. Explore the dyadic tree with a possibly randomized keep/prune rule. All kept branches are eventually processed unless a checked factor has already been returned, and each visited leaf receives an exact gcd check.

Suppose the probability of reaching p's leaf or returning a factor earlier is at least q_N, averaged over the actual records and all exploration coins. Also require almost-sure termination and unconditional expected total work B_N. Every branch, false keep, stopping cap and unsuccessful attempt counts. Fresh renewal then costs at most B_N/q_N. Thus B_N<=exp(O(Q_N)) and q_N>=exp(-O(Q_N)) suffice; constant q_N is a simpler adequate promise. There is no assumption of independent answers or independence between success and work.

For hazard accounting, include the initial stage before the root and let each later stage run from a reached protected ancestor until its protected child is reached or a factor is returned. A checkable sufficient form bounds the conditional probability of losing the protected path in each stage by epsilon_j, given the actual preceding history, including any earlier off-path work. Pruning the path, stopping, starving its branch or hitting a cap all count as loss. If the sum of those hazards is at most1-q_N, the survival bound follows by a union bound on first losses. Bounds conditioned on a different sampling or history law do not suffice. False keeps need no separate correctness guarantee because exact gcd checks prevent false factor returns, but they must satisfy the total-work bound.

## Why random shifts do not turn interval-average accuracy into path accuracy

Let M=2^L and use circular intervals I_a of length H dividing M. For a fixed p and a fresh uniformly shifted dyadic partition, the anchor of the cell containing p is uniform over exactly the H anchors whose intervals contain p. Relative to a uniform anchor among all M positions, its density is

    (M/H) 1{p in I_a}.

Consequently an interval-average error delta_H yields only the path error bound min(1,M delta_H/H) for the same response kernel. The factor is sharp: on a singleton-witness instance, a rule pruning every interval has false-prune error H/M under uniform anchors and loses the witness certainly. At the leaf scale, error1/M can kill the designated point with probability one. This abstract example concerns the quantifier transfer, not a lower bound on the arithmetic evaluator.

If responses depend on shift metadata, compare the same shifted partition with a uniform cell versus its distinguished cell; their joint laws have the same density factor. With adaptive history, conditional guarantees or an explicit path coupling are still required. A marginally uniform cell index, a random seed, or a small unconditional error number does not remove this conditioning cost.

The constructive work still required is an interval nonemptiness procedure or a pruner satisfying these survival and total-work guarantees for the public progression records. The quarter-exponent factoring theorem remains unproved.
