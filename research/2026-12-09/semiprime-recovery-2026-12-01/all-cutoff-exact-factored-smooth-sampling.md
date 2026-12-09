# Exact factored smooth sampling at every cutoff

For integers \(X,y\ge 1\), write
\[
 \mathcal S(X,y)=\{a\in\mathbb Z_{>0}:a\le X,
                 \text{ every prime divisor of }a\text{ is at most }y\}.
\]
There is an unconditional classical algorithm that returns an exactly uniform
member of this set, together with its complete prime factorization, in expected
bit time polynomial in the **numerical** \(y\) and in \(\log(2X)\). For
\(y\ge2\), the same conclusion holds for the nonempty dyadic shell
\(\mathcal S(X,y)\cap(X/2,X]\).

This is an application of the classical rounded-knapsack sampler, not a new
general sampling method. The rounding and rejection argument below is the
method of [Dyer, *Approximate Counting by Dynamic Programming*, Section 2.1,
STOC 2003](https://www.math.cmu.edu/~af1p/Teaching/MCC17/Papers/knapsack.pdf).
The additional reduction takes care of the exact integer-product boundary,
the factorization of the output, and the bit cost. No approximate smooth-number
asymptotic is needed.

## Turning products into an exact knapsack instance

The cases \(X=1\) or \(y<2\) return \(1\). Otherwise enumerate the primes
\(p\le \min(y,X)\), and, for each such prime, make the items
\[
 q_{p,j}=p^{2^j}\le X,\qquad j=0,1,\ldots .
\]
They are constructed by repeated integer squaring, stopping as soon as the
next value exceeds \(X\). Let \(m\) be the number of items. A convenient bound is
\[
 m\le y\bigl(1+\lfloor\log_2\log_2 X\rfloor\bigr)
 \quad(X\ge2).
\]
Prime enumeration, for example by an elementary sieve, costs polynomial bit
work in \(y\) and \(\log(2X)\). This is not a claim of polynomial dependence on
\(\log y\) alone.

Every member of \(\mathcal S(X,y)\) has a unique representation as the product
of a subset of these items: write each prime exponent in binary. Conversely,
every subset with product at most \(X\) gives one member of the set. Different
subsets cannot give the same integer, by unique prime factorization and the
uniqueness of binary expansion. Subsets with an excessively large exponent
are simply infeasible; there is no need for an additional exponent constraint.

Put \(S=16(m+1)X\). Compute integers \(w_i,C\) such that
\[
 |w_i-S\log q_i|\le1,
 \qquad |C-S\log(X+\tfrac12)|\le1.                 \tag{1}
\]
These computations do not require deciding the exact floor of an irrational
number. An approximation within \(1/4\), followed by nearest-integer rounding,
has error at most \(3/4\). Certified logarithms with error at most \(1/(4S)\)
therefore suffice. They have polynomial bit cost: reduce the argument to
\([1,2]\) by powers of two and use
\[
 \log t=2\sum_{j\ge0}\frac{1}{2j+1}
                    \left(\frac{t-1}{t+1}\right)^{2j+1}.
\]
On this interval the ratio has magnitude at most \(1/3\), so a geometric tail
bound certifies the required precision with polynomially many rational
operations. The accuracy for the separate \(\log2\) term includes the bit
length of its integer multiplier. Each item, intermediate argument, and
required precision has polynomial written length.

If \(P\) is an integer, either \(P\le X\) or \(P\ge X+1\). The intervening
logarithmic threshold has a definite gap:
\[
 \min\left(\log\frac{X+1/2}{X},
           \log\frac{X+1}{X+1/2}\right)\ge\frac1{4X}.
                                                               \tag{2}
\]
For example, apply \(\log(1+t)\ge t/(1+t)\) to the two ratios.
The accumulated uncertainty in (1) for any subset and the capacity is at most
\(m+1\), whereas the gap in (2), multiplied by \(S\), is at least \(4(m+1)\).
Consequently the following is an exact equivalence:
\[
 \sum_{i\in A}w_i\le C
       \quad\Longleftrightarrow\quad
 \prod_{i\in A}q_i\le X.                              \tag{3}
\]
The weights are positive by (1), since \(q_i\ge2\). They are at most \(C\)
by (3) applied to the singleton subsets. Their bit lengths, and that of \(C\), are
\[
 O\bigl(\log(2X)+\log(m+1)+\log\log(4X)\bigr).       \tag{4}
\]
The large numerical scaling factor in (1) has thus not created a large
written input. We next avoid a dynamic program of numerical size \(C\).

## The rounded instance and its rejection bound

Consider any \(m\)-item knapsack, \(m\ge1\), with nonnegative integer weights
\(w_i\le C\), where \(C>0\). Denote its feasible subset family by \(\mathcal F\).
Define
\[
 v_i=\left\lfloor\frac{m^2w_i}{C}\right\rfloor,
 \qquad
 \mathcal F'=\left\{A:\sum_{i\in A}v_i\le m^2\right\}.
\]
Clearly \(\mathcal F\subseteq\mathcal F'\). Every \(A\in\mathcal F'\)
satisfies
\[
 \sum_{i\in A}w_i
 <\frac{C}{m^2}\left(\sum_{i\in A}v_i+|A|\right)
 \le C+\frac Cm.                                      \tag{5}
\]
For the empty subset the desired bound is immediate, so the strict inequality
is used only for nonempty subsets. If \(A\) is not in \(\mathcal F\), its
largest weight is greater than \(C/m\), since \(A\) has at most \(m\) items
and its total weight exceeds \(C\). Delete a largest-weight item, breaking
ties by the fixed item order. Equation (5) shows that the remaining subset is
in \(\mathcal F\).

Map each originally feasible subset to itself, and each infeasible rounded
subset to the subset just obtained by deletion. A given \(T\in\mathcal F\)
has at most \(m+1\) preimages: \(T\) itself and at most one possible
\(T\cup\{i\}\) for each item \(i\). Therefore
\[
 |\mathcal F|\le|\mathcal F'|\le(m+1)|\mathcal F|.     \tag{6}
\]
This estimate is independent of the numerical capacity and the placement of
the boundary relative to the weights.

Compute all prefix counts
\[
 D(j,b)=\#\{A\subseteq\{1,\ldots,j\}:\sum_{i\in A}v_i\le b\},
 \qquad 0\le j\le m,\quad 0\le b\le m^2,
\]
using \(D(0,b)=1\) for \(b\ge0\), \(D(j,b)=0\) for \(b<0\), and
\[
 D(j,b)=D(j-1,b)+D(j-1,b-v_j).
\]
There are \(O(m^3)\) additions, and every count is at most \(2^m\). Ordinary
integer arithmetic therefore pays for this table in polynomial bit time and
space, for instance \(O(m^4)\) bit operations for its additions.

Use the table to unrank a uniform integer in
\(\{0,\ldots,D(m,m^2)-1\}\), producing an exactly uniform member of
\(\mathcal F'\). The rank is sampled exactly with fair bits: draw
\(\lceil\log_2 D(m,m^2)\rceil\) bits and reject integers outside the range.
Unless the range has one element, the expected number of such draws is less
than two. The singleton case is deterministic. At an unranking step, the
counts of the two possible final item choices give consecutive rank intervals;
choose the interval containing the current rank and subtract its lower
endpoint. This proves exact uniformity without a floating-point probability.

Test the selected subset against the original weights. If it is infeasible,
draw another independent uniform rank. By (6), at most \(m+1\) proposals are
needed in expectation. Every feasible subset had the same proposal
probability, so the first accepted subset is exactly uniform on
\(\mathcal F\). All rejections, rank draws, comparisons and unranking steps
have now been counted. There is no deterministic bound on the number of fair
bits or retries, but both have polynomial expectation, and termination occurs
with probability one.

Combining this sampler with (3) proves the stated theorem for
\(\mathcal S(X,y)\). The selected item labels immediately give each prime
exponent and hence the complete factorization. Their product has at most
\(\log_2X+1\) bits after acceptance. No factorization of a newly encountered
unfactored integer is called.

## Exact dyadic shells

Assume \(y\ge2\), and put \(L=1+\lfloor\log_2X\rfloor\). Partition
\(\mathcal S(X,y)\) according to the odd part of an integer. Each nonempty
chain is
\[
 a,2a,4a,\ldots,2^j a\le X,
\]
where \(a\) is odd. Its largest member is in \((X/2,X]\), and no other member
is. Every chain has at most \(L\) members. Hence
\[
 \frac{|\mathcal S(X,y)\cap(X/2,X]|}{|\mathcal S(X,y)|}\ge\frac1L.
\]
Rejecting accepted smooth integers outside the shell costs at most \(L\)
further trials in expectation and preserves exact uniformity. Equivalently,
reuse the same rounded table and accept a proposal only when its product lies
in the shell; its success probability is at least \(1/((m+1)L)\).
This argument is specific to a dyadic shell containing the end of every
power-of-two chain. It asserts neither nonemptiness nor a sampling bound for
an arbitrary short interval or a prescribed residue class.

## Quarter-exponent scope and existing samplers

Let \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If
\(y\le\exp(O(Q_N))\) and \(\log(2X)\le\exp(O(Q_N))\), the proved
polynomial expected bit bound is \(\exp(O(Q_N))\). This is an actual
exact-distribution sampler at that cost, with deterministic polynomial space
in the same numerical parameters. It is not a factoring algorithm.

The repo already has the [exact tilted smooth-shell
sampler](../wimmelbilder/notes/tilted-smooth-shell-source.md), which is faster
in its stated range: polynomial expected work in \(k=\operatorname{bitlength}X\)
under \(k^4\le B\) and \(B^{\operatorname{bitlength}k}\le X\). Thus the present
elementary alternative does not improve the smooth marginal acquisition
cost in the ordinary quarter-scale regime where that theorem applies. Its
advantage here is a uniform, all-cutoff proof with no smooth-density estimate.

The different exact-uniform and approximate-rank guarantees in
[Bach–Sorenson, Sections 3 and 5](https://link.springer.com/article/10.1007/s40993-026-00799-y)
should also be kept distinct. No novelty or priority claim is made for this
knapsack application. The earlier FPTAS argument would have given a prescribed
total-variation error; Dyer's rejection method gives the exact law directly.

Sampling an integer with a known factorization is not the same as sampling it
with a saved square root modulo an unfactored \(N\). Nor does the present law
give a lower bound for an additional modular matching condition. To use these
outputs in the factoring program one still needs a paid map to its records,
the correct conditional saved-root fibers, and a lower bound for the joint
success probability. These requirements have not been acquired here. The
all-input expected \(L_N[1/4,O(1)]\) factoring goal remains open.
