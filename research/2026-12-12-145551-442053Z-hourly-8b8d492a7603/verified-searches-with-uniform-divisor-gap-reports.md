# Verified searches using uniform reports from divisor gaps

Alexander Kolpakov — Thanksgiving 2026

Uniform samples from a hidden divisor gap can contain much more information than one modular bin. Nevertheless a verified search using such samples can sometimes be simulated by trying a short list of ordinary integer intervals. For any integer input this works at a fixed number of public cutoffs. On a distinct-prime semiprime it works simultaneously at every location in a prewritten dictionary, with polynomial dependence on the dictionary size. The client may choose among those locations adaptively and apply arbitrary public computations to each sampled integer. This is a reduction for verified outputs, not an exact sampler for the single unknown gap.

Fix an integer \(n\ge4\). At a public rational \(1\le t<n\), let \(d\le t<e\) be its consecutive positive divisors of \(n\). The primitive draws an integer uniformly from \([d,e)\). A client may retain that draw, request any public computable marks of it, and use shared public randomness in those marks. Fresh draws are independent conditional on the chosen cutoff. Reusing a draw means reusing its stored integer; it does not mean resampling it. No additional factor-dependent mark or unspecified coupling between fresh draws is included.

Suppose the client has a public work cap \(C\), makes at most \(T\ge1\) fresh draws, and returns a verified proper divisor with probability at least \(0<\eta\le1\) under the true law. Include the costs of reading the rational cutoffs, all written reports and their public computation in \(C\). Put \(L=\operatorname{bitlength}(n)\) and \(R=\lceil64T/\eta\rceil\). All unsuccessful guesses below are run with the same public caps, and every proposed output is checked by division. Malformed requests terminate their particular simulation.

## An integer mesh and a fixed number of cutoffs

For a positive integer bound \(B\), start the grid at 1 and repeatedly replace \(k\) by
\[
                         k+\max(1,\lfloor k/R\rfloor),
\]
clipping the final endpoint to \(B+1\). Add zero as a separate value when needed. There are \(O(R\log(2B))\) points. Below \(2R\) each step has length one; above it every step increases the value by a factor at least \(1+1/(2R)\). In every half-open integer bucket, either there is just one integer or the difference of any two integers is less than the smaller one divided by \(R\). In particular every integer length has a lower grid representative with relative deficit at most \(1/R\), and zero is represented exactly.

Write \(a=\lfloor t\rfloor\). The hidden interval is
\[
                         [a-l,a+r),\qquad l=a-d\ge0,\quad r=e-a\ge1.
\]
Enumerate the lower grid representatives of \(l\le a-1\) and \(r\le n-a\). One candidate interval is contained in the true interval and loses at most \((l+r)/R\) sites. Its uniform law is therefore within total variation \(1/R\) of the true law. All candidate endpoints are ordinary public integers, and an exact uniform draw requires expected polynomial bit work. No endpoint is required to divide \(n\).

For \(c\) fixed public cutoffs, enumerate all tuples of these candidate intervals. There are
\[
                           O((RL)^{2c})                                      \tag{1}
\]
tuples. One tuple approximates every requested gap simultaneously. Use that tuple throughout a simulated client run. Couple each fresh draw until the first failure; at most \(T/R\) of probability is lost over the complete adaptive transcript. On the event of agreement, all subsequent marks of a reused integer agree as well. Thus the correct tuple preserves success probability at least \(\eta-T/R\).

Running every tuple, with fresh client randomness, succeeds with probability at least this amount: an earlier accepted proper divisor is already a success, and otherwise the correct tuple is eventually run. Repeating entire passes gives expected work polynomial in \(C,T,L,1/\eta\) for fixed \(c\). This holds on arbitrary inputs, including repeated prime factors. If the number of cutoffs grows, the exponent \(2c\) in (1) must be charged.

## A whole dictionary on a semiprime

Now suppose \(n=pq\) with distinct primes \(p<q\). Primality, squares and bounded inputs may be handled separately. Supply a list of \(m\) rational cutoffs before the client runs; the client may subsequently choose locations from this list adaptively. Replace each by its integer part \(a_j\). The only three true gaps are
\[
                             [1,p),\quad[p,q),\quad[q,n).
\]
We construct \(O(m+RL)\) candidates for all their laws and all address classifications at once.

Let the public integer parameter \(u\) range through \(2\le u\le U=\lfloor\sqrt n\rfloor\), and define
\[
                v(u)=\lceil n/u\rceil,\qquad G(u)=v(u)-u\ge1.                \tag{2}
\]
The three virtual gaps are \([1,u),[u,v(u)),[v(u),n)\). They are nonempty and partition the integers in \([1,n)\). They equal the physical gaps at \(u=p\).

Partition the integer parameter range using three kinds of boundaries. First insert the mesh bucket boundaries for \(u\). Second insert every boundary at which \(G(u)\) leaves one of its mesh buckets. The function \(G\) is strictly decreasing. For an integer threshold \(b\),
\[
       G(u)<b\quad\Longleftrightarrow\quad u(u+b-1)\ge n.                  \tag{3}
\]
Thus these boundaries are computed exactly by integer square roots or binary search, with polynomial bit work per boundary. Finally insert the dictionary seams
\[
                            a_j+1,qquad \lceil n/a_j\rceil,              \tag{4}
\]
when they lie in the parameter range. The first determines whether \(a_j<u\); the second determines whether \(v(u)\le a_j\). These include equality cases with the required half-open conventions. There are \(O(m+RL)\) boundaries in total. Choose the leftmost integer \(u_0\) of every nonempty run; compute its virtual endpoints and classifications using (2). No factorization enters this construction.

Consider the run containing \(p\). Its representative satisfies \(u_0\le p\), so \(v_0=v(u_0)\ge q\). Its first and last gaps are subsets of the true ones, while its middle gap contains the true middle gap. The common \(u\)-bucket gives
\[
                       \frac{p-u_0}{p-1}\le\frac2R.
\]
The common \(G\)-bucket, with \(g=q-p\) and \(G_0=v_0-u_0\), gives
\[
     \frac{G_0-g}{G_0}\le\frac1R,qquad
     v_0-q\le G_0-g\le G_0/R\le n/R.
\]
Since \(q\le n/2\), the last gap loses a fraction at most \(2/R\). These are the exact total variations of the three nested uniform laws. The seams (4) ensure that every dictionary address selects the same one of these three cases as at the true parameter. Hence every allowed fresh call differs by at most \(2/R\), uniformly in the previous transcript. The complete transcript differs by at most \(2T/R\), including all reused-word marks.

For clarity, very small native gaps need not be entrusted to rounding. Before compiling the list, enumerate integers \(1\le g\le\min(2R,n)\). Whenever \(g^2+4n\) is a square, test the two numbers \((\sqrt{g^2+4n}\pm g)/2\) for integrality and proper divisibility. This finds every genuine gap in that range with \(O(R)\) polynomial-bit tests. The mesh construction is valid there too: its small buckets are singletons. All boundaries and candidates use only \(O(L+\log R)\)-bit integer arithmetic; the finite list, not the numerical interval \([2,U]\), is enumerated.

Thus a verified client with a prewritten dictionary can be run on all \(O(m+RL)\) candidates and retains success at least \(\eta-2T/R\). Its total expected cost, after repetitions, is polynomial in \(C,T,m,L,1/\eta\). In particular this preserves the class \(\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\) when all these supplied resources fit that class.

## What the reduction does and does not supply

The retained word may be reported in full, through correlated multiples \(a y,(a+h)y\bmod n\), through shifted or modulated bins, or with the side report \(y\bmod r\). Data processing cannot increase total variation. Public choices of these reports can be adaptive, and the same word can be reused. No Fourier coefficient estimate or enumeration of residue classes is needed for this transfer.

The unconditional mixture over candidate intervals is not asserted to approximate the true gap law. Only one unknown candidate has the needed transcript guarantee, and verification allows the simulations to be tried without identifying it. A fixed dictionary must actually be written and paid for before the run. A strategy that generates new cutoff addresses adaptively can cross the unknown endpoints \(p\) or \(q\); its seams are not in (4). The preceding proof does not give a polynomial bound on the union of seams over all such branches.

Trying a common hidden-parameter grid for verified clients has a prior arithmetic example in the [adaptive quadratic-bank simulation](https://github.com/sashakolpakov/wimmelbilder/blob/c880e01d4dc8e719e5d96fc8cf8f89378f6acf0a/research/2026-12-12-101950-898594Z-hourly-f4ff3eb37856/seeded-quadric-simulation-of-one-unlabelled-quadratic-bank.md). Here the new ingredients are direct total-variation control of entire integer intervals, separate meshes for the endpoint and the middle-gap length, and exact dictionary seams. No all-input factorization algorithm or truthful sampler for an unknown gap is inferred.

## Exact finite controls

A preregistered standard-library checker tested 81,200 length representatives and 12,006 addressed meshes on all integers from 4 through 90. It then compiled 540 dictionary cases on every distinct odd-prime pair through 31, including dictionaries containing the exact divisor endpoints, all integer addresses, and a public three-address dictionary. All 6,423 compiled runs agreed with independent enumeration of their signatures, and 44,660 address classifications and 1,620 three-gap comparisons passed the exact rational bounds. The largest observed semiprime total variation was \(3/14\); the deliberately small mesh parameters were 2, 3, 5 and 11. The discriminant controls made 1,882 tests, returned 87 proper pairs and rejected two trivial pairs. An initial checker assertion that mistakenly treated every square discriminant as proper was corrected to implement the manuscript's verification rule; that failed invocation produced no result. These are rounding and finite-law controls, not measurements of unknown gaps or large-input factoring benchmarks.
