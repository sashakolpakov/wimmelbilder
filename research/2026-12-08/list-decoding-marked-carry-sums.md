# List decoding a marked carry sum

This is a sufficient measurement theorem and an exact short-block algorithm. For the full arithmetic word the measurement is an assumption. The theorem specifies the polynomial, where it must be evaluated, how often the answers must agree, how to find every candidate polynomial at the stated cost, and how to verify a decoded answer.

## The physical sum

For an odd composite \(N\) of bit length \(L\), take all odd addresses \(a\in[3,\lfloor\sqrt N\rfloor]\). Use the public \(L\)-bit word \(N\) and initial carry zero. The terminal carry \(S(a)\) is the unique representative in \([0,a)\) satisfying \(2^L S(a)+N=0\bmod a\). Hence \(S(a)=0\) exactly at the proper divisors in this address interval. Each address has one trajectory. This is a single nonempty search domain on every odd composite. Taking the initial carry to be free changes the population of terminal states. [Exact carry transfer](wimmelbilder/notes/carry-state-compiler-path.md#5-a-closed-carry-transfer-family-and-its-exact-limitation)

Fix a supplied dyadic lower bound \(0<\rho\le1\). Put
\[
 J=\lceil4L/\rho\rceil,\qquad B=L+1,\qquad C=B(LJ+1),\qquad D=(L+1)C-1 .
\]
Choose one deterministic prime \(p\) with \(n=p-1-L\ge128(D+1)/\rho^2\). For example, take the first prime above the corresponding integer threshold. Bertrand's bound and trial division price this search in time polynomial in \(L,1/\rho\). Use the prime field and the distinct nonzero tags \(r_i=i+1\), \(0\le i<L\). The allowed nodes are all field elements except zero and the \(L\) values \(-1/r_i\).

Draw \(h_0,\ldots,h_{L-1}\) independently and uniformly from \(\{1,\ldots,J\}\). Write \(a_i\) for the binary digits of \(a\), \(h(a)=\sum_i h_i a_i\), and \(\operatorname{wt}(S)\) for the number of one bits in the unsigned \(L\)-bit carry. The requested polynomial is
\[
 F_h(Z)=\sum_a Z^{C\operatorname{wt}(S(a))+B h(a)}
              \prod_{i:a_i=1}(1+r_i Z) \quad\in\mathbb F_p[Z].
\]
Its degree is at most \(LC+BLJ+L=D\). At an allowed node \(z\), the one-bit weights are \(z^{Bh_i}(1+r_i z)\) on address bit \(i\) and \(z^C\) on each terminal bit. Zero bits carry weight one. All these field elements are nonzero. Modular powering and sampling use polynomial work in \(L,1/\rho\); the complete sum over addresses is the measurement whose full-length cost is open.

## Reading a witness from a polynomial on the list

Apply isolation to the nonempty family of addresses with \(S(a)=0\). With all \(h_j\), \(j\ne i\), fixed, there is at most one value of \(h_i\) that ties the best address containing \(i\) with the best address omitting it. If a subfamily is empty, no such tie is possible. Two distinct minima would tie on at least one differing coordinate. Thus a unique minimum occurs with probability at least \(1-L/J\ge1-\rho/4\). This uses the usual weighted isolation argument. [Mulmuley, Vazirani and Vazirani](https://ics.uci.edu/~vazirani/MVV.pdf)

Read coefficients below \(C\) in blocks of \(B\) consecutive degrees, starting at zero. Only addresses with zero terminal carry contribute there. Each such address fills one block with the coefficients of \(\prod_{i:a_i=1}(1+r_i Z)\). On the unique-minimum event the first nonzero block of the true polynomial is precisely that polynomial for one address. Its constant term is one, and its known roots \(-1/r_i\) identify exactly the set bits. For every polynomial on the list, try the same decoding, discard an empty low part, and check the resulting integer for the required range and divisibility. A spurious polynomial can produce a useful answer only if that answer passes the same direct verification. [Related known-root readout](../morerumor/SIGNED_ROOT_LOCATOR_WINDOWS.md)

## What agreement is sufficient

For each fixed composite and the specified field, query all \(n\) allowed nodes once using the same \(h\). Let \(A\in[0,1]\) be the realized fraction of exact field symbols that agree with \(F_h\). Assume \(\mathbb E A\ge\rho\) over the hash and the randomness of this actual batch, and assume its mean source work is at most \(nt\). A fixed response law at each node with the corresponding uniform-node mean bounds suffices. A source whose response law changes with query history must meet the batch assumptions under the schedule used. Malformed responses can be replaced by a fixed field value and charged as errors in the guarantee.

Even when the source is systematically worse on certain marks, \(\mathbb E[A\,1_{\rm unique}]\ge3\rho/4\). The contribution from \(A<\rho/2\) is at most \(\rho/2\), giving probability at least \(\rho/4\) that the minimum is unique and the agreement is at least \(\rho/2\). This argument permits correlation inside a batch and between correctness and runtime.

For completeness, the following elementary version of Sudan list decoding prices extraction. Let \(U=\lfloor\rho n/8\rfloor\) and \(V=\lceil16/\rho\rceil\). Solve the \(n\) homogeneous linear equations \(Q(z,y_z)=0\) in the coefficients of a bivariate polynomial of bidegree at most \((U,V)\). A nonzero solution exists because \((U+1)(V+1)>n\). For every degree-\(D\) or lower candidate \(f\) agreeing on at least \(\rho n/2\) positions, \(Q(X,f(X))=0\) identically. Indeed its degree is at most \(U+VD<\rho n/2\), and all agreeing nodes are distinct roots. [Sudan's interpolation algorithm](https://people.csail.mit.edu/madhu/papers/1996/reeds-conf.pdf)

To list candidates, divide \(Q\) by its largest common power of \(X\), giving a nonzero specialization at \(X=0\). For every field root \(c\) of \(Q(0,Y)\), record the next coefficient \(c\), substitute \(Y=c+XY'\), and divide out the new common power \(X^e\). If \(c\) has multiplicity \(u\) in the specialization, \(e\le u\) because the \(X^u(Y')^u\) coefficient is nonzero. Every \((Y')^j\) term has a factor \(X^j\), so after division the new specialization has degree at most \(e\le u\). The sums of these degree bounds over the children are at most the parent's specialized degree. There are consequently at most \(V\) branches at each depth, counting a child of degree zero when it is created. It has no children of its own. Testing all \(p\) possible roots at each node and recursing through \(D+1\) coefficients costs polynomial work in \(p,D,V,n\). The \(X\)-degree increases by at most \(V\) per substitution. Every polynomial root of degree at most \(D\) follows one of the branches by its successive coefficients, including in positive characteristic with repeated roots. Test the actual agreements at the end.

Each successful event gives a verified factor on the list. Independent fresh whole trials give expected work at most \(4(nt+\operatorname{poly}(p,D,V,n,L))/\rho\), including unsuccessful trials. If the supplied \(\rho\) is efficiently represented, \(\log(1/\rho)=O(Q_L)\), and \(t=\exp(O(Q_L))\), all overhead fits \(\exp(O(Q_L))\), where \(Q_L=L^{1/4}(\log(L+2))^{3/4}\). This is conditional on the agreement and work promises for each required input. For complete recursive factorization use primality testing, extract factors of two directly and require the same uniform bounds on recursive odd composites. No averaging over input integers or choices of coefficient field enters the reduction.

## What can be evaluated on a short block

For a public word \(w<2^k\), the carry table at a fixed odd \(a\) and endpoints \(A,S\in[0,a)\) is equivalently
\[
 \sum_{0\le c<2^k} [ca+A-2^k S=w].
\]
The bounds on \(A,S,w\) make \(c\) unique whenever the congruence holds. There is an explicit transfer retaining **all three** physical words \(a,A,S\). Use a common width \(W\ge k\) with zero padding. Fix \(c\), read the three digits at each position together from least significant to most significant, and initialize a signed carry \(t_0=0\). At position \(i\) require the numerator to be even and put
\[
 t_{i+1}=(t_i+c\,a_i+A_i-2^kS_i-w_i)/2 .
\]
Accept only \(t_W=0\). The signed low-order partial sum is exactly \(2^i t_i\), including when a partial carry is negative. Each digit contribution lies in \([-2^k-1,2^k]\), so \(|t_i|\le2^k+1\) throughout. Two borrow flags impose the strict endpoint comparisons with \(a\); constant many further flags can impose a specified address interval. The disjoint choices of \(c\) and the carry bound give \(O(4^k)\) states per layer. Fixed \(c\) gives one carry path, and each legal physical triple has a unique \(c\).

Physical unary digit weights multiply the appropriate transitions. Fixing \(A=0\) retains the true initial state and gives a sum over the same physical \(a\) that supplies the terminal digits. For two consecutive blocks, at each column evaluate both transition matrices at the same \(a_i\), identify the intermediate carry bit and sum it once. Tensor the internal states and assign each physical mark once. This gives the exact joint operator with the original address and two outer endpoints; a middle endpoint mark may also be retained at the contraction. The width bound from this implementation is the product of the block widths, or \(O(4^{k+\ell})\) for two blocks of lengths \(k,\ell\) with fixed flag counts. Thus one block of length \(O(Q_L)\) is affordable, including its joint digit marks. Full-length composition has no established quarter-cost bound.

The sibling's unmarked-recurrence construction prices individual digit marks from an acquired recurrence at a fixed prime. The ordered-stream construction prices marks on an existing transfer over physical digits. Neither supplies a small representation of the full variable-\(a\) sum here. The unmarked carry message already composes exactly for any fixed \(a\); the cost under discussion is summing it over that address with the stipulated weights. [Rational carry projection](../morerumor/RATIONAL_CARRY_PROJECTION.md#reading-every-individual-binary-bit-from-the-unmarked-expression) · [Ordered physical transfer](../morerumor/STREAMING_HADAMARD_STATE_PREPARATION.md) · [Fixed initial carry and supplied selector prefix](wimmelbilder/notes/carry-mask-composition.md#3-fix-the-initial-state-and-a-low-selector-prefix)
