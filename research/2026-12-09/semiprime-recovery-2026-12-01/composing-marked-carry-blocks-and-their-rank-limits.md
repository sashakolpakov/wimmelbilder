# Marked carry blocks: a paid operator, its composition, and a recurrence limitation

Short arithmetic carry blocks admit a written marked operator that retains the same multiplicand and both carries. This is stronger than separately evaluating scalar prefix sums. Its direct composition still has exponential dependence on the total block length. In the synchronized physical bit order, some true-initial-state OPEN prefixes have exponentially large ranks, so exact span reduction in that order cannot give a uniform quarter bound. Constant-coefficient recurrences in the physical multiplicand index also have precise exponential-order obstructions, even for simple terminal marks. These statements identify a concrete composition question for the all-input classical L_N[1/4,O(1)] factorization target; they do not establish that target.

## The exact block relation

Let 1<=k<=L, M=2^k, and 0<=w<M. The multiplicand a is a positive odd integer below2^L. Incoming and outgoing carries A,S also have L bits and satisfy 0<=A,S<a. Define

`F_(k,w)(a,A,S) = sum_(0<=c<M) 1{c a+A-M S=w} 1{A<a} 1{S<a}`.

Each feasible triple has exactly one c, so F is a Boolean indicator. Conversely, for fixed odd a and incoming A, the congruence `M S+w=A mod a` has exactly one S in[0,a); its associated c=(MS+w-A)/a lies in[0,M). Thus this is the guarded permutation relation, including its actual integer guards. All sums and equalities above are over integers before any finite-field or rational weights are applied. Unary masks may additionally restrict a to any supplied interval and pin either carry to a supplied word.

The known [fixed-a composition](../wimmelbilder/notes/carry-state-compiler-path.md#5-a-closed-carry-transfer-family-and-its-exact-limitation) proves its semantics. The construction below supplies a finite marked representation with an explicit dependence on k.

## A written bit operator with O(4^k) states

Fix c in[0,M). Read the L triples `(a_i,A_i,S_i)` least-significant bit first. Start an integer carry t_0=0. At layer i require

`t_i+c a_i+A_i-M S_i-w_i` to be even,

and put

`t_(i+1)=(t_i+c a_i+A_i-M S_i-w_i)/2`.

Accept exactly when t_L=0. Multiplying these recurrences by2^(i+1) and telescoping shows that acceptance is equivalent to the stated integer equation. There is no overflow convention or modular substitute for it. The invariant `|t_i|<=M+1` is sufficient: the added digit expression lies between -M-1 and M. Thus there are O(M) signed carry states for fixed c.

Two binary borrow flags implement A<a and S<a. Start both at0, perform the ordinary low-to-high subtractions A-a and S-a, and require both final borrows to equal1. Pin a_0=1. Additional lower and upper bounds on a use two more borrow flags, a constant factor. Fixed values of A or S are ordinary unary zero/one masks. Every feasible physical triple has a unique carry/borrow path for its unique c.

Take the direct sum over all M choices of c. This gives O(M^2)=O(4^k) states and O(L M^2) sparse transition entries, up to absolute constants from the comparisons. A layer has at most eight physical input triples for each state. Multiply an entry by arbitrary supplied unary weights on its three physical bits. Contracting the chain computes the FULL marked sum over all retained a,A,S in O(L4^k) ring operations. The initial carry can in particular be the true fixed A=0; it is not averaged out by this construction.

The construction works over any explicitly supplied finite field, charging its field-operation cost. For rational weights, clear one denominator for each of the two choices at every marked bit. Their product has bit length bounded by the total written mark length. There are at most2^(3L) physical triples, each contributing a product of O(L) written weights, so exact numerator lengths have only an additional O(L) counting overhead. The resulting bit work is `4^k poly(L, written mark length)`. Negative or zero weights cause no counting or uniqueness problem.

## Shared-a composition is exact, and its current price is explicit

For a second block of length ell and word v, with k+ell<=L, compose by the SAME a and the SAME intermediate carry B:

`sum_(0<=B<a) F_(k,w)(a,A,B) F_(ell,v)(a,B,S)`

`= F_(k+ell,w+2^k v)(a,A,S)`.

Indeed the equations `2^k B+w=A+a c1` and `2^ell S+v=B+a c2` give the combined selector c1+2^k c2. The guarded permutation property gives the unique intermediate B whenever the combined relation holds. This is also a bijection of the actual internal paths.

At each bit layer take the product of the two transition states, use the same a_i in both, and sum over the single common B_i. Any weight on B_i is placed once; any weight on a_i is also placed once. This produces the marked composition without resetting a, replacing B by an independent copy, or multiplying marginal scalar sums. Its width is O(4^(k+ell)); the cost of all failed transitions and the intermediate summation is included. Iterating gives a valid full operator, but not a quarter-exponent bound. Any reduction of this product cost must itself be acquired and priced; the open-prefix rank bound below rules out a uniform small width in this particular synchronized order.

The simpler true-initial-state prefix calculation has a useful explicit form. If w is odd, enumerate odd c<M and put

`a0=[w c^(-1)]_M`, `A_c=(a0 c-w)/M`, `a=a0+M t`, `S=A_c+c t`.

Here 0<=A_c<c, and the a interval gives one t interval. Terminal-bit marks can be summed by a residue digit DP modulo c. Simultaneous a-bit and S-bit marks use the multiplication carry `d_0=A_c`, `s_j=(d_j+c t_j) mod2`, `d_(j+1)=floor((d_j+c t_j)/2)`, with 0<=d_j<c. Two range-borrow bits handle t. After L-k free t digits, feed k zero digits to flush d and read the remaining S bits. The total number of carry states over odd selectors is `sum_(c odd<M)c=M^2/4`. This independently prices the O(4^k) marked prefix aggregate and explains why it is affordable for k=O(Q_N).

## One terminal bit defeats a small direct-a rational recurrence

Fix k>=1 and odd w<M. For each positive odd a let c be the unique odd representative `[w a^(-1)]_M` and define `S_k(a)=(a c-w)/M`. This is the outgoing state from the true initial state0; it satisfies 0<=S_k(a)<a. Put

`f(a)=(-1)^S_k(a)` for odd a, and `f(a)=0` for even a.

This is only a mark on the least significant terminal bit, not an arbitrary complicated terminal function. For odd a=a0+M t, the selector c is unchanged and `S_k(a)=S_k(a0)+c t`. Since c is odd,

`f(a+M)=-f(a)`.

For any positive starting address b, the generating function of the shifted sequence is therefore

`G_b(U)=sum_(j>=0) f(b+j)U^j = P_b(U)/(1+U^M)`,

where P_b consists of its first M entries, has degree<M, and is nonzero. Over Q, `1+U^M` is the cyclotomic polynomial Phi_(2M) and is irreducible. For completeness, replacing U by V+1 gives a polynomial with leading coefficient1, every other coefficient divisible by2, and constant coefficient2 not divisible by4; Eisenstein at2 applies because M is a power of two. Hence the fraction is reduced.

The minimal order of a constant-coefficient Q-linear recurrence for this sequence is exactly M. The denominator supplies order M. Conversely any lower-order recurrence would supply a denominator of smaller degree for the same reduced rational series, impossible.

The conclusion is already forced by a finite window. If a recurrence of order r<M holds from its usual first index r through the first2M entries, there are polynomials D,H with D(0)=1, deg D<=r and deg H<r such that `D G_b-H=0 mod U^(2M)`. Multiplying by1+U^M gives

`D P_b-(1+U^M)H=0 mod U^(2M)`.

Its degree is at most M+r-1<2M, so it is identically zero. Coprimality forces1+U^M to divide D, a contradiction. The order claim does not permit delaying the recurrence until after the entire observed window.

If only odd candidate addresses are indexed, the antiperiod is M/2. The same proof gives exact rational recurrence order M/2, already forced on M consecutive odd candidates. Thus removing the zero-filled even positions does not eliminate exponential growth. The unmarked sequence on odd candidates is constantly1 and has order1; a single terminal mark causes the increase.

There is an exact arithmetic interpretation of this one-bit mark. Write `[w a^(-1)]_(2M)=c+M e` with e in{0,1}. Since `a(c+M e)-w=M(S_k(a)+a e)` and a is odd, e equals S_k(a) modulo2. Thus, on a supplied canonical a interval I, the marked sum is `2 C_(2M)(I,[0,M))-#(odd addresses in I)`, where C counts the actual inverse-rectangle points. For longer integer intervals use their periodic extension. A single terminal carry-bit sum is therefore already a two-sided inverse-window count at the next binary precision. The sparse two-term denominator above does not itself price that scalar count.

This diagnostic is restricted to constant-coefficient rational recurrences in the PHYSICAL a ordering. It is not a lower bound on an isolated scalar sum, a different digit/tree ordering, polynomial-coefficient recurrences, or finite-characteristic rational coordinates in a packed exponent. In particular the [sibling rational projection theorem](../../morerumor/RATIONAL_CARRY_PROJECTION.md) has its own fixed-prime exponent-coordinate and independent-leaf hypotheses; the displayed rational recurrence here is not that acquired object. Nor is this prefix parity tensor the final endpoint-conditioned factor indicator.

## The synchronized open-prefix rank is genuinely large

Let N be odd, X=floor(sqrt(N)), and choose H=2^k to be the largest power of two satisfying2H^2<=X+1. For sufficiently large N, k>=1. Put w=N mod H. Restrict the true-initial-state prefix tensor F_(k,w)(a,0,S) to odd a in[3,X]. Its physical columns are the synchronized pairs (a_i,S_i), read from low bits to high bits. The following result is for this explicit order and this OPEN outgoing state.

For EVERY odd c<H let `a0(c)=[w/c]_H` and `e_c=(a0(c)c-w)/H`. Then 0<=e_c<H. Vary t over the H integers H,...,2H-1. The addresses and their unique outgoing states are

`a=a0(c)+H t`, `S=e_c+c t`.

All selected addresses lie in[3,X], since a<=2H^2-1<=X. At the cut after the first k physical columns use rows

`(a_low=a0(c), S_low=(e_c+c t) mod H)`

and columns

`(a_high=t, S_high=floor((e_c+c t)/H))`.

The H^2/2 rows are distinct: c determines a0 bijectively, and for fixed odd c the low state runs bijectively through all H residues as t varies. The columns are also distinct. At fixed t, increasing the odd c by at least2 increases e_c+c t by at least2t-(H-1)>H, so its high quotient strictly increases.

Combining the row from (c',t') with the column from (c,t) fixes a=a0(c')+H t. Its unique outgoing state is e_(c')+c' t. Matching its low bits to the chosen row forces t=t', because c' is a unit modulo H and both t,t' are in one H-term interval. Matching the high bits then forces c'=c by the preceding strict-increase argument. The selected minor is therefore the H^2/2-dimensional identity.

The unfolding has rank exactly H^2/2 over EVERY field: that is also the total number of possible rows with an odd low a. Nonzero unary bit marks rescale rows and columns by nonzero factors and preserve this rank. Maximality of H gives `H^2>(X+1)/8`, so this rank is Theta(sqrt(N)), with k=L/4+O(1), L=bitlen(N). A left-associated scheme that forms these open-prefix tensors and compresses them exactly in this synchronized order cannot keep all widths exp(O(Q_N)). The obstruction holds with the true initial state0 and the actual public low word.

There is an approximation version over the reals or complex numbers for the UNWEIGHTED tensor. It has exactly one nonzero entry for each allowed odd a, so its squared Frobenius norm is at most X/2. Any matrix approximation of rank at most H^2/4 has squared error on the identity minor alone at least H^2/4. Therefore its squared relative Frobenius error is greater than1/16, and its relative norm error greater than1/4. This follows by projecting the identity onto the approximation's column space, whose dimension is at most its rank. Arbitrary nonzero weights preserve the exact rank statement but not this unweighted norm bound.

Neither result applies after imposing the real suffix/terminal condition BEFORE that intermediate is formed, to a different physical ordering, or to a query-specific scalar contraction. The c=1 branch alone is a shifted equality and becomes simple when corresponding a and S bits are aligned differently. The theorem rejects a specified acquisition plan, not all plans or observable-specific sketches.

## A full Hamming mark also has a large direct-a recurrence

There is a field-independent diagnostic for the uniform terminal mark itself. Choose any 1<=k<=L, independently of the previous section, and put M=2^k, w=N mod M and R0=floor(sqrt(N)). Take any field and z different from0 and1. For this true-initial-state prefix define `h(a)=z^wt(S_k(a))`, where wt is the ordinary binary Hamming weight. Suppose R0>=13M. Choose B to be the largest power of two with `w+6BM<=R0`. Then B=Omega(R0/M), and the eligible progression

`a=w+M(4B+s)`, `0<=s<=2B`,

lies in[3,R0]. Its selector is1 and its terminal state is4B+s. Since these bit positions do not overlap, the sampled values are `z f(s)`, where `f(s)=z^wt(s)`.

No homogeneous constant-coefficient recurrence of order at most B fits f(0),...,f(2B) from its usual first index. To prove this, set `g(s)=f(s+B)-z f(s)`. For 0<=s<B, adding B installs a previously zero bit, so g(s)=0. But g(B)=z-z^2 is nonzero. A putative recurrence of order r<=B for f induces the same recurrence for g through index B, contradicting its B initial zeros.

Now suppose h on ALL odd candidates in[3,R0] had a constant-coefficient recurrence of order r<=B. Extend the sequence using its first r values and its recurrence. The extension agrees with every supplied value. Its r-dimensional companion state, raised to the progression stride M/2, represents the sampled progression; Cayley-Hamilton gives that subsequence a recurrence of order at most r. This contradicts the preceding argument. Consequently the direct-a recurrence order for this uniform Hamming mark is greater than B=Omega(sqrt(N)/2^k). At k=floor(L/3) this is exp(Omega(L)), for every nontrivial field value z.

This is still a representation bound, not a scalar-computation lower bound: f(s)=z^wt(s) itself has a width-one binary-digit product representation. It concerns the SHORT-prefix mark as a function of all physical candidate a, not the full-length k=L divisor selector or every possible contraction of its intermediate states. Together with the open-prefix minor it gives two distinct checks on proposed composition methods; it does not identify a cheap alternative.

## Small rank of the final answer is already known

There is an important distinction between constructing a representation and bounding the rank of the answer it would contain. In the tight dyadic band containing the least prime p of odd composite N, every divisor address is less than2p<=p^2 and hence is a prime. The band contains at most the number of distinct prime factors of N, at most L=bitlen(N), accepted addresses. Its quotient is unique.

The final endpoint-conditioned indicator on the physical a bits is consequently a sum of at most L point indicators. Every unfolding of this tensor has rank at most L over any field, on any proposed tree or bit order. Once the accepted addresses are supplied this is an explicit small representation. Their acquisition, however, is the original search outcome. A low-rank existence statement for this FINAL tensor alone therefore supplies no missing operation.

The theorem needed for the quarter target is constructive: acquire the required endpoint-conditioned representation or marked scalar from the written arithmetic input in exp(O(Q_N)) expected bit work, with all failed searches, intermediate contractions, marks and precision charged. The O(4^k) operator provides actual short-block input for such a theorem. Its unreduced product cost does not provide the required full-length bound. The explicit open-prefix rank and direct-a recurrence diagnostics rule out two proposed uniform compression requirements, while leaving other contraction orders and representations open. No arithmetic target runs or factoring fixtures were used in these proofs.
