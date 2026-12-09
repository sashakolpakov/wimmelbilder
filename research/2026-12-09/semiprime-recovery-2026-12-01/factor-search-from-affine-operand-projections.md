# Operand projections from the original partial-product rank

This finite statement gives a different receiver for a small quadratic rank on an affine chart of a written multiplication circuit. It enumerates actual operand values, rather than assignments to all remaining wires or quadratic-character frequencies. The chart and its acquisition must be paid. No all-input arithmetic bound on the resulting operand dimensions is proved here.

## 1. The written interface and the exact rank

Let the original unsigned operand bits be x_1,...,x_a and y_1,...,y_b, with their original place values. Require the FULL rectangular family of partial-product equations

    q_ij = p_ij + x_i y_j = 0,     1<=i<=a, 1<=j<=b,

over F_2. The p_ij are original wire coordinates. For example, the nested loops in [the written schoolbook constructor](/Users/sasha/rumor/wimmelbilder/code/boolean_linear_closure.py:217) create every one of these gates before adding columns. The [Artin--Schreier packing note](/Users/sasha/rumor/semiprime-recovery-2026-12-01/artin-schreier-packing-of-integer-multiplication.md:13) also specifies an exact full product and these partial-product gates. Merely checking truncated product columns is not this interface.

Suppose a supplied affine chart in the ORIGINAL wire space is parameterized by w=w_0+Mt, t in F_2^h. Redundant parameters may first be removed. All x_i,y_j,p_ij remain known affine readouts of t. The chart may contain invalid wire assignments; it need only contain a proper factor pair for the receiver below to succeed. Its construction, written size S, and readouts are included in the cost.

Let U and V be the spans in (F_2^h)^* of the linear parts of the x_i and the y_j respectively. Put

    u=dim U,    v=dim V,    c=dim(U intersect V).

The span of the restricted q_ij modulo affine polynomials has dimension exactly

    r_pp = uv - c(c+1)/2.                                      (1)

Proof. In the Boolean quotient t_l^2=t_l, multiplication of two linear forms modulo affine polynomials is the alternating product. Thus quadratic polynomials modulo affine polynomials identify with the exterior square of the space of linear forms. The affine p_ij and all operand offsets disappear from this quotient, and the required span is U wedge V. Write U=C direct-sum A and V=C direct-sum B, where C=U intersect V; C,A,B are jointly independent. The four independent parts are C wedge C, C wedge A, C wedge B, and A wedge B. Their dimensions are c(c-1)/2, c(u-c), c(v-c), and (u-c)(v-c). Their sum is (1).

Consequently (1) is measurable by ordinary linear algebra on the operand readouts, in polynomial work in the written chart, without listing all quadratic coefficient vectors. If a measured quadratic span contains EVERY restricted original q_ij and has dimension at most r, then r_pp<=r. This inclusion is needed: the rank of another equivalent equation presentation does not by itself supply that inequality.

## 2. Enumerate the smaller operand image

Put d=min(u,v). If u<=v, the expression in (1) is minimized, subject to c<=u, at c=u and v=u. Therefore

    r_pp >= d(d-1)/2,
    d <= floor((1+sqrt(1+8r_pp))/2).                            (2)

Compute a basis of the smaller operand's actual affine image. Enumerate its 2^d distinct bit words, interpret each with the original place values as an integer D, and test

    1<D<N and D divides N.                                    (3)

If the chart contains a proper factor pair, the enumerated operand image contains one of its proper divisors, so (3) finds a factor. No completion of the other wires, count of extensions, or unique-fiber promise is needed. Conversely every returned D is valid even if that particular operand value had no accepting extension on the chart. The receiver is simply allowed to discard constraints before applying an exact final divisibility test.

The total work is 2^d poly(S,L), where L is the input bit length. A containing original-error rank bound r therefore gives 2^O(1+sqrt(r)) poly(S,L). Directly measuring d is at least as useful as this sufficient rank test. At r_pp=0, (2) only forces d<=1; at d=0 the image contains one actual word and that one word is checked.

## 3. The retained-original-equation isolation corollary

The [random affine isolation note](/Users/sasha/rumor/semiprime-recovery-2026-12-01/random-affine-isolation-of-the-divisor-core.md) explicitly retains the ORIGINAL quadratic equations after its degree-d consequence computation and affine reparameterizations. Choose its product variant with all of the partial-product equations above, and exact full product c*q=N. Let n_N be its original number of variables, d_N>=2 the inference cap, and R_N>=0 a public rank cap. Here rank means the span modulo affine polynomials of ALL restricted original quadratic equations on the final chart, or another explicitly measured span containing them.

Suppose these public parameters are acquired within the attempt budget and

    d_N log(n_N+1) + sqrt(R_N+1) = O(Q_N),
    Q_N=(log N)^(1/4)(log log N)^(3/4).                         (4)

Let I_N be the singleton event for exactly the public candidate-bit hash law in that note, including the possibility of a width-draw abort. If, for every sufficiently large odd composite N,

    Pr(original quadratic rank <= R_N after that computation | I_N)
        >= exp(-a Q_N)                                       (5)

for a fixed a, a capped attempt runs the stated n_N^O(d_N) inference, measures the rank, rejects if the cap fails, and otherwise uses the operand-image receiver. Sound affine consequences preserve the isolated valid factor pair in the chart. Equations (1)--(2) therefore make the accepted attempt cost exp(O(Q_N)), and it succeeds whenever the joint event in (5) occurs.

The isolation note proves Pr(I_N)>=3/[32(L+1)]. Thus the joint success probability is at least 3 exp(-aQ_N)/[32(L+1)], and independent retries give expected exp(O(Q_N)) work. This replaces that note's sufficient linear-in-R rank invoice by the square-root term in (4); it does not strengthen its proved isolation probability or prove the new conditional rank hypothesis. Finite exceptional inputs, recursive verified splitting, primality tests, and capping are handled as in that note, with the hypothesis required at every composite recursion input. No decision that a hash was actually singleton is required.

For a divider presentation, polynomial-time witness equivalence with a multiplication circuit does NOT transport the rank hypothesis. One must construct and price the full-product presentation BEFORE the inference and measure its retained original errors, or separately prove the required rank inclusion on the chosen chart.

## 4. What remains a source obligation

A paid chart of written/acquisition cost exp(O(Q_N)) with d=O(Q_N) suffices for the stated receiver. The condition r_pp=O(Q_N^2) is one sufficient way to obtain it, weaker than the O(Q_N) rank target for literal 2^r enumeration. All attempted branches, chart constructions, rejected caps, rank computations, and image searches must be charged. In a randomized source, its good-chart probability must be proved for the actual law at every input; neither a favorable instance nor a marginal isolation statement proves the needed joint event.

Nonlinear substitution p_ij=x_i y_j makes these errors identically zero while allowing both operand images to remain large. It is outside the theorem: the original p_ij then have nonlinear, rather than affine, readouts. Likewise, dropping original errors, changing to equivalent generators, or using nonlinear operand readouts requires a new inclusion or receiver argument. The result is about a supplied affine chart and the full original rectangular partial-product span, not a presentation-independent rank of the factor relation.

No new arithmetic experiments or simulations were used. No uniform bound on d, r_pp, the chart acquisition cost, or the conditional probability in (5) is established here.
