# Choosing binary pin orders by parity peeling

For a Boolean system with an **odd** number of satisfying assignments, a local elimination rule finds an ordering whose deficit in the characteristic-two calculation below is within a factor \(2^{\Delta+1}\) of the best ordering. Here \(\Delta\) is the maximum number of pins joining the same two tables. Fanout can be large. For a wire and a bounded-arity gate, \(\Delta\) is at most the gate arity. The rule also recovers one full witness in \(2^r\) times polynomial work, where \(r\) is the number of pins left after elimination.

## Written input and coefficient at zero

Each pin is a binary variable occurring at exactly two distinct local tables. Parallel pins are allowed. Each table is its explicit set of allowed words, represented as a Boolean indicator over \(\mathbb F_2\). At the two endpoints of a pin assign opposite signs to its bit. The gate compiler assigns positive signs to wires and negative signs to gate tuples. Give the \(M\) pins the weights \(1,2,\ldots,2^{M-1}\) in any order and put \(P=2^M\). At each table form a polynomial summing one Laurent monomial per allowed word, with exponent the signed weighted bit sum. Work in \(\mathbb F_2[X]/(X^P-1)=\mathbb F_2[u]/u^P\), \(u=X+1\).

The product's coefficient at zero is the parity of the assignments satisfying every table. Indeed the raw exponent has the form \(\sum_i2^i d_i\), \(d_i\in\{-1,0,1\}\), and has absolute value at most \(P-1\). A highest nonzero digit dominates the sum of the lower digits. Zero modulo \(P\) therefore requires agreement on every pin. In the deterministic wire/gate compiler each accepted input has one transcript. [Compiler with individual occurrence pins](../morerumor/PARITY_CUT_COMPLEXITY.md#a-product-with-the-original-integer-compatibility)

For a nonzero local polynomial \(F\), write \(e(F)\) for its least nonzero \(u\)-degree. Up to multiplication by a unit monomial we can replace negative port signs by positive ones and complement those local bits. The order is unchanged. Write \(A=\sum_F e(F)\). If a factor is zero or \(A\ge P\), the product vanishes. Otherwise the **deficit** is \(k=P-A\). The existing terminal calculation computes the selected coefficient in polynomial work in the written input, \(M\), and numerical \(k\). The proof below also gives a direct algorithm avoiding this numerical calculation once the small core has been found. [Small-deficit calculation](../morerumor/FROBENIUS_PAIRED_RANGE_PARITY.md#a-second-terminal-calculation)

## Reading a local order one position at a time

Process positions from highest to lowest. At the highest remaining pin of weight \(w\), all remaining lower weights sum to \(w-1\). An incident table has slices \(T_0,T_1\). After sign normalization their score polynomials \(F_0,F_1\) have degree strictly below \(w\). The local factor is \(F_0+X^w F_1=(F_0+F_1)+u^wF_1\). The two parts occupy disjoint ranges of \(u\)-degrees. Each lower-bit word has a distinct local score after normalization. Thus the high order bit is one exactly when the two slices coincide, which we call **free on this pin**. In that case replace the table by its common slice. Otherwise the order bit is zero and the remaining order bits come from the XOR of the slices. Complementing an endpoint bit interchanges its two slices and preserves both rules. A nonincident table always contributes zero to that high bit and stays unchanged.

Consequently, for any order on an odd input, let \(a_i\in\{0,1,2\}\) be the number of free endpoints at step \(i\) in this highest-first order calculation. Then

\[
                      k-1=\sum_{i=0}^{M-1}(1-a_i)\,2^i .
\]

Each local table order can also be checked directly. After normalizing all its port signs, the coefficient at \(\sum_{j\in B}2^j\) in the \(u\)-expansion is the parity of the allowed words whose normalized bits are one throughout \(B\). Thus the minimum weight of such a subset with odd parity is \(e(F)\). For a negative-score AND gate this is the smaller of the output weight and the sum of the two input weights. A free wire with at least one occurrence has order equal to its lowest incident weight. Fixing its value makes that wire polynomial a monomial of order zero.

## A local rule and its residual

Pick any pin free at exactly one endpoint. Remove it, retain the common slice at that endpoint, and replace the other table by the XOR of its two slices. This is an exact parity contraction since \(\sum_b T_b U_b=T_0(U_0+U_1)\) when \(T_0=T_1\). An empty table or a pin free at both endpoints certifies even total parity. The rule can detect those conditions without first knowing the parity. An even total may have satisfying assignments.

On an odd input, every legal removal preserves odd total parity. Independence of another free axis persists under either a common slice or an XOR on a different coordinate. If two pins are available, removing one cannot turn the other pin's opposite endpoint free, because two free endpoints would force the total parity to vanish. The orientations of the two removals therefore persist. Evaluation and summation on distinct coordinates commute, even on the same table and even when the two pins have opposite orientations. The two possible removals give the same tables after both steps. This local commutation and termination imply a unique labelled residual for every maximal sequence of legal removals. Equivalently one can move the first removal from one sequence to the front of another, commuting it past earlier removals, and induct. Write \(r\) for the number of pins in this residual.

All tables encountered remain sparse. Slicing only removes words and forming an XOR marginal cannot increase their number. The greedy pass, including the saved tables or backtracking data, uses polynomial bit work in the written input. Enumerate assignments on the \(r\) remaining pins and keep one satisfying the final tables, which exists on an odd input. Reverse a removal at a time. The satisfied common slice accepts either bit and a satisfied XOR has exactly one accepting original slice. This reconstructs a full assignment, including values at fanout wires.

## Comparison with the best order

Fix any pin order, with \(s=\lceil\log_2 k\rceil\). Odd parity ensures \(1\le k\le P\) for every order. The signed digits \(1-a_i\) are in \(\{-1,0,1\}\), and \(0\le k-1<2^s\). Above or at position \(s\), either all digits are zero, or their highest nonzero digit is \(+1\) at a pin \(e\) and **every** lower digit through position \(s\) is \(-1\). Indeed the largest nonzero signed digit dominates all smaller positions. With a \(+1\) at \(e\), even one omitted negative digit at or above \(s\) leaves a sum of at least \(2^s\), even if every other lower digit is \(-1\).

All initial zero digits are genuine one-free-endpoint removals. Complete that prefix in any legal way to obtain the unique residual. Every one of its pins was nonfree at both endpoints at the end of that prefix. Otherwise it could have been removed next on another legal completion. If the high digits are all zero, \(r\le s\).

In the other case, the \(+1\) step at \(e\) takes XOR marginals at exactly its two endpoint tables. The ensuing \(-1\) steps remove axes already free at both ends and change no dependence on any other remaining pin. A residual pin removed in this run must have lost dependence at both endpoints. Both changes must therefore have come from the step at \(e\), so the pin must be parallel to \(e\). Counting \(e\) itself if it belongs to the residual, there are at most \(\Delta\) such residual pins at or above \(s\). At most \(s\) are lower. Hence

\[
               r\le\lceil\log_2 k\rceil+\Delta .
\]

Give the greedy removals the highest weights in removal order and use any order on the residual. Each removed position contributes a zero signed digit. The remaining deficit is at most \(2^r\). Therefore \(k_{\rm greedy}\le 2^r\le 2^\Delta\,2^{\lceil\log_2 k_{\rm opt}\rceil}<2^{\Delta+1}k_{\rm opt}\). Existence of a small-deficit ordering on an odd input with bounded \(\Delta\) now pays for discovering a suitable order and recovering a witness. The argument optimizes permutations of the fixed binary weights on this two-endpoint presentation.

## A supplied order also supports witness recovery

A second algorithm keeps the supplied order and descends from the **lowest** pin. Choose the same bit at its two endpoints, restrict those local tables, discard the opposite signed contributions, and halve the other weights and \(P\). The coefficient at zero is the XOR of the two child coefficients at zero. With unequal bits the raw exponent would be odd. With equal bits, the lost contributions cancel as integers. Record the chosen bit and retain all other restrictions on the two original tables.

Over the ring of half the modulus length, write the parity slices of an incident factor as \(E,O\), so the original is \(E(X^2)+XO(X^2)\). Substitution gives \((E+O)(1+u^2)+u O(1+u^2)\), whose even and odd \(u\)-degrees are disjoint. If its original order is \(e\), both halved slices have order at least \(\lfloor e/2\rfloor\), treating a zero slice separately. Removing a negative low-bit contribution changes the associated half-size slice only by a unit monomial. Each nonincident order halves exactly. Only two factors are incident. Thus every nonvanishing child has deficit at most \(k/2+1\), and the entire descent has deficits at most \(\max(k,2)\). Use the priced terminal to choose an odd child at each of the \(M\) levels.

This distinction matters for marked readouts. Restricting an arbitrary free address wire to one monomial **without** deleting or reweighting its incident pins increases the fixed-layout deficit by its former order. Among \(n\) disjoint remaining two-choice address wires, one has minimum pin index at least \(n-1\). A separate marked call can therefore have deficit at least \(2^{n-1}\) even though the low-pin descent is affordable.

For arithmetic applications, a nonempty divisor band can have even cardinality. A uniform construction still needs a paid odd instance with a suitably small residual, or a separate method that handles its even multiplicities. The local ordering theorem supplies a verifiable cost for the stated odd binary systems. [Parity readouts and arithmetic conditions](parity-readings-of-clipped-inverse-graphs.md)

## Sparse parallel pins

Let \(B\ge1\) bound the number of words in any original local table. In the high double-free run of the comparison proof, suppose \(t\) pins from the greedy residual follow the exceptional step \(e\). They all join the two endpoint tables of \(e\). Immediately after that step each of those tables is nonempty and is already free on all \(t\) axes. Removing an irrelevant axis cannot render a dependent different axis irrelevant. A single allowed word therefore generates all \(2^t\) independent flips in each table. No fold enlarged its support. Thus \(t\le\lfloor\log_2 B\rfloor\), and counting \(e\) separately gives

\[
 r\le\lceil\log_2 k_{\rm opt}\rceil+
       \min\{\Delta,1+\lfloor\log_2 B\rfloor\},\qquad
 2^r<4B k_{\rm opt}.
\]

For explicitly written sparse tables the witness work is polynomial in the written size and numerical optimal deficit even with unbounded parallel multiplicity.

## Rank-one ports and changes of basis

In a nonzero binary table, regard the two slices at a pin as the rows of a matrix over \(\mathbb F_2\). A rank-one matrix has the unique factorization \(T(b,z)=v_b A(z)\) with nonzero profile \(v\) and nonzero table \(A\). The profile is \((1,1)\) for a free bit and \((1,0)\) or \((0,1)\) for a forced bit. Keep \(A\) and replace the other table along the pin by \(v_0U_0+v_1U_1\). This includes exact propagation of a fixed wire value into its gate. Numerical rank and profiles at a binary port are found by comparing its two sparse rows.

On an odd input any pre-existing rank-one profile at another pin persists, since operations on other coordinates preserve its factorization and a resultant zero table would force even parity. When both endpoints factor, their profiles have dot product one, so either orientation gives the same two residual tables. Two legal removals commute by linearity on distinct coordinates. For two rank-one axes on the same factor, slicing at a nonzero profile entry on one axis leaves the other profile intact. The same termination and backtracking argument therefore gives a unique residual pin count \(r_1\le r\) and an original witness.

An invertible binary \(2\times2\) matrix on one endpoint and its inverse transpose on the other preserve the full contraction. These changes of basis preserve port rank and commute with rank-one elimination, so \(r_1\) is invariant. For any set \(g\) of such changes and pin order \(\pi\),

\[
            r_1\le r_{\rm free}(g)\le\lceil\log_2 k(g,\pi)\rceil+\Delta .
\]

If the largest support size after the changes is \(B_g\), the sparse parallel-pin bound also gives \(2^{r_1}<4B_g k(g,\pi)\). Conversely, record an original rank-one elimination sequence. On each removed edge choose the change sending its factored endpoint's profile to \((1,1)\). Changes on other axes preserve that recorded profile and the dual change reproduces the original contraction. The choices coexist and turn every recorded step into a free peel. Thus some changes and some order attain \(k\le 2^{r_1}\). The original \(r_1\) algorithm needs only the original tables. Outputting transformed tables explicitly would charge their possible density. For witness recovery, backtrack the original eliminations, since a change of basis preserves parity and can change the actual assignments.

## Existence without a parity promise

For an existence query use allowed sets and existential projection. A port factors if its table support is \(S\times A\) across that bit and all the others. Remove it, keep \(A\), and replace the opposite table \(U\) by the union of its slices indexed by \(S\). A disjoint pair of factored bit supports certifies emptiness. On a feasible system all residual factors are nonempty. An available factorization on another axis persists, and when both ends factor their support intersection is nonempty, so either orientation agrees. Eliminating distinct axes commutes by distributivity of existential quantification over independent factors. Greedy removal gives the same residual pin set on a feasible system; denote its size by \(r_{\rm supp}\). Enumerating its \(2^{r_{\rm supp}}\) assignments decides existence and any surviving word extends by choosing an accepted bit at every reversed step. Every removal has polynomial sparse-table cost.

There is an exact-count variant for nonnegative integer tables. A nonzero rank-one port over \(\mathbb Q\) has the form \(a_b T'(z)\), with a primitive vector \(a\) of nonnegative integers and an integer table \(T'\). This follows by dividing any nonzero column by the gcd of its two entries and using Bézout's identity on the primitive pair to recover the other integer column multiples. Replace the neighbor by \(a_0U_0+a_1U_1\). On a positive total, rank-one axes persist. Across a sequence of eliminations positive scalars can move among the remaining factors with their product preserved. Normalizing each table by its gcd and retaining the global content gives the same normalized residual. If both ends factor, either orientation contributes the same scalar \(a\cdot b\). The product of the two local maxima after one fold is at most twice their product before it. Thus the sum of logarithms of table maxima grows by at most \(M\) over the original total, with any extracted scalar also charged. Supports never grow. The final contraction is obtained by enumerating the residual assignments and multiplying their entry weights.

Every such nonnegative rational-rank-one fold also applies to Boolean supports. Taking supports of the nonnegative sum gives exactly the union in the support rule. Simulate a full count-fold sequence on supports, then continue to see \(r_{\rm supp}\le r_{\rm count}\) on a positive input. Cancellation over \(\mathbb F_2\) can give different residuals. For an original factor band one feasible presentation with \(r_{\rm supp}=O(L^{1/4}(\log(L+2))^{3/4})\) would suffice at polynomial written size, provided it can be produced or found within the total cost bound. This existence version works with any number of true pairs. Establishing the bound on actual arithmetic inputs remains open.

For example, join a free unary bit \(z\) to \(T(z,x,y)=\mathbf1_{\{y=zx\}}\), with a second table enforcing \(x=y\). There are three assignments. Eliminating \(z\) gives \(\mathbf1_{\{x=1\}}\) over \(\mathbb F_2\), while the feasible set projected to \(x,y\) is \(\{00,10,11\}\). The parity pass can eliminate the two remaining pins; the support pass has two rank-two tables. For the converse take a table accepting every \(x,y\) at \(z=0\) and only \(x\ne y\) at \(z=1\). Join it to \(\{00,01,10\}\). There are five assignments. Eliminating \(z\) yields a full feasible projection, while the parity projection enforces equality and has rank two.

A side reviewer exhaustively checked all 16,384 Boolean table systems on a three-pin graph with table arities \(3,2,1\), including a parallel pin pair. Support backtracking recovered an original witness on all 9,071 feasible systems. On all 5,760 odd systems the two parity rules had order-independent residual pin sets. Direct local valuations agreed with the sparse optimum-deficit bound on all 34,560 system/order pairs. These checks used synthetic tables only.
