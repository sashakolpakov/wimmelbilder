# Quadratic factor readout from a supplied relation lattice

In an imaginary quadratic order, a supplied full-rank lattice of verified class relations removes the exponential-in-rank cost of searching for half-relations. Its determinant supplies an odd annihilating exponent, and the classical ambiguous-form labels permit polynomial-time extraction of all 2-torsion. This is a scoped composition of the [exact quadratic class and ambiguous-form receiver](visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#from-independent-classes-to-factors) with a supplied relation lattice. It neither acquires that lattice nor replaces general higher-degree principal-ideal saturation.

## Input and theorem

Let \(N>1\) be odd with at least two distinct prime divisors. Let \(D<-4\) be an odd negative order discriminant such that every prime dividing \(N\) divides \(D\). Write \(G=\operatorname{Pic}(\mathcal O_D)\). Supply \(r\) proper invertible ideal classes \(g_1,\ldots,g_r\), represented by primitive positive binary quadratic forms of discriminant \(D\), and a nonsingular integer matrix \(W\in\mathbb Z^{r\times r}\). Its columns are proposed principal relations:
\[
                   \prod_{i=1}^r g_i^{W_{ij}}=1
                         \qquad(1\le j\le r).                 \tag{1}
\]
Let \(C=\langle g_1,\ldots,g_r\rangle\). Assume \([G:C]\) is odd. There is a deterministic algorithm, polynomial in the total binary input length, that verifies (1) and, if they hold, returns a proper divisor of \(N\). No ideal generator, integer factorization of \(D\) or \(\det W\), field square root, or class-number value is required. The odd-index hypothesis is separate from relation verification; a matrix passing (1) does not certify it.

Put \(B=\lceil\log_2(2|D|)\rceil\) and \(H=\lceil\log_2(2+|\det W|)\rceil\). The post-verification work is polynomial in \(r,B,H\) and \(\log N\); verification is polynomial also in the binary lengths of the entries of \(W\) and the supplied forms. Since the determinant has polynomial bit length in the matrix input, this is a polynomial-rank receiver. It applies in particular to \(r=O(\log N)\) genus banks with polynomial-size data. For \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\), if the supplied data instead have \(\exp(O(Q))\) bits, polynomial work in those data is \(\exp(O(Q))\), with that input cost explicitly charged.

## The determinant removes the odd part

Reduce the supplied forms and verify every column of (1) by binary class composition, using inverses for negative exponents. Canonical reduction tests equality with the principal class. These are operations on ideal classes; a principalizing element is unnecessary.

Let \(L\) be the kernel of \(\mathbb Z^r\to C\), sending the standard basis to the named classes. Verification establishes \(W\mathbb Z^r\subseteq L\). Therefore \(C\) is a quotient of the group of order \(|\det W|\), and
\[
              |C|\mid |\det W|=2^\nu E,\qquad E\text{ odd}. \tag{2}
\]
Compute \(\nu\) by removing factors of two from the written determinant. The integer \(E\) kills \(C_{\rm odd}\) and acts invertibly on \(C_2\). Thus
\[
                       h_i=g_i^E
\]
generate \(C_2\), and every \(h_i\) has order dividing \(2^\nu\). The odd-index hypothesis gives \(C_2=G_2\). Binary powering costs polynomial work in \(\log E\), even when the numerical value of \(E\) is large. There is no smoothness assumption on \(E\).

## Extracting 2-torsion using exact unitary cuts

For odd \(D\), the ambiguous classes \(G[2]\) are labeled by unitary divisors of \(\Delta=|D|\), modulo complementation. A unitary divisor \(d\) satisfies \(\gcd(d,\Delta/d)=1\); it selects entire prime-power factors, including primes in the order conductor. Label multiplication is symmetric difference. A canonical ambiguous form \((A,B,C)\) has \(B=A\) or \(A=C\). Its cut can be taken as \(d=A\) in the first case and \(d=2A-B\) in the second. The principal class has the empty cut. These are exact labels even when \(D\) is not fundamental. [Lenstra–Pomerance, §2.4 and Theorem 2.5, pp. 487–488](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf#page=5)

Discard identity \(h_i\)'s. Compute each remaining exact order \(2^{e_i}\) by repeated squaring, with \(1\le e_i\le\nu\), and form its nontrivial end
\[
                              t_i=h_i^{2^{e_i-1}}\in G[2].   \tag{3}
\]
Refine the displayed cuts into pairwise coprime integer blocks by gcd. There are at most \(B\) blocks, since each is at least two. Incidence vectors of these blocks, modulo the all-ones vector, determine the exact dependencies among the ends over \(\mathbb F_2\); the blocks need not be prime.

If a nonempty subset of ends has product one, select an index \(j\) with least \(e_j\) in that subset and replace
\[
               h_j\longleftarrow h_j
                   \prod_{i\ne j}h_i^{\,2^{e_i-e_j}},        \tag{4}
\]
where the product runs over the other indices of the dependency. This elementary change preserves the generated subgroup. Raising (4) to \(2^{e_j-1}\) gives the product of the dependent ends, so the order of \(h_j\) strictly decreases. Recompute its order and end, discard it if it is the identity, and continue. There are at most \(r\nu\) strict decreases. All powering exponents have at most \(\nu+1\) bits, and every gcd refinement and binary linear-algebra step has polynomial size.

When the surviving ends are independent, the homomorphism from the product of the cyclic groups generated by the surviving \(h_i\)'s to their span is injective. Otherwise its nonzero kernel, a finite 2-group, would contain an element of order two, giving a dependency among those ends. Hence the surviving ends span the entire 2-torsion of the generated group, which is \(G[2]\).

Choose distinct prime divisors \(p,q\) of \(N\), for the proof only. A unitary cut of \(\Delta\) separates them, and Theorem 2.5 supplies its ambiguous class. Failure to separate \(p,q\) is a linear condition on cut labels. Therefore some surviving basis end separates them. Testing the displayed sides by gcd with \(N\) yields a proper divisor. This argument uses prime bases, not squarefreeness of \(N\) or of \(D\), and covers even valuations at conductor primes.

## What is supplied and what remains to be acquired

The method replaces a \(2^r\) search by polynomial work **in this quadratic setting**, because ambiguous classes have explicit, efficiently comparable unitary-cut labels. It does not assume that a black-box principal-relation kernel can be learned in polynomial time. The full-rank verified matrix \(W\) already supplies the annihilator (2). Acquiring such a matrix with charged binary lengths remains a separate problem. Genus spanning supplies odd index, but does not supply the matrix or bound the odd orders of its generators.

All outputs are verified by an integer gcd. If the odd-index hypothesis is unavailable, the same computations still obtain the 2-torsion of \(C\) and may factor \(N\), but the theorem gives no success guarantee. A number-field relation collector could provide verified class relations satisfying (1). PR #4 currently verifies rational square relations; without ideal-class labels in this held order and actual identities (1), those relations are not inputs to this receiver.
