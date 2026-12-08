# Weighted input coefficients and wire elimination

An exact scalar coefficient can weight a factor \(x\) by its integer value using one additional marker. This removes the comparison input and its circuit from the previous rational encoder. The gate and pad multiplicities can also be eliminated collectively before the remaining coefficient calculation. The resulting product input still requires a contraction over its wire variables at the \(L_N[1/4,O(1)]\) scale. [The underlying two-tag encoder](local-consistency-coefficients-and-multiset-tags.md)

## Weight the input directly

Let \(N>1\), \(n=\lceil\log_2(N+1)\rceil\), and take \(n\)-bit inputs \(x,y\). Use an acyclic bounded-fanin Boolean circuit producing their exact \(2n\)-bit product and require that product to be \(N\). Pin each relevant output inside the allowed tuples of its producing gate. Copy gates can give a producer to a pinned input or an occurrence to an unused input, preserving unique extensions. Let \(g\) count gates, let \(s\) count all wire bits including inputs, and for a wire \(v\) let \(d_v\ge1\) count the gate scopes \(S_i\) that contain it. Write
\[
 A_i(\mathbf X)=
 \sum_{\alpha\ \mathrm{allowed\ on}\ S_i}\prod_{v\in S_i}X_v^{\alpha(v)},\qquad
 \widetilde A_i(\mathbf Z,\mathbf W)=
 \sum_\alpha\prod_{v\in S_i}Z_v^{\alpha(v)}W_v^{1-\alpha(v)} .
\]
Set \(w_v=2^j\) if \(v\) is the bit \(x_j\), and \(w_v=0\) otherwise. Introduce a marker \(S\) in the pad branch that corresponds to wire value one:
\[
 \widetilde B_v=Z_v^{d_v+1}W_v+
                    Z_vW_v^{d_v+1}(1+w_v S).
\]
For a known prime \(p>g+s\), put
\[
 R_{\rm marked}=
   \frac{((g+s)!)^{-1}}{1-t\sum_i\widetilde A_i-u\sum_v\widetilde B_v}
   \quad \text{over }\mathbb F_p .
\]
Then
\[
 [S^1t^g u^s\textstyle\prod_v(Z_vW_v)^{d_v+1}]
          R_{\rm marked}=\sigma(N)\pmod p.                  \tag{1}
\]
The marker changes no wire degree. The target total degree \(2d_v+2\) in each wire pair permits at most one copy of the corresponding pad, which has total degree \(d_v+2\). Thus \(u^s\) forces one copy of every pad. The remaining total degree \(d_v\) forces one copy of every gate by the upper triangular gate-output incidence matrix, with diagonal entries one. If all occurrences of \(v\) are one, their gate contribution is \(Z_v^{d_v}\), and the second pad branch is required to reach \(Z_v^{d_v+1}W_v^{d_v+1}\). If all occurrences are zero, the first branch is required. Mixed occurrences cannot meet either target. The factorial normalizes the orders of choosing all factors. On a consistent accepted assignment, the remaining scalar factor is \(\prod_{j:x_j=1}(1+2^j S)\), whose coefficient of \(S\) is \(x\). Summing over \(xy=N\) proves (1).

Schoolbook multiplication, the local tables and the copy gates give \(g+s=O(n^2)\) and polynomial written size. Each weight has \(O(n)\) bits before reducing modulo \(p\). A sieve for primes \(p>g+s\) with product exceeding \(N^2\), followed by CRT, has the polynomial setup and recovery costs of the [previous encoder](local-consistency-coefficients-and-multiset-tags.md#constructing-the-scalar-coefficient). Its explicit denominator has degree one in \(S,t,u\) and partial degree \(d_v+1\) in each \(Z_v,W_v\), giving degree-volume at most \(8\prod_v(d_v+2)^2\). This is a construction of the coefficient input.

## Eliminate the multiplicities without expanding the product

Substitute \(Z_v=R_v X_v,\ W_v=R_v\). This sends the wire pair exponents \((a,b)\) injectively to \((a,a+b)\) on \((X_v,R_v)\). In these coordinates a gate monomial has \(R_v\) degree one whenever \(v\) is in its scope, and every pad monomial has \(R_v\) degree \(d_v+2\). Thus one can impose the totals and the two tag degrees before imposing any of the \(X_v\) degrees. By the same triangular incidence calculation, extracting the coefficient in \(t,u,\mathbf R\) of exponents \(g,s,(2d_v+2)_v\) from the substituted \(R_{\rm marked}\) gives exactly
\[
       \prod_i A_i(\mathbf X)\,
       \prod_v X_v\big(X_v^{d_v}+1+w_v S\big).
\]
Dividing out the displayed monomial shift gives the integer identity
\[
 \sigma(N)=[S^1\mathbf X^{\mathbf d}]
       \prod_i A_i(\mathbf X)\prod_v\big(X_v^{d_v}+1+w_v S\big).
                                                               \tag{2}
\]
The product can be supplied as a polynomial-size list of sparse factors. This collective elimination uses one variable per wire and no tag variables. Equation (2) itself is valid over the integers and can therefore also be evaluated modulo small primes without a factorial guard. It does not furnish its polynomial in a dense coefficient representation.

With \(S=0\), the formal integer support on the \(X_v\)'s contains an \(s\)-dimensional box of vertices. Fix any one accepted assignment, use its monomial from every \(A_i\), and independently choose either pad branch in every wire. The resulting \(2^s\) points are the vertices of a translate of \(\prod_v[0,d_v]\); the original coefficients are nonnegative. Hence the reduced wire contraction is still full-dimensional even after eliminating every multiplicity coordinate. This statement is about the given product support and leaves target-specific coefficient algorithms open.

## Rank of the original denominator and target-only projection

For the frozen two-tag denominator with \(s\) wires, the \(2s\) pad term exponents are independent over \(\mathbb Q\). Projecting away the tags gives two exponents on each wire pair with determinant \((d_v+1)^2-1=d_v(d_v+2)\ne0\), and the pairs have disjoint supports. Every pad exponent has \(t=0\), while a gate term has \(t=1\), giving total exponent rank at least \(2s+1\). The Newton polytope includes zero and has the same affine dimension as this span. Passing to a saturated lattice preserves its rank. Thus a rank reduction that preserves the whole exponent lattice does not remove the dimension cost of this denominator.

There is also a bound for preserving just the target coefficient **by excluding alias terms** in the older encoder with inputs \(x,y,z\) and the test \(z<x\). Keep its tags fixed and map the wire exponents by a nonnegative integer matrix \(L\) into \(\ell\) variables. Let \(h_j\) bound their partial degrees in the mapped denominator before any coefficient cancellation, and put \(H=\prod_j(h_j+1)\). Over \(\mathbb Q\) the original local terms are positive; if using residues, an auxiliary prime greater than the total number of written local terms also preserves the projected denominator support.

In the accepted orientation \(x=N,y=1\), the lowest \(k=n-1\) bits of \(z\) vary independently, by ranging \(z\) over \([0,2^{n-1})\). For these input wires, let \(\Delta_v=d_v(e_{Z_v}-e_{W_v})\) be the difference of the two pad exponents. Suppose two choices of pad branches on the \(k\) wires give the same projected sum. Their difference is a nonzero signed sum \(\sum_v\epsilon_v\Delta_v\) with \(\epsilon_v\in\{-1,0,1\}\) and zero projection. Choose the accepted \(z\) bits so flipping the consistent pads on exactly those wires realizes these signs. The gate factors remain fixed at that accepted assignment and both tag degrees remain unchanged. The altered term has an original wire exponent different from the target, since the nonzero \(\Delta_v\) have disjoint supports. It nevertheless maps to the target. Therefore an alias-free target projection must give distinct projected sums for all \(2^k\) choices of those pads.

Each such sum lies in \(\prod_j[0,kh_j]\). It follows that
\[
              2^k\le\prod_j(1+kh_j)\le(k+1)^\ell H .
\]
Since \(p>g+s\) in the older encoder, this forces \(\ell\log(2p)+\log H=\Omega(n)\) if no alias terms are allowed. This last argument uses the freely varying comparison bits. It does not apply to (1), which removed those bits, or to a modular coefficient algorithm using cancellation among alias terms. Equations (1) and (2) give paid exact input reductions, with the remaining scalar coefficient contraction unresolved.
