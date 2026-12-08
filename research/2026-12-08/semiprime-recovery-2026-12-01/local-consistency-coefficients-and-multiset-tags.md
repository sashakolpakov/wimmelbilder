# Local consistency coefficients and multiset tags

An unfactored integer supplies an explicit sparse rational function and one coefficient equal to \(\sigma(N)\) modulo a known prime. One construction tags each local factor individually. A second uses two global tags and lets the degrees at the circuit wires determine the factor multiplicities. Both constructions have polynomial bit setup, with degree-volumes above the target coefficient budget.

## Constructing the scalar coefficient

Let \(n=\lceil\log_2(N+1)\rceil\), and use \(n\)-bit inputs \(x,y,z\). Construct a Boolean circuit for \(xy=N,\ z<x\), with the product computed in \(2n\) bits. Schoolbook arithmetic gives \(O(n^2)\) gates, and the acyclic gate rules give exactly one extension of any accepted input to all its wires. Each ordered positive pair \(xy=N\) contributes \(x\) choices of \(z\). Thus the unweighted number of accepted inputs is \(\sigma(N)\). [The same weighted receiver via a comparison input](artin-schreier-packing-of-integer-multiplication.md#exact-point-count)

Use variables \(Z_v\) indexed by the input and wire bits. A local constraint is either one bounded-fanin gate relation or a pin on an output bit. For each local constraint with scope \(S_i\), form
\[
 F_i(\mathbf Z)=\sum_{\alpha\ \mathrm{allowed\ on}\ S_i}
                  \prod_{v\in S_i}Z_v^{\alpha(v)}.
\]
Here the scope contains every participating bit once, and \(\alpha\) gives a full local assignment on it. Let \(d_v\ge1\) be the number of local scopes containing \(v\). If a bit is unconstrained, a unary constraint allowing both values gives it an occurrence while preserving its choices. Add one factor \(1+Z_v^{d_v}\) for each bit. Write \(f_1,\ldots,f_M\) for the local and added factors together. Then
\[
       [\mathbf Z^{\mathbf d}]\prod_{i=1}^M f_i(\mathbf Z)=\sigma(N).
       \tag{1}
\]
Indeed, the exponent of \(Z_v\) from the local factors is the number \(a_v\) of occurrences assigning the bit one. It belongs to \([0,d_v]\). The added factor permits contributing to exponent \(d_v\) exactly when \(a_v\) is zero or \(d_v\), and in either case its contributing term is unique. Thus the coefficient counts precisely the globally consistent choices of allowed local assignments.

Let \(p>M\) be a known prime and introduce a tag \(T_i\) for each factor. The rational function with explicitly sparse denominator
\[
     R(\mathbf Z,\mathbf T)=
       \frac{(M!)^{-1}}{1-\sum_{i=1}^M T_i f_i(\mathbf Z)}
           \quad\text{over }\mathbb F_p
\]
has constant denominator term one. To reach \(\prod_i T_i\), the geometric expansion uses its term of total tag degree \(M\), and each factor is chosen once. The \(M!\) possible orders cancel the scalar in the numerator, which exists because \(p>M\). Therefore
\[
        [\mathbf Z^{\mathbf d}\!\prod_{i=1}^M T_i]\,R
                      =\sigma(N)\pmod p.                       \tag{2}
\]
This is a single addressed coefficient. Neither the product in (1) nor the power in the geometric expansion is written out.

There are \(O(n^2)\) factors and bits, and bounded fanin makes the total number of local incidences \(O(n^2)\). The coefficients, exponent vectors, factorial inverse and addressed index in (2) can be written in polynomial bit work in \(n\). For exact recovery choose distinct known primes \(p>M\) until their product exceeds \(N^2\). The elementary lower bound on \(\vartheta(X)=\sum_{p\le X}\log p\) in the [CRT construction](rational-diagonals-and-torsion-orbit-rows.md#exact-recovery-with-small-prime-fields), together with \(\vartheta(M)\le M\log(M+1)\), gives a sufficient sieve cutoff \(O((M+\log N)\log(M+\log N+2))\). The CRT and the output bound \(\sigma(N)<N^2\) give exact recovery if the addressed coefficients are evaluated. All prime fields and inverses have polynomial written cost in \(n\).

For this representation, the degree-volume \(H\) of the numerator and denominator is \(2^M\prod_v(d_v+1)\). Each tag has degree one and each \(Z_v\) has partial degree \(d_v\), attained by its added factor. Thus the sparse construction does not meet the \(\log H=O(Q_N)\) sufficient budget for the [addressed coefficient algorithm](rational-diagonals-and-torsion-orbit-rows.md#paid-coefficient-interfaces), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## A cost of universally unique multiset tags

One can replace the individual tags by \(T_i=U\mathbf Y^{\alpha_i}\), where \(\alpha_i\in\mathbb Z_{\ge0}^t\) are written exponent vectors. The scalar marker \(U\) specifies the total multiplicity \(M\). The requested \(\mathbf Y\) exponent is \(\sum_i\alpha_i\). To force using each factor once by the tags alone requires
\[
 \left.
 \begin{aligned}
 k_i&\ge0,\quad k_i\in\mathbb Z,\qquad \sum_i k_i=M,\\
 \sum_i k_i\alpha_i&=\sum_i\alpha_i
 \end{aligned}
 \right\}
 \quad\Longrightarrow\quad k_i=1\quad\text{for all }i.          \tag{3}
\]
This is also necessary if the tag construction is to work for arbitrary formal factors, because different multiplicity vectors give different monomials in the formal factors and each multinomial coefficient is a unit modulo \(p>M\).

For \(M\ge2\), put \(k=\lfloor M/2\rfloor\). Under (3), the sums \(\sum_{i\in S}\alpha_i\) for all \(k\)-element subsets \(S\) must be distinct. Otherwise distinct \(S,S'\) of the same size with equal sums give the second feasible multiplicity vector \(k_i=1+\mathbf1_{i\in S}-\mathbf1_{i\in S'}\). Set \(D_j=\max_i\alpha_{i,j}\) and \(H_{\rm tags}=\prod_{j=1}^t(D_j+1)\). The subset sums lie in \(\prod_j[0,kD_j]\), giving
\[
 \binom Mk\le\prod_{j=1}^t(1+kD_j)
                 \le (M+1)^t H_{\rm tags}.
\]
In particular
\[
     t\log(M+1)+\log H_{\rm tags}
        \ge M\log2-\log(M+1).                                 \tag{4}
\]
For example, a single tag coordinate with exponents \(\alpha_i=(M+1)^{i-1}\) satisfies (3) by base-\((M+1)\) uniqueness, with binary-written exponents and large numerical degree. Under (3) the tag vectors are pairwise distinct, so terms from different nonzero \(f_i\) cannot cancel in the explicit denominator. Its degree-volume is at least \(H_{\rm tags}\). Inequality (4) charges both the number of tag coordinates and their numerical degrees. With \(p>M\) it rules out attaining \(t\log(2p)+\log H=O(Q_N)\) by tags obeying (3) in the schoolbook construction, whose \(M\) is at least \(n^2\).

## Two global tags using gate incidence

Order the gates acyclically, with each gate producing its own wire bit. Include each required output value in the allowed tuples of its producing gate. If a pinned bit is an input, introduce a copy gate and pin its output instead. If a bit has no occurrences, introduce an unpinned copy gate so both input choices still have unique extensions. These changes keep the circuit acyclic and preserve the accepted inputs.

Let \(g\) be the resulting number of gates, \(s\) the number of input and wire bits together, and \(d_v\ge1\) the number of gate scopes containing bit \(v\). In this construction each gate factor records both possible bit values. For each bit add one pad factor:
\[
 A_i(\mathbf Z,\mathbf W)=
   \sum_{\alpha\ \mathrm{allowed\ on}\ S_i}
     \prod_{v\in S_i} Z_v^{\alpha(v)} W_v^{1-\alpha(v)},
 \qquad
 B_v=Z_v^{d_v+1}W_v+Z_vW_v^{d_v+1}.
\]
At a known prime \(p>g+s\), form the sparse rational function
\[
 R_{\rm gate}=
 \frac{((g+s)!)^{-1}}
 {1-t\sum_{i=1}^g A_i-u\sum_v B_v}.
\]
Then
\[
       [t^g u^s\textstyle\prod_v Z_v^{d_v+1}W_v^{d_v+1}]
                       R_{\rm gate}=\sigma(N)\pmod p.         \tag{5}
\]

The two tag powers select \(g\) gate factors and \(s\) pad factors in the geometric expansion, initially allowing repetitions. A copy of \(B_v\) contributes total degree \(d_v+2\) in \((Z_v,W_v)\), so two copies would exceed the target total \(2d_v+2\). Since \(s\) pad factors are selected and no bit can contribute two, each pad is selected once. The gates must now supply total degree \(d_v\) at each bit, regardless of their local bit assignments.

Write \(k_i\) for the selected multiplicity of gate \(i\). The equations \(\sum_{i:v\in S_i}k_i=d_v\), restricted to the gate-output wires, have an upper triangular matrix with diagonal entries one in topological order. Each output wire lies in its own scope and can appear only in later gate scopes. Descending through the output rows therefore forces \(k_i=1\) at every gate. At each bit the choice between the two pad monomials then requires either all its gate occurrences to be zero or all to be one. The consistency count is exactly the accepted input count, and the orders in which the \(g+s\) distinct factors are picked cancel the factorial.

The denominator is explicit and sparse, \(t,u\) have degree one, and \(Z_v,W_v\) each have partial degree \(d_v+1\). Its degree-volume is \(4\prod_v(d_v+2)^2\). The written construction and CRT setup are polynomial, but the logarithm of this degree-volume is already \(\Omega(n)\) from the input bits. Thus (5) avoids independent multiset tags through its wire constraints, outside the hypothesis of (4). Neither encoding gives the target coefficient evaluation at present. Input-specific cancellation or an extraction algorithm that avoids visiting the degree-volume space remains open.
