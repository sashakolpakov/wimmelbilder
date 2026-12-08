# Digit-valuation pruning for sparse Dwork contractions

One monomial's full binary Dwork splitting product can be grouped in a univariate quotient. Each grouped coefficient has valuation exactly the binary digit weight of its canonical exponent. This gives paid local pruning and a sparse separator transfer. A separate affine-linear multiplier block can also be normalized before contraction. The remaining problem for the schoolbook multiplication phase is the exact aggregate over the shared wire variables.

## Exact local digit valuations

Use the notation of the [direct sparse Dwork sum](direct-sparse-dwork-sums-at-fixed-precision.md). Let \(q=2^h\), let \(\widehat a\) be the Teichmüller lift of a nonzero field coefficient, and let \(R\) be the binary unramified integer ring of degree \(h\). Reduce positive exponents modulo \(q-1\) to representatives in \(\{1,\ldots,q-1\}\), keeping the exponent zero separate. This is reduction in \(R[T]/(T^q-T)\). Write \(w(m)\) for the binary digit weight of a nonnegative integer \(m\). For a monomial with coefficient \(a\), group its \(h\) splitting factors as

\[
C_a(T)=\prod_{i=0}^{h-1}\theta(\widehat a^{\,2^i}T^{2^i})
       =\sum_{m=0}^{q-1}\gamma_m(a)T^m
       \quad\text{in }R[T]/(T^q-T).
\]

The exact valuations and leading terms are

\[
v_2(\gamma_m(a))=w(m),\qquad
\gamma_m(a)\equiv(-2)^{w(m)}\widehat a^{\,m}
                     \pmod{2^{w(m)+1}}.
\tag{1}
\]

Indeed the coefficient \(\lambda_r\) of \(\theta(z)=\exp(-2z+2z^2)\) is the sum over \(0\le j\le r/2\) of the terms

\[
\frac{(-1)^{r-2j}2^{w(r-2j)+w(j)}}{u(r-2j)u(j)},
\qquad u(t)=t!/2^{v_2(t!)}.
\]

Each term has valuation at least \(w(r)\). Equality holds precisely when \((r-2j)+2j\) has no binary carry. The equality cases choose a subset of the one positions of \(r\) other than its least significant position for \(2j\), so their number is \(2^{w(r)-(r\bmod2)}\). For \(r\ge2\) this number is even, and all the normalized equality summands are odd. Hence \(v_2(\lambda_r)\ge w(r)+1\) for \(r\ge2\), while \(\lambda_0=1\) and \(\lambda_1=-2\).

For a tuple \((r_i)_i\) in the product defining \(C_a\), canonical cyclic carrying gives
\[
 w\!\left(\left[\sum_i2^ir_i\right]_{\mathrm{can}}\right)\le\sum_i w(r_i).
\]
To see this, first wrap each individual power of two to its digit position modulo \(h\), then merge any two bits at the same position into one bit at the next cyclic position. Merging decreases the number of bits and preserves the canonical positive exponent. This includes the representative \(q-1\) and \(h=1\). Thus any tuple with an \(r_i\ge2\) has strictly higher valuation than the digit weight of its resulting exponent. Exactly one \(\{0,1\}^h\) tuple produces each \(m\in\{0,\ldots,q-1\}\), and it has the asserted coefficient. The convergent splitting series allows these reductions at any finite precision. [Lauder and Wan, §4.1](https://arxiv.org/pdf/math/0612147).

In any prefix product the coefficient of exponent \(m\) has valuation at least \(w(m)\). Modulo \(2^\nu\), keep at most
\[
 B(h,\nu)=\sum_{0\le d<\nu}\binom hd
\]
exponents, with binomial coefficients outside \(0\le d\le h\) taken as zero. Multiply in one factor at a time, keeping \(0\le r<4\nu\) in that factor by the splitting-series valuation bound. A sparse dictionary of canonical exponents gives \(O(h\nu B(h,\nu))\) ring updates per monomial, after the shared coefficient preparation. Exponents have \(O(h+\log(\nu+1))\) bits during an update. There is no table of length \(q\) when \(B(h,\nu)\) is smaller. For \(h=1\) the entire local factor is \(1-2T\), since its values at \(T=0,1\) are \(1,-1\).

## Sparse separator transfer

Suppose a polynomial \(P\) has canonical monomials of total binary digit weight at most three. Each monomial exponent vector \(v\) is supported on at most three field coordinates. Substitute \(T=X^v\) into its grouped factor \(C_a(T)\), which respects \(T^q=T\) in the multivariate quotient with relations \(X_j^q=X_j\). Multiplication and coordinate summation take place in that quotient modulo \(2^\nu\). The summation functional on one coordinate sends exponent zero to \(q\), exponent \(q-1\) to the unit \(q-1\), and all other canonical exponents to zero.

For any product term before summation, its coefficient has valuation at least one third of the total digit weight of its canonical exponent vector. In fact \(T^m\mapsto X^{mv}\) contributes at most \(3w(m)\) digits by binary expansion and cyclic carrying, and taking a product can only reduce the total resulting weight from the sum of those bounds. If a message sums \(t\) variables and retains \(u\) active variables, each nonzero term in that summation therefore has valuation at least
\[
\left\lceil\frac{ht+w_{\rm active}}{3}\right\rceil .
\tag{2}
\]
For a summed coordinate with exponent \(q-1\), its weight contributes \(h\) in the numerator. A summed coordinate with exponent zero instead contributes valuation \(h\) via the functional, which is at least \(h/3\). This establishes (2) for the terms and hence for every coefficient of the message.

Given a tree decomposition of the monomial support graph, assign each local factor to a bag containing its support. In a rooted decomposition, multiply the messages from child subtrees in the parent bag and sum an eliminated coordinate using the functional above. Equivalently use a supplied nice tree decomposition with factor multiplication, bag joins, and single-coordinate forget operations. For a bag with \(u\) active coordinates and \(t\) already summed coordinates, (2) allows at most
\[
B(hu,3\nu-ht)
\tag{3}
\]
canonical exponent tuples in its sparse message. Use \(B(m,k)=0\) for \(k\le0\). Let \(B_*\) be the maximum of one, \(B(h,\nu)\), and the bounds (3) at every intermediate node of the supplied nice tree decomposition, including factor introductions and joins. Each multiplication then takes at most \(B_*^2\) coefficient products, with polynomial bit work per operation. The total cost also includes the supplied decomposition, \(O(sh\nu B(h,\nu))\) local ring updates for \(s\) monomials, and polynomial work per node and sparse table entry. This is an exact transfer under the stated state budget.

One may instead use a dense bag table in the evaluation basis. The quotient by \(X^q-X\) over \(R/(2^\nu)\) is the product of its evaluations at the \(q\) Teichmüller points, since each pair of those points differs by a unit. Multiplication is then pointwise and the coordinate functional is ordinary summation. With bags of size at most \(w+1\), this gives \(q^{w+1}\) times polynomial work in the written factor and decomposition parameters. It is a different implementation of the same contraction.

## Normalize multiplier blocks before contraction

Pack a block of \(h\) constraint multipliers into its own field coordinate \(\Lambda\), using the trace-dual basis. Its phase then has the form \(\operatorname{Tr}(\Lambda G(X))\), where the field element \(G(X)\) collects the \(h\) constraint values. Use the monomial expansion \(G(X)=\sum_j a_jX^{v_j}\) over the field. In the grouped Dwork expression a tuple of canonical exponents \(m_j\) contributes multiplier exponent \(\sum_j m_j\), before reduction. The all-zero tuple contributes \(q\). Every other nonzero multiplier sum requires \(\sum_j m_j=M(q-1)\) for an integer \(M\ge1\). Write \(c_i\) for the number of ones in position \(i\) across the \(m_j\). Adding these digits with initial carry \(M-1\) gives all output digits equal to one and final carry \(M-1\), because \(M(q-1)+M-1=Mq-1\). Thus its cyclic carries \(d_i\ge0\) satisfy
\[
c_i+d_{i-1}=1+2d_i,\qquad
\sum_i d_i=\sum_j w(m_j)-h,
\]
where the indices are cyclic. By (1), after division by \(q\) the tuple's coefficient has valuation exactly \(\sum_i d_i\). To compute this normalized factor modulo \(2^k\), the only positive-exponent tuples retained at that block have total cyclic carry below \(k\). Direct coefficient arithmetic followed by division by \(q=2^h\) must retain \(k+h\) digits before division. These valuations and guard digits concern the multiplier block before any further summation over wires.

There is also a symbolic elimination of the entire block. Additive orthogonality gives the normalized factor exactly as \(1_{\{G(X)=0\}}\) on field points. On their Teichmüller representatives, for any polynomial lift \(\widetilde G\) of \(G\) and every \(k\ge1\), this indicator has the representation
\[
1-\widetilde G(X)^{(q-1)2^{k-1}}\pmod{2^k}.
\tag{4}
\]
A nonunit value of \(\widetilde G\) vanishes to precision \(k\) when raised to that exponent, since \((q-1)2^{k-1}\ge k\). A unit has \(\widetilde G^{q-1}\equiv1\bmod2\) and repeated squaring gives the required congruence modulo \(2^k\). The extra powering in (4) costs \(O(h+k)\) multiplication gates as a circuit, all at precision \(k\). A shorter final multiplier block can be filled with dummy multipliers on zero constraints. Normalizing that block by \(q\) also divides out the extra factor from these dummy bits. Other unused padding bits can be integrated directly. This computes the normalized local factors before the wire contraction, with the remaining arithmetic carried out modulo \(2^k\).

The sparse transfer prices expanded messages, whereas (4) prices a circuit for each local indicator. It does not price expansion or contraction of the product of those circuits. For the schoolbook phase the wire variables are shared between gates throughout the multiplication, and neither (3) at the original guard precision nor (4) after local normalization establishes an all-input \(L_N[1/4,O(1)]\) bound for that remaining sum.
