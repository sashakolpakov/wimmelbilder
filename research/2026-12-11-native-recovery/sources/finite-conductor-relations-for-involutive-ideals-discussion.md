# Exact relations between involutive ideals in a written order

Let \(O\) be an order of rank \(d\) in a number field \(K\), given by an integral basis and its multiplication table. Let \(I_1,\ldots,I_r\) be fractional ideals given by rational basis matrices. Assume \(I_j^2=O\) as an equality of fractional ideals. There is a **deterministic polynomial-time** algorithm returning a binary matrix with kernel
\[
                \{v\in\mathbb F_2^r:\ \prod_j I_j^{v_j}=O\}.                     \tag{1}
\]
It works in the written order, including primes dividing its conductor. The algorithm uses lattice arithmetic and finite rings. Its input does not include a maximal order or an integer factorization. More generally, for a given prime \(\ell\) and \(I_j^\ell=O\), it returns the corresponding matrix over \(\mathbb F_\ell\) in time polynomial in the **numerical** \(\ell\) and the binary input length. The final section applies (1) to a separate square-class computation where the available information is initially only that some ideal squares are principal.

## A finite quotient that preserves ideal equality

For either exponent \(\ell\), start from \(C=O\). On adjoining \(I_j\) replace \(C\) by the lattice sum \(\sum_{k=0}^{\ell-1}C I_j^k\) in Hermite normal form. This is a ring because \(I_j^\ell=O\). At the end \(C=O[I_1,\ldots,I_r]\) and \(I_jC=C\) for every \(j\). If \(d_j I_j\subset O\), every intermediate ring lies in \((\prod_j d_j^{\ell-1})^{-1}O\). Computing the sums one ideal at a time keeps matrix dimensions and coefficient bit lengths polynomial in the stated parameters.

Set \(m=[C:O]\), obtained from the bases. If \(m=1\), all \(I_j=O\). Otherwise put \(B=C/mC\) and \(S=O/mC\subset B\). The ideal \(mC\) is contained in \(O\) and in every product \(I\) under consideration, since \(I(mC)=mC\). Also \(I\subset C\). Its image \(I/mC=I\otimes_O S\) is an invertible \(S\)-module, free of rank one because \(S\) is a finite product of local rings. Obtain a generator \(y_j\) of each \(I_j/mC\) deterministically from the abelian relation matrices, multiplication table and module actions. This is precisely the input model of Lenstra and Silverberg's cyclic module algorithm. [Theorem 1.1 and Algorithm 4.1](https://arxiv.org/pdf/1501.00183)

Each \(y_j\) is a \(B\)-unit because \(I_jC=C\), and \(y_j^\ell\in S^\times\). Products of the modules reduce to products of their generators. Since both lattices contain \(mC\),
\[
            \prod_j I_j^{v_j}=O
            \quad\Longleftrightarrow\quad \prod_j y_j^{v_j}\in S^\times.          \tag{2}
\]
Separate \(m=\ell^a m_0\), \((m_0,\ell)=1\), by repeated division. The integer CRT idempotents split \(S\subset B\) into the corresponding two finite-ring inclusions. Skip a factor of modulus one. The following tests give rows for (2) on each part.

## Away from the supplied prime

Use \(S\subset B\) for the part on which \(\ell\) is invertible. Form \(T=B\otimes_S B\) and compute \(z_j=(y_j\otimes1)/(1\otimes y_j)\). Then \(z_j^\ell=1\). The kernel on our classes is exact: if \(y\in B^\times\), \(y^\ell\in S^\times\) and \(y\otimes1=1\otimes y\), then \(y\in S^\times\).

To prove this assertion, decompose \(S\) into local Artin rings for the argument and consider one local component with maximal ideal \(\mathfrak n\) and residue field \(k\). Its \(B\)-component is finite integral over \(S\), and \(E=B/\mathfrak n B\ne0\) by lying-over. The image of \(y\) in \(E\) is scalar: in \(E\otimes_k E\) apply a \(k\)-linear functional taking \(1\) to \(1\) to one tensor factor. Call the residue \(c\in k^\times\). It lifts to a root of \(X^\ell-y^\ell\) in \(S\) with residue \(c\), since the derivative is a unit and \(\mathfrak n\) is nilpotent. That root and \(y\) have the same image modulo \(\mathfrak n B\). Uniqueness of the lift through this nilpotent ideal makes them equal in \(B\). The proof requires no flatness of \(B\) over \(S\).

For \(\ell=2\), refine the identity of \(T\) into orthogonal idempotents using \((1-z_j)/2\) and \((1+z_j)/2\), dropping zero components. On each final component the signs give one binary row. For general prime \(\ell\), keep either a component where all preceding roots equal one, or a component holding one root \(z\) primitive at every residue field and the exponents of the preceding roots relative to \(z\). In the first case split according to the idempotent \(\ell^{-1}\sum_{a=0}^{\ell-1}y^a\) for the next root \(y\). On the complementary part make \(y\) the first primitive root. In an occupied component split using
\[
                e_k=\ell^{-1}\sum_{a=0}^{\ell-1}(yz^{-k})^a,\qquad 0\le k<\ell .
\]
These averages are idempotent. In every residue field exactly one \(e_k\) equals one since \(z\) has order \(\ell\). Orthogonality and the identity sum hold in the finite ring by uniqueness of idempotent lifting modulo its nilradical. On \(e_k\) the new exponent is \(k\), since \((yz^{-k})e_k=e_k\). Each nonzero final component gives an exponent row. The number of simultaneous components is at most \(\log_2|T|\). A presentation of \(T\) is obtained from the at most \(d^2\) tensor generators by imposing the additive and \(S\)-balancing relations, so \(\log_2|T|\le d^2\log_2 m\). No residue field has to be computed for this refinement.

## At the supplied prime

Now \(B\) has \(\ell\)-power cardinality. Compute its nilradical \(J\) as the inverse image of the kernel of \(x\mapsto x^{\ell^s}\) in \(B/\ell B\), choosing \(\ell^s\ge d\). This is linear algebra over \(\mathbb F_\ell\): the nilpotence index of a nilpotent element in an algebra of dimension at most \(d\) is at most \(d\). The quotient \(B/J\) is a product of finite fields of degrees at most \(d\). Set \(E_0=\prod_{i=1}^d(\ell^i-1)\) and \(c=E_0(E_0^{-1}\bmod\ell)\), taking the positive inverse representative. Then \(y_j^c\in1+J\) and \(y_j^c S^\times=y_jS^\times\), since \(c\equiv1\bmod\ell\). The exponent takes \(O(d^2\log\ell)\) bits.

Compute a presentation with element coordinates for the abelian group
\[
                            (1+J)/(1+(J\cap S)).
\]
Here the denominator is exactly \((1+J)\cap S^\times\). One can use the nilpotent-unit algorithm of Lenstra and Silverberg and add the subgroup generators to the relation matrix. Concretely, the layers \(J^k/J^{k+1}\) are elementary abelian because \(\ell\in J\). Lifting their bases to elements \(1+x\) gives generators, multiplication recovers addition on each layer, and raising generators to the \(\ell\)-th power gives relations in deeper layers. The same computation gives generators for \(1+(J\cap S)\), or one may use the intersections \(J^k\cap S\) as its filtration. Smith reduction gives the quotient and the coordinates of the \(y_j^c\). [Lenstra–Silverberg, Theorem 1.4 and Remark 11.7](https://arxiv.org/pdf/1509.02612#page=16)

Each resulting column has order dividing \(\ell\). In a cyclic quotient summand of order \(\ell^a>1\), divide its coordinate by \(\ell^{a-1}\) and reduce modulo \(\ell\) to obtain a row. These rows and those from the other CRT component give exactly (2). Finite-ring arithmetic uses presentations as abelian groups. There are at most \(\log_2|B|\) strict radical layers, and all presentations and bit lengths are polynomial in the input and \(\ell\).

## Application to ideals whose squares are principal

Suppose vectors \(v\) parametrize ideal classes by a homomorphism into \(\operatorname{Pic}(O)[2]\), represented by written ideals \(J'_v\). Assume a preceding square-class computation supplies a basis \(v_j\) of the remaining candidate space, containing every principal relation, on which the square generators become field squares up to \(O\)-units. One must find this **space of combinations** before testing its basis; individually failed initial generators can have a surviving product. For each basis vector assume an actual bounded generator \(\alpha'_jO=(J'_{v_j})^2\) can be obtained. Also supply complete representatives \(u\) of \(O^\times/(O^\times)^2\) and exact square tests with root output in \(K\).

For each \(j\), find \(u\) and \(\beta_j\) with \(\beta_j^2=u\alpha'_j\). Form \(I_j=J'_{v_j}/\beta_j\). It represents the same class and satisfies \(I_j^2=O\) as a written ideal. In a separate pass through the same unit representatives, for every \(u=\delta^2\) in \(K\) retain the principal ideal \(P_u=\delta O\). These are all the principal fractional ideals \(P\) with \(P^2=O\): if \(P=xO\), then \(x^2\in O^\times\); dividing \(x\) by an \(O\)-unit reduces its square to a listed representative. The sign of a square root does not change its ideal.

Apply (1) to the columns \(I_j\) together with the \(P_u\) and project its kernel to the \(I_j\) coordinates. The projection is exactly the original-order principal relation space on the candidate basis, since a product of the \(I_j\) is principal precisely when it equals one of the \(P_u\). A lifted relation also supplies a principalizer for the product of the written representatives, by combining the \(\beta_j\) and the retained square roots. Testing squares in \(K\) alone loses this conductor information. For example, in \(\mathbb Z[15i]\) the ideal \((6+10i)O+15\mathbb Z[i]\) squares to \(O\). Its local directions are \(i\) at \(3\) and \(1\) at \(5\). A principalizer would be a unit of \(\mathbb Z[i]\), and none has both directions.

The polynomial bound applies to the finite relation computation on the actual columns. The cost of enumerating unit representatives, producing the bounded square generators, finding field roots with controlled output lengths, and acquiring the preceding Kummer data must be charged by the application.
