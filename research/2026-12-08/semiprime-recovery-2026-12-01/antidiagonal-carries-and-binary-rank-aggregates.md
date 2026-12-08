# Antidiagonal carries and binary rank aggregates

The multiplier sum for integer multiplication can be written using only binary matrix ranks and signed carry counts. Each carry count is computable in polynomial time from the matrix's antidiagonal Hamming counts. The rank aggregate over matrices with these weights remains the missing operation for the all-input expected \(L_N[1/4,O(1)]\) bound.

## Separate the bit products from the carries

Let \(N>0\), \(n=\lceil\log_2(N+1)\rceil\), \(I=\{0,\ldots,n-1\}\), and \(\nu(x)=\sum_{i\in I}2^i x_i\) for a binary vector \(x\). For a binary matrix \(P\in\mathbb F_2^{I\times I}\), use its entries as ordinary integers in

\[
v(P)=\sum_{i,j\in I}2^{i+j}P_{ij}.
\]

The condition \(v(xy^{\mathsf T})=N\) is exact integer multiplication. Summing \(\nu(x)\) over these pairs gives \(\sigma(N)\). For the binary entrywise pairing \(\langle A,P\rangle=\sum_{i,j} A_{ij}P_{ij}\), impose \(P=xy^{\mathsf T}\) by character orthogonality and separate the two sums. This gives

\[
\begin{aligned}
\sigma(N)&=2^{-n^2}\sum_{A\in\mathbb F_2^{I\times I}} B(A)W_N(A),\\
B(A)&=\sum_{x,y\in\mathbb F_2^I}\nu(x)(-1)^{x^{\mathsf T}Ay},\qquad
W_N(A)=\sum_{P:\ v(P)=N}(-1)^{\langle A,P\rangle}.
\end{aligned}
\tag{1}
\]

Summing \(y\) gives \(2^n\) on \(\ker A^{\mathsf T}\) and zero elsewhere. A coordinate \(x_i\) is balanced on that kernel if its standard basis vector \(e_i\) lies outside \(\operatorname{col} A\), and is zero on the kernel if \(e_i\in\operatorname{col} A\). Thus

\[
B(A)=2^{2n-\operatorname{rk}A-1}
\sum_{i:\ e_i\notin\operatorname{col} A}2^i.
\tag{2}
\]

For \(0\le s\le 2n-2\), let \(d_s=\#\{(i,j):i+j=s\}\) and \(\rho_s=\sum_{i+j=s}A_{ij}\). If the antidiagonal of \(P\) at \(s\) has \(j\) ones, the sum of its signs is the binary Krawtchouk coefficient

\[
K_s(j)=[u^j](1+u)^{d_s-\rho_s}(1-u)^{\rho_s}.
\]

Compute \(W_N(A)\) by a signed carry transfer. Start with carry zero and weight one. At position \(s\), use the bit \(N_s\) of \(N\), and sum over \(0\le j\le d_s\). A transition from \(c\) to \(c'\) is allowed exactly when \(c+j=N_s+2c'\), with \(c'\) a nonnegative integer. Multiply its weight by \(K_s(j)\). After the last position keep only carry \(\lfloor N/2^{2n-1}\rfloor\). This recurrence is precisely the equality \(v(P)=N\), since it fixes its low \(2n-1\) bits and its remaining high part. Carries are at most \(n\) by induction from \(d_s\le n\), and absolute transfer weights are bounded by \(2^{n^2}\). Binomial coefficients and all intermediate weights therefore have polynomial written size. There are \(O(n^3)\) transitions, and the Krawtchouk coefficients are computed by polynomial-size binomial convolutions.

Thus \(W_N(A)\) depends only on \((\rho_s)_s\) and has a polynomial-time evaluator given that vector. An explicit table across all realizable profiles has \(\prod_s(d_s+1)=(n+1)(n!)^2\) entries, which exceeds the target budget. The normalization in (1) is an exact division by \(2^{n^2}\). For recovering a result modulo \(2^k\), working modulo \(2^{n^2+k}\) before division always suffices.

## Remove the marked column-space statistic

The aggregate can use unweighted ranks only. For \(R\subseteq I\), use matrices with row indices \(R\) and column indices \(I\), keeping the original indices in the powers of two. Define the formal polynomial

\[
E_R(T)=
2^{-|R|n}\sum_{A\in\mathbb F_2^{R\times I}}
2^{n+|R|-\operatorname{rk}A}
\prod_{i\in R,\ j\in I}\left(1+(-1)^{A_{ij}}T^{2^{i+j}}\right).
\tag{3}
\]

The rank factor is the unweighted binary bilinear sum \(\sum_{x,y}(-1)^{x^{\mathsf T}Ay}\) for \(x\) supported in \(R\). Expanding the product and summing \(A\) by orthogonality proves \(E_R(T)=\sum_{x:\,\operatorname{supp}x\subseteq R}\sum_y T^{\nu(x)\nu(y)}\). Therefore

\[
\sigma(N)=[T^N]\sum_{i\in I}2^i\bigl(E_I(T)-E_{I\setminus\{i\}}(T)\bigr).
\tag{4}
\]

This reduces the marked statistic in (2) to at most \(n+1\) unweighted rank aggregates and polynomial-bit scalar work, if their targeted coefficients are available. Each aggregate is specified by the row set and the original powers \(2^{i+j}\), with \(O(n)\) bits per exponent. Equation (3) is a coefficient specification. Expanding the whole polynomial would have numerical degree up to \((2^n-1)^2\).

## Scope of rank-metric and Ferrers identities

The antidiagonal profiles do not determine individual ranks. For \(n\ge3\), fix one one on every even antidiagonal and no ones on odd antidiagonals. The identity matrix has this profile and rank \(n\). Another matrix with this profile selects the cell \((0,s)\) on even \(s\le n-1\) and the cell \((n-1,s-(n-1))\) on even \(s>n-1\). These are all valid indices. Its two nonzero rows are independent because only the first row has a one in column zero. It has rank two. Thus both matrices give the same carry coefficient, but the identity gives \(B(A)=0\) and the other gives \(B(A)>0\). This leaves open computing the aggregate rank distribution within each profile or computing its contraction without the separate profiles.

Rank-metric MacWilliams identities transform rank distributions of codes and their duals. Here the direct full Fourier transform of the particular rank weight already has a simple form:

\[
2^{-n^2}\sum_A B(A)(-1)^{\langle A,P\rangle}
=\sum_{x,y:\,xy^{\mathsf T}=P}\nu(x).
\tag{5}
\]

For nonzero \(P\), this is zero off the rank-one matrices, and on rank one it is the integer value of the unique binary row-index factor \(x\). Contracting (5) against \(1_{\{v(P)=N\}}\) therefore restores the original multiplication count. This transform needs no enumeration of profiles as an identity, and still leaves its rank-one weighted contraction to evaluate. [Friedlander, *The MacWilliams Identity for Krawtchouk Association Schemes*](https://arxiv.org/abs/2401.07319).

Ferrers \(q\)-rook identities compute rank distributions of matrices whose entries are forced to be zero outside a specified Ferrers diagram. Its diagonal cardinalities count the available cells in that common diagram. The \(\rho_s\) in (1) count the ones of each actual matrix over a full board. In the fixed row and column order, even a linear combination of tests of support containment in Ferrers downsets cannot represent \(T^{v(P)}\) on all rank-one matrices. For such a matrix, every downset containment test is determined by whether the board contains the cell at its largest active row and largest active column. Adding a smaller active row while retaining the largest row and the same columns leaves those tests identical and changes \(v(P)\). This statement concerns these fixed-order containment tests. [Cotardo, Gruica and Ravagnani, *The Diagonals of a Ferrers Diagram*](https://arxiv.org/abs/2312.02508).

## The carryless variant

If antidiagonal sums are constrained only modulo two, the bit products give polynomial multiplication over \(\mathbb F_2\). Given a nonzero product \(f(U)\) of degree at most \(2n-2\) in that model, the sum of integer values of its divisors \(D(U)\) with both \(\deg D<n\) and \(\deg(f/D)<n\) can be computed modulo \(2^k\) in \(2^k\operatorname{poly}(n,k)\) bit operations. Factor \(f\) over \(\mathbb F_2[U]\), then process each irreducible power by a transfer over the divisor's degree and its residue modulo \(U^k\). Each local exponent choice updates the degree by addition and the residue by multiplication in \(\mathbb F_2[U]/(U^k)\). There are at most \((2n-1)2^k\) states, the sum of the multiplicities is at most \(2n-2\), and the counts can be kept modulo \(2^k\). Finally retain the degree range and sum each surviving count times the integer encoded by its residue. [Berlekamp, *Factoring Polynomials Over Finite Fields*](https://doi.org/10.1002/j.1538-7305.1967.tb03174.x).

The ordinary input \(N\) does not prescribe that polynomial \(f\). For \(j\ge2\), the two integer pairs \((2^j+1,2^j+1)\) and \((1,(2^j+1)^2)\) have the same ordinary product. Their carryless products are \(1+U^{2j}\) and \(1+U^{j+1}+U^{2j}\), respectively. The transfer for supplied \(f\) consequently does not evaluate the integer carry contraction in (1).
