# Grouped partial products and dyadic parity gauges

Group every input-copy tensor and partial-product AND into one tensor, leaving the adder and output pins external. Even this grouped tensor cannot be made a parity signature modulo two by invertible binary changes of basis on its remaining legs. The same test applies after imposing the lowest output bit of an odd input and eliminating that pin. Thus these two exact groupings do not provide an integral matchgate term with corrections of positive dyadic valuation through such gauges.

## Parity as a characteristic-two equation

Work over a field \(K\) of characteristic two. In this section each leg still has its own two-dimensional coordinates, even when all the gates inside a tensor have been grouped. Put \(\Pi=\operatorname{diag}(0,1)\), and let \(\Pi_\lambda\) act on leg \(\lambda\) and trivially on all other legs. A nonzero tensor \(T\) has support inside a single parity class exactly when
\[
     \left(\sum_\lambda\Pi_\lambda\right)T=\varepsilon T,
     \qquad \varepsilon\in\{0,1\}.
\]
The sum acts diagonally with the Hamming weight reduced modulo two. If invertible local basis changes \(G_\lambda\) give a parity tensor, conjugating this equation yields
\[
     \left(\sum_\lambda P_\lambda\right)T=\varepsilon T,\qquad
     P_\lambda=G_\lambda^{-1}\Pi G_\lambda.
     \tag{1}
\]
Every \(P_\lambda\) is a rank-one projection. This uses the characteristic-two sum of the grading operators. The usual multiplicative parity sign becomes trivial in this characteristic.

Suppose \(T\) has binary index support \(C\). At a binary string \(z\notin C\), only its Hamming neighbors in \(C\) can contribute to the left side of (1). If the unique such neighbor \(c\) differs just at \(\lambda\), the equation at \(z\) reduces to
\[
        (P_\lambda)_{z_\lambda,c_\lambda}\,T_c=0.
        \tag{2}
\]
Thus a witness in each flip direction at every leg makes all \(P_\lambda\) diagonal. Their two diagonal entries are then zero and one in some order. On any supported index \(c\), the eigenvalue on the left of (1) is consequently its Hamming parity plus the fixed sum of the \((P_\lambda)_{0,0}\). A support containing both parities rules out (1).

## The grouped partial-product layer

Use the [weighted schoolbook network](direct-schoolbook-tensors-and-local-matchgate-gauges.md#the-weighted-tensor-input) with \(n\ge3\) bits on each input. At weight-marker value zero, summing all input and copy variables gives a tensor whose remaining \(n^2\) binary legs are the entries \(M_{ij}=x_i y_j\). For \(M=0\), the multiplicity is \(2^n+2^n-1=2^{n+1}-1\), from \(x=0\) or \(y=0\). For a nonzero matrix of rank one over \(\mathbb F_2\), the pair of nonzero binary factors \(x,y\) in \(M=xy^{\mathsf T}\) is unique. Indeed the nonzero rows must all equal \(y^{\mathsf T}\), and their index set determines \(x\). All other matrices have multiplicity zero. Reducing in characteristic two therefore gives exactly the indicator of rank-at-most-one binary matrices, including the zero matrix.

Fix \((i,j)\). Both directions in (2) have explicit witnesses.

- Start with an all-one \(2\times2\) block on two rows different from \(i\) and two columns different from \(j\), and zeros everywhere else. Changing \((i,j)\) from zero to one gives a rank-two matrix. If its isolated row is not changed, some nonzero block row stays unchanged and differs from it. If the isolated row is changed anywhere other than \((i,j)\), it stays nonzero and cannot become equal to a block row in one change. The two rows originally differ in three coordinates. Thus changing back the isolated entry is the only route to rank at most one by one flip.
- Start with an all-one \(3\times3\) block using row \(i\) and column \(j\), and zeros elsewhere. Change \((i,j)\) from one to zero. The deficient row now has two ones and differs from either full block row. A flip outside the deficient row leaves it and at least one full row intact. A flip inside it cannot erase both remaining ones, and it matches the full row only when restoring \((i,j)\). This again gives a rank-two matrix with exactly one rank-at-most-one neighbor.

These choices are possible for every coordinate already at \(n=3\). The support includes the zero matrix and each matrix with a single one, so it has both parities. Equations (1) and (2) exclude arbitrary independent invertible binary gauges on the \(n^2\) output legs of this grouped tensor.

## Eliminate the lowest output pin first

For odd \(N\), the lowest output bit of exact multiplication gives \(x_0y_0=1\), so fix \(x_0=y_0=1\) and remove that output leg. Group the remaining input and partial-product tensors as before. The exposed coordinates are now the rest of the first column, the rest of the first row, and the inner block. With \(m=n-1\), the support at marker zero is the systematic binary code
\[
        C=\{(a,b,ab^{\mathsf T}):a,b\in\{0,1\}^m\}.
\]
Every codeword has multiplicity one. For \(m\ge3\), any chosen coordinate can take either prescribed value at a codeword with both \(|a|\ge2\) and \(|b|\ge2\), where the bars denote Hamming weight. This holds for a systematic bit by assigning two other ones when necessary. For a product bit, assign its two input bits to one for value one, or set one of them to zero and choose two other ones in that vector for value zero.

Such a codeword has distance at least three from every distinct codeword. Changing one systematic bit changes at least two product entries. Changing two systematic bits cannot leave the product unchanged, because the original product is nonzero and has a unique binary factorization. Changing at least three systematic bits already gives distance at least three, and with no systematic change the entire word is fixed. Thus a single flip of a chosen coordinate has a unique neighbor in \(C\), in either flip direction. Yet \(C\) contains the all-zero word and \((e_i,0,0)\), of opposite parity. The preceding gauge obstruction persists after this exact input-dependent pin elimination. The other output pins and carry network remain external in this construction.

## Dyadic scope

For computations modulo \(2^\nu\), the marker can be stored over \((\mathbb Z/2^\nu\mathbb Z)[S]/(S^2)\), since only its first coefficient is used. An invertible per-leg gauge over this ring is still invertible after taking \(S=0\) and reducing modulo two. If the gauged grouped tensor were \(M+2E\) with \(M\) an integral matchgate signature of fixed parity, the reduction of the tensor would have that parity. Matchgate parity follows from the parity of the number of vertices in a perfect matching term and holds in this coefficient ring. [Cai and Gorenstein, §2, parity condition](https://theoryofcomputing.org/articles/v010a007/v010a007.pdf#page=6)

In either grouping the reduction is nonzero and the preceding proof makes this impossible. The argument concerns the availability of that leading term under integral invertible gauges on individual binary legs. It leaves open combining several legs into a joint change of basis, absorbing further adder constraints, using denominators with a paid precision guard, or contracting a scalar without first making the grouped tensor a parity signature. It supplies no \(L_N[1/4,O(1)]\) evaluator for the weighted coefficient.
