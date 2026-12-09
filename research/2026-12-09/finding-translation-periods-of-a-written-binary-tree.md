# Finding every translation period of a written binary tensor tree

Let \(f:\mathbb F_2^D\to\mathbb F_2^m\) be supplied as a finite binary tensor tree **over \(\mathbb F_2\)**. Each address bit occurs at one leaf, with two written choices of leaf vector. Internal nodes use explicit bilinear maps and the root has a linear output map. Charge the entire tree, dimensions and binary entries. The digit grouping and order may be arbitrary.

One can find, by deterministic polynomial bit work, a basis for all \(r\) such that \(f(x+r)+f(x)\) is constant in \(x\), its constant value on each basis direction, and a basis for the directions where this value is zero. The degree may reach \(D\), and the algebraic normal form may have exponentially many nonzero coefficients.

## A linear test at each degree

Use the unique multilinear Boolean polynomial for each coordinate and assign the zero polynomial degree \(-\infty\). Put \(D_r f(x)=f(x+r)+f(x)\) and \(U_j=\{r:\deg D_r f\le j\}\), including \(U_{-1}\) for strict periods. For \(D\ge1\), \(U_{D-1}=\mathbb F_2^D\): translation preserves the degree-\(D\) part and taking a difference cancels it. Each \(U_j\) is a subspace since

\[
 D_{r+s}f(x)=D_rf(x+s)+D_sf(x).
\]

On \(U_j\) the homogeneous degree-\(j\) part of \(D_rf\) is linear in \(r\). Translation by \(s\) in the displayed identity only changes terms below that degree. Thus \(U_{j-1}\) is the kernel of this linear map on \(U_j\). At \(j=0\) evaluate the constant shifts at \(x=0\), giving \(f(r)+f(0)\). If \(D=0\), the only direction is zero.

## Computing the kernel without listing the monomials

Given a basis \(r_1,\ldots,r_h\) of \(U_j\), keep the original tree and \(h\) translated copies on the **same topology**. In translated copy \(i\), swap the leaf's zero and one vectors exactly when the corresponding bit of \(r_i\) is one. Stacking the vectors by direct sum and using componentwise bilinear cores preserves the joint outputs. A final linear map forms the differences with the original copy. The width is at most \((h+1)\) times the original width.

At each node, for each degree \(0,\ldots,j\), compute a basis spanning the **joint coefficient vectors** of monomials of that degree in its subtree. At a leaf the constant coefficient is the stacked vector for digit zero, and the degree-one coefficient is the sum of the stacked vectors for digits zero and one. At an internal node with bilinear map \(B\), the coefficient of any monomial is \(B(a,b)\) on its child coefficient vectors. Its support splits uniquely into those two child supports because the child digits are disjoint. For a target degree \(s\), take the span of all \(B(a,b)\) for basis vectors in child buckets \(p,s-p\). Bilinearity gives equality of spans. The calculation needs polynomially many operations in \(D,h,m\) and the written dimensions, even for \(j\) near \(D\).

After the root readout each degree-\(j\) basis generator is a tuple \((c_1,\ldots,c_h)\) with \(c_i\in\mathbb F_2^m\). Solve \(\sum_i z_i c_i=0\) on all these generators. Its solutions describe exactly the directions \(r=\sum_i z_i r_i\) in \(U_{j-1}\). Taking separate spans for each shift could lose the correspondence of coefficients belonging to the same monomial. At most \(D\) kernel computations give the two requested spaces. Determining which shifts work here uses the actual entries of the supplied tree.

## Quotient and exact fiber recovery

The constant-shift space \(R=U_0\) acts on outputs by a linear shift with image \(H\). Thus each input coset of \(R\) maps evenly onto an output coset of \(H\), with multiplicity \(|R|/|H|\). Further stages can be computed on the original tree. Project its root output modulo the accumulated \(H\), and run the same direction test on the original address space. Previously accounted input directions are already strict periods there. Whenever a new direction produces a nonzero shift, enlarge the output subspace by lifts of those constant shifts. Retain newly found strict periods, too. Stop when both accumulated subspaces stabilize. The number of strict growth stages is at most \(D+m\).

On each successive quotient the shift map is linear. Multiplying its fiber sizes over the stages gives the same final affine-target count and reverse witness lift as in the quadratic proof. A linear complement of the final input space can be chosen from the original unit vectors by completing a basis. Representatives therefore have zero at the other coordinates, and their tree is evaluated by ordinary pins and the root projection. With terminal address dimension \(D'\), enumerating these representatives gives a \(2^{D'}\operatorname{poly}(\text{input size})\) bit bound. Period discovery itself is polynomial regardless of \(D'\). A general high-degree function needs its own argument for any faster counting bound. [Fiber formula and witness lift](eliminating-common-radicals-in-boolean-quadratic-counts.md)

## Example and access conditions

Partition the input bits into \(s\ge2\) nonempty groups and let \(f(x)\) be the indicator that *all* group parities are zero. The function is a product of the \(s\) factors \(1+\sum_{i\in G_j}x_i\). It has a small tree built from binary addition within groups and multiplication across groups. With an affine coordinate for the constant one, these are ordinary bilinear cores. Its algebraic normal form has \(\prod_j(1+|G_j|)\) monomials. Its strict period space is the common kernel of the group parity map, of dimension \(D-s\). There is no shift that complements the output, because the fraction of ones is \(2^{-s}\). The algorithm can find the actual directions from the written cores without a list of groups.

With only point readings, even distinguishing the zero function from an indicator of a single unknown word can take exponentially many readings, though both functions have small tree presentations. In a different model, the sibling workspace finds periods of signed record laws using a priced synchronized pair of readings. Binary-field contraction and rational or integer weighted summation have different semantics. The present construction works directly on coefficient vectors in the binary field. [Signed-law period theorem](../morerumor/GUARDED_SPECTRAL_PERIODS.md)
