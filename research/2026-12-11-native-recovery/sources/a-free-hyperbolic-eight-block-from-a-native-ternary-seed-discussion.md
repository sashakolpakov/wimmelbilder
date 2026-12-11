# A free hyperbolic eight-block from a native ternary seed

This LOCAL discussion supplies a fixed-rank integral reference for the compact pure-spinor calculation. It uses one supplied public primitive native ternary vector, not a factorization or a principalization of its perpendicular ideal class. The construction is the projective hyperbolic-plane cancellation discussed with the quadratic reviewer; the explicit inverse-ideal cancellation below is a special case of the already acquired constructive Steinitz operation in `free-odd-rank-hermitian-shapes-from-a-prescribed-prime-carrier-discussion.md`. No factor-recovery or output-distribution claim is made here.

Let \(n=2N\) or \(34N\), with \(N\) odd and prime to \(34\), put \(O=\mathbb Z[\theta]\), \(\theta^2=-n\), and put \(R=O[1/2]\). The input is a written \(x=(x_1,x_2,x_3)\in\mathbb Z^3\) with \(x_1^2+x_2^2+x_3^2=n\) and \(\gcd(x_1,x_2,x_3)=1\). All quadratic and bilinear forms in this note are **symmetric \(K\)-bilinear**, for \(K=\mathbb Q(\theta)\), not Hermitian. On \(R^d\) use \(q(y)=\sum y_i^2\) and \(B(y,z)=\sum y_i z_i\).

**Output.** In polynomial bit work in the input length, acquire eight columns \(l_1,\ldots,l_4,m_1,\ldots,m_4\in R^8\) forming an \(R\)-basis and satisfying
\[
 B(l_i,l_j)=B(m_i,m_j)=0,\qquad B(l_i,m_j)=\delta_{ij}. \tag{1}
\]
Thus the standard form \(I_8\) is supplied with a literal free hyperbolic basis over \(O[1/2]\). The final columns and their inverse matrix have only powers of \(2\) as ordinary rational denominators. Arbitrary rational denominators may occur in intermediate choices of generators of projective lines; they cancel in these final ambient columns. Blocks give the same contract for every dimension divisible by eight, with polynomial dependence on the number of blocks. Everything is determined from public input and fresh public choices, and nothing uses a private half-class.

## 1. One free hyperbolic plane

Set \(z=(\theta,x_1,x_2,x_3)\in O^4\). Then \(q(z)=0\). Extended gcd gives integers \(b_1,b_2,b_3\) with \(\sum x_i b_i=1\). Let \(b_0=(0,b_1,b_2,b_3)\), and set
\[
 b=b_0-\frac{q(b_0)}2z.
\]
These are literal written vectors with \(q(b)=0\), \(B(z,b)=1\). The projection
\[
 p=I_4-zb^{\mathsf T}-bz^{\mathsf T}
\]
has image \(C=(Rz+Rb)^\perp\), a projective rank-two direct summand. Consequently \(R^4=(Rz\oplus Rb)\perp C\), and the restricted symmetric form on \(C\) is unimodular. A basis of \(C\) is not presumed.

## 2. The binary complement splits projectively, including conductor places

Use the standard orientation of \(R^4\), and define the skew matrix
\[
 T_{ij}=\sum_{k,l=1}^4\epsilon_{ijkl}z_k b_l,
\]
where \(\epsilon_{1234}=1\). Direct exterior-algebra identities give
\[
 Tz=Tb=0,\qquad T^{\mathsf T}=-T,\qquad T^2=p. \tag{2}
\]
For example the last identity is the usual square of the skew operator attached to \(\star(z\wedge b)\); its scalar on the orthogonal complement is \(B(z,b)^2-q(z)q(b)=1\). These are identities over \(R\), so they require neither maximality of \(O\) at odd primes nor diagonalization over residue fields.

The operators \(e_\pm=(p\pm T)/2\) are orthogonal idempotents whose sum is \(p\). Their images \(P_\pm\subset C\) are projective rank-one direct summands. Skew-adjointness and \(2\in R^\times\) show that each is isotropic. The unimodular form pairs them perfectly, so \(P_-\simeq P_+^*\). In particular
\[
 R^4=Rz\oplus Rb\oplus P_+\oplus P_-, \tag{3}
\]
with only the pairs \(z,b\) and \(P_+,P_-\) nonzero. This is an acquired projective hyperbolic presentation. It does not assert that \(P_+\) is principal.

All modules in (3) are images of written idempotents. Their projectivity is proved, including at the odd nonmaximal places of the native order. No conductor factor oracle, local square-root choice, or generic rank-one saturation hypothesis is needed for this step.

## 3. Explicit cancellation in two copies

Choose nonzero \(u\in K P_+\), and choose \(v\in K P_-\) with \(B(u,v)=1\). Linear algebra supplies both. Let \(I=\{a\in K:au\in P_+\}\); perfect pairing gives \(P_-=vI^{-1}\). Images of the columns of \(e_+\) give generators of the invertible fractional \(R\)-ideal \(I\). Clearing their dyadic denominators before taking their \(O\)-span, and computing a two-element integer-lattice basis, supplies two \(R\)-generators \(g_1,g_2\) of \(I\). Fixed-rank ideal and linear-lattice operations give \(b_1,b_2\in I^{-1}\) with
\[
 g_1b_1+g_2b_2=1. \tag{4}
\]
This is just the equality \(II^{-1}=R\). It is acquired by a localized integer linear solve: clear denominators, compute the Smith data, and invert only its power-of-two obstruction. The equality over \(R\) certifies that no odd obstruction remains. There is no numerical enumeration of a residue ring and no factorization of a norm. In particular
\[
 \begin{pmatrix}g_1&g_2\\-b_2&b_1\end{pmatrix}:R^2\longrightarrow I\oplus I^{-1}
\]
has inverse \(\begin{pmatrix}b_1&-g_2\\b_2&g_1\end{pmatrix}\). This is a literal cancellation of an ideal with its dual, not a principalization of either ideal.

In two orthogonal copies of \(R^4\), take
\[
\begin{array}{ll}
 l_1=(z,0),&m_1=(b,0),\\
 l_2=(0,b),&m_2=(0,z),\\
 l_3=(g_1u,-b_2v),&m_3=(b_1v,-g_2u),\\
 l_4=(g_2u,b_1v),&m_4=(b_2v,g_1u).
\end{array} \tag{5}
\]
Every component lies in the indicated projective line, hence every column is in \(R^8\). Equations (3) and (4) give (1). They also show directly that these columns span all of \(R^8\). Equivalently their Gram matrix is the unimodular hyperbolic matrix, so the inverse is that matrix times the transpose of the column matrix, and also has entries in \(R\).

## 4. Invoice and scope

The input coordinates have \(O(\log n)\) bits; extended gcd, the projectors, and fixed-dimensional field linear algebra have polynomial bit complexity. Fractional ideals, inverse modules, images, and the localized solve in (4) use fixed-rank HNF/SNF with polynomial entry heights. Localization at the single known prime \(2\) is implemented by integer Smith operations, never by factoring an unknown norm. Consequently the final columns have polynomial bit length, and the exponent of their dyadic denominator has polynomial size. The construction can finally verify (1) and that every coefficient lies in \(O[1/2]\) by exact arithmetic.

The seed itself must be supplied or acquired under its actual native source contract. In the existing paired primitive-shell experiment one retains the public seed at the randomly selected label, so this deterministic additional operation leaves its averaged two-label invoice unchanged. This note does not replace a prescribed rare-label source by an all-label polynomial supplier.

For a compact pure-spinor computation, (5) removes the **nonfree reference Lagrangian** issue in a standard ambient form of dimension divisible by eight. It does not supply a transverse chart for an arbitrary target eigenmodule, identify its saturated determinant with a class half, or dispose of new denominators in a target chart. Those actual operations and their ramified/conductor guards must be checked separately. In particular the free reference basis is independent of the target class: no odd-incidence principal relation follows merely from its existence.
