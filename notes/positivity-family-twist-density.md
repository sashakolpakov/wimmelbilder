# Rational-twist admission under fresh uniform positivity coefficients

Fix the public four-anchor data: an odd semiprime \(N=pq\), distinct
integral nodes \(a_1,\ldots,a_4\), and a monic \(f_0\in\mathbb Z[X]\)
of degree 18. Put
\[
 L(X)=\prod_{i=1}^4(X-a_i),\qquad f_C(X)=f_0(X)+288NC L(X)^2.
\]
The source gives \(f_0(a_i)=N^2\) and unit derivatives modulo \(N\).
Every integral \(C\) preserves the shifted Eisenstein certificate at 3;
every \(C\) above the prescribed cutoff also preserves positivity.
[Source and coefficient law](simultaneous-original-anchors.md)

Let \(C=C_*+j\), with \(j\) freshly uniform in
\(\{0,\ldots,T-1\}\), independently of the fixed public data, and
\(C_*\) above that cutoff. For a nonempty even subset \(S\), write
\(A_S(X)=\prod_{i\in S}(a_i-X)\) and
\(K_C=\mathbb Q[X]/(f_C)\). If \(B\) is the written bit size of
the fixed coefficients, nodes, \(N\), and \(C_*\), then
\[
 \Pr_j\left(\exists S:\ |S|>0\text{ even},\quad
 A_S(\alpha_C)\in\mathbb Q^\times K_C^{\times2}\right)
 \le\min\left(1,\frac{K_0(1+B)^{10}}{\sqrt T}\right), \tag{1}
\]
for an absolute constant \(K_0\). The proof's constant is extremely
large but independent of \(N\) and the tags. For polynomial-bit source
data and \(T=N\), the bound is \(\operatorname{poly}(n)/\sqrt N\).
This counts field admission, not other factor exits. It does not bound
the canonical coefficient or a targeted adaptive choice.

**Can a finite fiber be a polynomial square?** No, even over
\(\overline{\mathbb Q}\). There is a unique monic degree-nine
\(B_0\in\mathbb Z[1/2][X]\) whose square matches \(f_0\) in degrees
18 through 9. Descending coefficient comparison uses only division by 2.
Since \(\deg L^2=8\), a monic square root of any \(f_c\) must be
this same \(B_0\). At the nodes \(B_0(a_i)=\pm N\), so
\[
 f_0'(a_i)=f_c'(a_i)=2B_0(a_i)B_0'(a_i)\equiv0\pmod N,
\]
contradicting the unit derivative. The first equality holds for every
algebraic \(c\) since \(L(a_i)=0\); it requires no reduction of \(c\).
Reduction of the rational right side is legal because \(B_0\) is
\(N\)-integral. This is also the nonzero-remainder argument in the
[two-twist construction](degree-eighteen-rational-twists.md).

**Does the generic extension have a quadratic subfield?** Fix \(S\).
Consider
\[
 E=\mathbb Q(X,w),\quad w^2=A_S(X),\qquad
 C=-f_0(X)/(288N L(X)^2).
\]
The map \(X\mapsto C\) has degree 18, since its numerator and
denominator are coprime. The simple zeros of \(A_S\) give
\([E:\mathbb Q(C)]=36\).

Over \(\overline{\mathbb Q}\), every finite fiber \(C=c\) has
a root of \(f_c\) of odd multiplicity. It is not a node; infinity
is a pole of \(C\). The double cover \(w^2=A_S(X)\) is therefore
unramified above this root. Some place of \(E\) above \(c\) has
odd ramification index. A quadratic intermediate field ramified at
\(c\) would force every such index to be even, by the tower formula.
A nontrivial quadratic extension of \(\overline{\mathbb Q}(C)\)
must have a finite branch point: a squareclass representative with even
valuation at every finite place is already a square. Thus there is no
geometric quadratic intermediate.

The curve \(w^2=A_S(X)\) is geometrically integral, so its function
field has constant field \(\mathbb Q\). Hence there is no constant
quadratic subfield either. There is no quadratic intermediate between
\(\mathbb Q(C)\) and \(E\).

**How does rational-twist admission imply reducibility of a fixed polynomial?**
Choose \(0\le h\le\binom{36}{2}\) making \(\theta=X+hw\)
primitive. Each pair of embeddings excludes at most one choice. The
algebra \(\mathbb Z[C][X,w]/(f_C,w^2-A_S)\) is free of rank 36,
so the characteristic polynomial of \(\theta\) is monic in
\(\mathbb Z[C,Z]\). Let its generic distinct roots be \(\theta_i\).
For an unordered partition \(\pi=\{I,I^c\}\), \(|I|=18\), set
\[
 u_{I,k}=\sum_{i\in I}\theta_i^k-\sum_{i\notin I}\theta_i^k,
 \qquad q_\pi=\left(\sum_{k=1}^{18}b^{k-1}u_{I,k}\right)^2.
\]
Newton identities show that these vectors distinguish the partitions
up to the common sign from complementation. Distinct partitions give
distinct squared polynomials in \(b\), of degree at most 34. Some
integer \(0\le b\le34\binom m2\), where
\(m=\tfrac12\binom{36}{18}\), therefore separates them all. Put
\[
 R(C,Z)=\prod_\pi(Z-q_\pi).
\]
Its coefficients are symmetric integral polynomials in the \(\theta_i\),
so \(R\in\mathbb Z[C,Z]\) is monic. The degree and bound on \(b\)
are absolute constants.

There is no linear factor over \(\mathbb Q(C)\). A rational root
would be a Galois-fixed \(q_\pi\), hence would fix its unordered
partition. The transitive action on the 36 embeddings then acts
nontrivially on its two blocks. Its index-two kernel contains an
embedding stabilizer; the corresponding quadratic field lies in
\(E\), a contradiction.

One can obtain the coefficients without constructing a normal closure.
Multiplication by \(q(\theta)=\sum_{k=1}^{18}b^{k-1}\theta^k\)
induces an additive endomorphism of \(\bigwedge^{18}E\). Subtract
its total trace on \(E\) from twice this induced endomorphism, then
square. Its characteristic polynomial is \(R^2\): complementary
subsets give the same squared eigenvalue. Extract the monic polynomial
square root. This fixed, enormous construction is for the proof; the
actual [admission test](rational-twist-admission.md) uses a different
polynomial-time algorithm.

At integral \(C=c\), the algebra is étale. If \(A_S(\alpha_c)\)
is square, it is \(K_c\times K_c\), whose components give two
invariant blocks of 18 embeddings. If the element is a nonsquare
rational twist, its quadratic extension contains a rational quadratic
field; restriction to that field gives the blocks. In either case
\(q_\pi\), the square of the difference of the block traces, is
rational. Thus \(R(c,Z)\) has a rational root.

This remains true if specialized \(\theta_i\) or \(q_\pi\)
collide: embeddings of the specialized étale algebra still index the
symmetric product. Factor generically \(R=\prod_\nu R_\nu\) into
monic irreducibles in \(\mathbb Z[C,Z]\). Each has \(Z\)-degree
at least two, preserved under specialization. A rational root of
\(R(c,Z)\) makes some \(R_\nu(c,Z)\) reducible. No discriminant
or primitive-element exceptions need to be discarded.

**Are heights uniform in the input?** All construction dimensions and
degrees are fixed; logarithmic coefficient heights are \(O(B)\).
The same holds for factors. To see this, substitute
\(C=V,Z=V^{D+1}\), \(D\ge\deg_C R\). Coefficients remain
injectively encoded; each monic factor divides the resulting monic
univariate polynomial. A root bound gives logarithmic factor height
\(O_D(1+\log H(R))\). Translating \(C=C_*+j\) preserves an
\(O(B)\) bound. Including \(\log(1+|C_*|)\) in \(B\) is necessary.

The one-parameter, one-polynomial-variable case of
[Cluckers–Dèbes–Hendel–Nguyen–Vermeulen, Theorem 1.10, printed page 4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A7BCAEBF00B8B165D6DDB3FFB9B40B97/S2050509425100960a.pdf/improvements_on_dimension_growth_results_and_effective_hilberts_irreducibility_theorem.pdf#page=4)
bounds reducible specializations of irreducible
\(F\in\mathbb Z[j,Z]\), of total degree \(D_F\), by
\[
 A_0\,2^{118(D_F+1)}(1+\log H(F))^{10}\sqrt T
 \qquad (|j|\le T,\ T\ge2),
\]
with absolute \(A_0\). Apply it to the fixed number of
\(R_\nu(C_*+j,Z)\), and then to the seven subsets, to obtain (1).
The dependence is polynomial in logarithmic height, not coefficient
height. The public data can be conditioned on first.

**Does the two-twist source give smaller resolvents?** In the
[modified source](degree-eighteen-rational-twists.md), let \(M\) be
its modulus and \(C_*\) its least admissible coefficient above the
cutoff. Use \(C=C_*+Mj\). For \(j\ge0\), every rational twist
is represented by \(s=1\) or \(s=-3\). For each subset and sign,
\[
 \mathbb Q(X,Y),\quad Y^2=sA_S(X),\qquad
 j=-\frac{f_0(X)+288NC_*L(X)^2}{288NM L(X)^2}
\]
has degree 36 over \(\mathbb Q(j)\). Some integer
\(3\le\lambda\le633\) makes \(Y+\lambda X\) primitive. Then
\[
 Q_{S,s}(j,Z)=\operatorname{Res}_X\left(
 f_{C_*+Mj}(X),(Z-\lambda X)^2-sA_S(X)\right)
\]
is monic of \(Z\)-degree 36, irreducible over \(\mathbb Q(j)\),
of \(j\)-degree at most four, and of total degree at most 40.
The fixed Sylvester determinant gives logarithmic height
\(O(B+\log(1+M))\). If \(sA_S(\alpha_c)=v^2\), its specialization
factors as
\[
 \operatorname{Nm}_{K_c/\mathbb Q}(Z-\lambda\alpha_c-v)
 \operatorname{Nm}_{K_c/\mathbb Q}(Z-\lambda\alpha_c+v),
\]
two monic degree-18 polynomials, including repeated-root cases.
The same theorem applied to these fourteen degree-at-most-40 polynomials
proves (1) on this progression with a smaller absolute degree constant.
The modulus has polynomial bit size. No change to the complexity target
is being claimed from this reduction in proof constants.

The remaining constructive question is whether a deliberately acquired
coefficient can supply global admission at sufficient frequency while
retaining the independent derivative tags. Neither uniform-coefficient
bound resolves it. The [elliptic certificate](elliptic-global-admission.md)
gives the exact rational norm equation a construction would have to solve.

**Does substituting \(C=1+Z^2\) force generic admission?** It does not.
The no-quadratic-intermediate conclusion persists under this quadratic
base change. In fact an extension with no quadratic intermediate is
linearly disjoint from every finite Galois extension of 2-power degree:
a nontrivial intersection would be a subfield of a Galois 2-extension
and would itself contain a quadratic subfield. This follows by placing
the corresponding proper subgroup in a maximal subgroup of index two.
If a new quadratic intermediate appeared after a quadratic base change,
the normal closure of that quadratic tower would have 2-power degree.
Disjointness from this normal closure rules out the new intermediate.
This treats an independent indeterminate \(Z\), not its prescribed
value computed from the same tag-dependent coefficients.

An exact finite check also excludes an automatic admission identity for
the prescribed positivity formula. Take
\[
 N=323,\quad(a_1,a_2,a_3,a_4)=(0,20544,6912,25728),\quad
 (R_1,R_2,R_3,R_4)=(1,4,9,16),
\]
and
\[
 H_0=X^{14}+13243X^5+22560X^3+13152X^2+5952X+4608,
 \quad f_0=N^2+LH_0.
\]
Its node values, unit differences, inverse-tag derivatives, node residues
modulo 96, and polynomial congruences modulo 32 and 9 check exactly.
With \(U=2+\|f_0\|_1=217444782488471111\), use
\(C=1+(\|H_0\|_1U^{14})^2\). Then \(C\equiv33\pmod{47}\).
The polynomial \(f_C\) has simple roots 26 and 29 modulo 47, with
derivatives 23 and 26. Their \(L\)-values are 16 and 10, respectively
a square and a nonsquare. The resulting two \(\mathbb Q_{47}\)
branches exclude every rational twist of \(L(\alpha_C)\): a rational
scalar would need even 47-adic valuation and the same unit character
at both branches. These computations used exact integer arithmetic.
Since \(323=17\cdot19\), this is a coefficient-and-field fixture,
not a trial surviving preprocessing through 19, and not a density bound.
