# Sampling quadratic-stable Hurwitz lattices at auxiliary and ramified moduli

Let \(\mathcal H\) be the Hurwitz order. Supply integral pure quaternions \(z_i^2=-n\), put \(T=\operatorname{diag}(z_i)\), and give \(S=\mathcal H^k\) the Hermitian Gram \(B I_k\). Here \(B>1\) is odd. An output consists of the actual lattice \(S'\) between \(S\) and \(B^{-1}S\), its inclusion and Gram, and the integral action of \(T\). The following choices are possible in expected polynomial bit time.

* For \(k=2\) and any \(\gcd(B,2n)=1\), sample uniformly from all \(T\)-stable unimodular overlattices, at all prime powers and with any combination of split and inert primes. One can also give the standardized two-row frame.
* For \(k=3\), squarefree \(B\mid n\), and each \(z_i\) nonzero modulo every prime of \(B\), sample uniformly from all such overlattices at the ramified modulus itself. One may take \(B=N\), \(n=2N\) or \(34N\), and the three primitive poles of the same public native label. No standardization to \(\mathcal H^3\) is needed for this output.
* On the same squarefree native inputs, a full uniform **two**-row ramified sampler even for the repeated pair \(z,-z\) would give a proper divisor of every composite \(N\) with at least two prime factors with probability at least \(1/2\) per draw.

The split two-row construction, the two-gcd thinning step, quaternionic module lift and rank-two standardization come from [the simultaneous stability construction](/tmp/simultaneous-quadratic-stability-in-two-row-hurwitz-completions-discussion.md). These statements give a mixed and a ramified extension. The three-row operation has a different local output law from the two-row one. In particular the third assertion does not follow by dropping a column of the three-row output.

## A modular norm subroutine

For any odd \(B\) and units \(a,g\bmod B\) we use a solution of \(x^2+a y^2=g\bmod B\). This classical bivariate congruence admits randomized polynomial-time algorithms. We include an independent proof for precisely the unit inputs needed here from the already checked progression and conic constructions. Only the resulting residue is used. [Adleman–Estes–McCurley, Math. Comp. 48 (1987), 17–28](https://doi.org/10.1090/S0025-5718-1987-0866095-8) · [McCurley, §3](https://www.mccurley.org/papers/oddsends.pdf#page=8)

Take a positive odd \(M_1\equiv a/2\bmod B\) of size at most \(2B\) and \(M_2=M_1(4B^2+1)\). The extra multiplier is between consecutive squares. Thus \(-2M_1\) and \(-2M_2\) define distinct quadratic fields. Both radicands reduce to \(-a\bmod B\). Set \(Q=8BM_1M_2\), and set \(c=g\bmod B,\ c=1\bmod 8M_1M_2\) by CRT. The two real quadratic characters \(\xi_i=(-8M_i/\cdot)\) on the units modulo \(Q\) are distinct and nonprincipal, and \(\xi_i(c)=1\).

At \(Y=Q^C\) for a sufficiently large effective absolute constant, choose an index \(i\) fairly and run a single raw prime-progression trial. Either test a uniform candidate up to \(Y\) in class \(c\), or choose a uniform \(b\in\ker\xi_i\) and test independent candidates in classes \(b,c/b\). Choose the two arms fairly. On acceptance the prime or product \(m\) is factored and each of its primes splits in field \(i\). All are prime to \(Q\) and \(m\equiv c\bmod Q\). A prime test and the rejection to sample a unit with \(\xi_i=1\) have polynomial bit cost. For a common modulus there is at most one exceptional character. If it exists, take any \(i\) with \(\xi_i\) different from it. A negative exceptional sign on \(c\) makes the first arm favorable. For a positive sign, its restriction to \(\ker\xi_i\) is nontrivial, so a fair half of the \(b\)'s make both arms of the product favorable. If there is no exceptional character every unit class is favorable. In each favorable progression the effective lower bound gives prime acceptance \(\gg1/\log Y\). The random trial therefore has inverse-polynomial success on each prescribed input. This bound needs no estimate on an exceptional zero's distance to one. [Thorner–Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878#page=3) · [Two-arm split-prime progression construction](/tmp/native-genus-lifts-of-written-units-and-factored-norm-intertwiners-discussion.md)

Compute \(b_0^2=-2M_i\bmod m\) by square roots at its known primes and CRT, using Hensel lifting if a prime occurred twice. The order ideal \((m,b_0+\theta)\), \(\theta^2=-2M_i\), is primitive invertible, good at \(2M_i\), of norm \(m\). The ramified root \(1\) of \(m\bmod M_i\) is known. The unimodular conic construction gives a rational element of norm \(m\) with both rational coordinates having denominator prime to \(B\). In detail, take the conic algorithm's three slopes \(0,1,2\), selecting a good slope separately on the full coprime blocks of \(BM_i\) by gcd saturation and CRT. The conic denominator polynomial has degree at most two and is nonzero over each odd residue field because its defining row is primitive and the change to polynomial coefficients has determinant four. This extra denominator guard is allowed even at primes outside the original discriminant. Reducing the two coordinates modulo \(B\) gives \(x,y\). All heights are polynomial in the input bit length. [Unimodular conic and three-slope construction](/tmp/oriented-class-halving-in-native-quadratic-orders-discussion.md)

## Common finite module

Write \(R=\mathbb Z/B\mathbb Z\). Obtain \(x^2+y^2=-1\bmod B\) by the preceding result. Map quaternion \(i,j\) to the matrices
\[
 \begin{pmatrix}0&-1\\1&0\end{pmatrix},
 \qquad \begin{pmatrix}x&y\\y&-x\end{pmatrix}.
\]
Their squares and anticommutation are as required. Together with their product and the identity these form a basis of \(M_2(R)\), since \(2\) and \(x^2+y^2\) are units. This splits \(\mathcal H/B\mathcal H\) without knowing the primes of \(B\). The adjoint is the usual symplectic one. Morita coordinates \(W=(R^2)^k\) have alternating pairing the sum of the area forms on the blocks. Write \(Z_i\) for the resulting matrices of \(z_i\). In each stated case \(Z_i\) is nonscalar over every residue field: it is trace zero with square a nonzero scalar in the first case, or a nonzero nilpotent in the second. Choose \(e_i=(1,s_i)\) with \(b_i=\det(e_i,Z_i e_i)\) a unit, using the same three-value CRT selection. The determinant polynomial is identically zero only for a scalar matrix. Thus \((e_i,Z_i e_i)\) is a basis.

Under Morita, stable selfdual submodules \(L\subset W\) give exactly the stable unimodular overlattices. Undo the column equivalence, lift the resulting right submodule to \(S\), divide these lifts by \(B\) and add \(S\). Integer HNF acquires the lattice, its pairing, and \(T\) in its new basis. The discriminant pairing and stability both descend through these explicit operations. In rank two one may supply a rational realization of \(B I_2\) by left multiplication by an integral quaternion of norm \(B\), then apply the established fixed-rank standardization. [Two-row integral standardization](/Users/sasha/rumor/two-row-hurwitz-gram-completions.md) · [Four-square norm construction](/tmp/rumor-primitive-seeds-and-uniform-four-square-conditionals-v2.md)

## Two rows away from ramification

Write \(A=R[t]/(t^2+n)\) and \(\bar t=-t\). Relative to the cyclic bases, the map \(D_0:e_1\mapsto e_2,\ Z_1e_1\mapsto Z_2e_2\) intertwines the actions. Its determinant is the unit \(b_2/b_1\). Solve the modular norm equation for an element \(u\in A^\times\) of norm \(-1/\det D_0\), then compose \(D_0\) with multiplication by \(u\) on the first block. The new intertwiner \(D\) has determinant \(-1\). Its graphs with signs \(+\) and \(-\) are complementary stable Lagrangians, as two is a unit. This construction imposes no requirement on the splitting of \(-n\) at the unknown primes.

Parametrize the graph sum by \((s,t')\in A^2\), using \((s e_1,D s e_1)+(t'e_1,-D t' e_1)\). The alternating pairing is \(2b_1\) times the \(t\)-coefficient of
\[
     h((s,t'),(s',t''))=\bar s t''+\bar t' s'.
\]
For an \(A\)-submodule, alternating isotropy is equivalent to vanishing of this entire Hermitian form: pairing with a second argument multiplied by \(t\) also tests the scalar coefficient. Thus we have actual hyperbolic coordinates.

First sample a uniform projective point \((x:y)\in\mathbb P^1(R)\) by a uniform primitive pair, and take the \(A\)-line generated by \((x,t y)\). Each local generic free isotropic line occurs exactly once. At an inert prime power a primitive generator has a unit coordinate. If the first is one, isotropy puts the second in \(tR\). If the second is normalized to \(t\), isotropy puts the first in \(R\). The two charts are the ordinary projective charts. At a split prime power write \(t=(r,-r)\). The first branch is generated by \((x,r y)\), which runs over every projective line there, and the other branch is its uniquely determined annihilator for the cross pairing. This proves exact uniformity and the independent local generic laws.

For a split \(p^a\parallel B\), every stable Lagrangian is a submodule \(U\) in the first branch and its exact annihilator in the second. For the free-line count \(W=(p+1)p^{a-1}\) and full count \(S\), the split construction proves \(1-W/S\le 2/p-1/p^2\) and gives the exact weighted type sampler. For an inert \(p^a\), let \(d\) be the largest common \(p\)-power content exponent of the submodule. Selfduality forces
\[
  p^{a-d} A^2\subset L\subset p^d A^2,\qquad 0\le 2d\le a
\]
in local coordinates. Put \(r=a-2d\). If \(r>0\), dividing the middle module by \(p^d\) and reducing modulo \(p^r\) gives a primitive selfdual submodule over the unramified quadratic ring of length \(r\). It contains a primitive vector, whose free isotropic line already has half the ambient additive length and is its own orthogonal. Conversely every such line lifts by full inverse image in this quotient. For \(r=0\) the single central module \(p^d A^2\) occurs. The counts at depth \(d\) are therefore \((p+1)p^{r-1}\) or one. The ratio \(S/W\le(1-p^{-2})^{-1}\) follows by summation, including the smaller central term. Thus at inert primes the nongeneric probability is at most \(p^{-2}\).

Use the split source's two independent residues and factor their product's gcd with \(B\) to discover candidate primes, each with probability \(2/p-1/p^2\). Expected trial division, with primality checks on remaining cofactors, costs a bit-polynomial times \(\sum_{p\mid B}p(2/p-1/p^2)\). At each discovered prime determine its actual split or inert type, recover \(a\), and thin to \((1-W/S)/(2/p-1/p^2)\). At a retained inert prime choose a positive depth by the displayed exact counts, and a uniform line at the shorter modulus, or the central module. At a retained split prime use the submodule orbit counts and uniform invertible matrices of the split source. One may choose either labeling of the split roots for a discovered prime. Perform the replacements by CRT. Every local law is now exactly full and uniform, independently. The auxiliary modular norm choices do not affect this conditional law.

## Three rows at the squarefree ramified modulus

Here \(T(x,y)=(0,x)\) in cyclic coordinates \(x,y\in R^k\), and the alternating form is \(q(x,y')-q(y,x')\) for the symmetric bilinear form \(q(x,y)=\sum_i b_i x_i y_i\). Over each \(\mathbb F_p\), let \(U\) be the top projection of a stable Lagrangian. Its bottom intersection is \(U^\perp\). Closure under \(T\) requires \(U\subset U^\perp\), and the remaining freedom is a linear map \(U\to R^k/U^\perp=U^*\) whose bilinear form is symmetric. Conversely these data give a stable Lagrangian. In rank three a nondegenerate ternary form has isotropic dimension at most one. The zero subspace contributes just the entire bottom plane. Every isotropic line contributes \(p\) symmetric lifts.

To sample the generic lines globally, obtain an isotropic \(w=(x,y,1)\) for \(q\) using the modular norm algorithm with coefficients \(b_2/b_1,-b_3/b_1\). Choose a vector pairing to one with \(w\), then subtract its squared length times \(w/2\) to make it isotropic as well. These vectors span a unimodular hyperbolic plane. Its rank-one orthogonal complement has an acquired generator by Smith form, with unit coefficient \(d\). In these coordinates the norm is \(2XY+dZ^2\). Uniform \((s:t)\in\mathbb P^1(R)\) gives the line through
\[
              (s^2,-d t^2/2,st).
\]
Over each residue field, the chart \(X\ne0\) recovers \(t/s=Z/X\), and \(X=0\) is a single point. This proves exact independent local generic lines and the count \(p+1\). For a chosen generator \(w'\) in the original coordinates, choose \(\lambda\in R\) uniformly and take all \((c w',y)\) satisfying \(q(w',y)=c\lambda\). This is the uniform symmetric lift at each prime and can be written by modular linear algebra.

There are \(p(p+1)+1\) local outcomes. Draw a further independent uniform primitive triple \((u,v,w'')\in R^3\) and set \(G=\gcd(B,u,v)\). At each prime the triple gives a uniform projective-plane point, and the event \(p\mid G\) singles out one projective point, of probability \(1/(p^2+p+1)\). Replace the module by the entire bottom plane over \(G\), retaining the generic one over \(B/G\). These are coprime because \(B\) is squarefree. Independent CRT decisions therefore implement the exact full law with no prime tests on the factors of \(G\). The probability a uniform tuple in \(R^j\) is primitive is at least \(1/\zeta(j)\) for \(j=2,3\). The output is a fixed-rank integral lattice with its \(T\)-action and original columns. All auxiliary data depend solely on the public poles and fresh randomness.

## The ramified two-row comparison

Use the pair \(z,-z\) with common cyclic vector, so that \(q(x,x)=b(x_1^2-x_2^2)\). The two isotropic lines are \((1,1)\) and \((1,-1)\) at every odd \(p\mid B\). The full law therefore has \(2p+1\) outcomes, with one all-bottom choice and \(p\) choices on each of these two lines. From a written overlattice recover its discriminant submodule and top projection by reduction, using the same matrix coordinates. The gcd of \(B\) and all entries of generators of the top projection isolates exactly the all-bottom primes. A proper gcd splits \(B\). When all primes have nonzero projection, take the gcd of \(B\) and all differences of the two top coordinates. This identifies precisely the positive lines, whose labels are conditionally independent fair bits.

For \(k_0=\omega(B)\ge2\) put \(e_p=1/(2p+1)\). The probability of missing a split by these two tests is at most \(\prod e_p+2^{1-k_0}\prod(1-e_p)\). For any two distinct support primes this is bounded by \(e_p e_q+(1-e_p)(1-e_q)/2\le1/2\), since \(e_p,e_q\le1/7\). Primitive poles at either paired native label can be acquired in expected polynomial time. The converse with supplied factors uses the displayed finite local lists and weights. The uniform three-row sampler above instead gives a uniform point on each local conic on its generic branch. Intersecting with the fixed plane \(x_3=0\) selects at most two of its \(p+1\) lines. The construction does not assert an efficient way to impose that intersection at all hidden primes.

## All odd row counts at the squarefree ramified modulus

The same ramified construction has expected bit cost polynomial in the numerical row count \(k=2h+1\) and \(\log B\), for \(h\ge1\). The output is still the complete stable overlattice with its quadratic action. The following details give an algorithm with a constant number of gcd tickets, independent of \(h\).

First put the nonsingular \(q\) over \(R\) in Witt coordinates
\[
             q((x,y,z),(x,y,z))=2x^t y+d z^2
\]
with \(x,y\in R^h\), \(d\in R^\times\). To diagonalize a nonsingular Gram matrix, choose a random vector of unit length and split off its line, where unit length here means that its squared length is invertible. At every odd residue prime at most \(2/p\) of the vectors have zero squared length by the polynomial zero bound. The simultaneous success probability is at least \(\prod_{i=1}^{\omega(B)}(1-2/(2i+1))=1/(2\omega(B)+1)\). The orthogonal complement has a free basis by Smith form. On three diagonal units the modular norm construction supplies a primitive isotropic vector with third coordinate one. Split its hyperbolic partner as above. Repeating gives the stated basis. Operations on the modular matrices keep entries reduced, so repeated basis changes do not require large integral coefficients.

Consider the open set of maximal isotropic submodules transverse to the kernel of projection onto the \(x\)-coordinates, namely the graphs
\[
       z=w^t x,\qquad y=(K-dww^t/2)x,\qquad K^t=-K .
\]
Choose \(w\), the independent entries of \(K\), and all entries of a symmetric lift form on the graph uniformly over \(R\). This samples the open set of stable Lagrangians exactly. Its local size is \(W=p^{h(h+1)}\). For a graph basis with coordinate matrix \(V\) in the original top space, a lift with symmetric matrix \(H\) consists of pairs \((Vc,y)\) satisfying \(V^t q y=Hc\), where \(q\) in this matrix expression denotes the original Gram matrix.

At a known prime, the number of all local outcomes with projection dimension \(j\), \(0\le j\le h\), is
\[
 S_j=p^{j(j+1)/2}\prod_{i=0}^{j-1}
                \frac{p^{2(h-i)}-1}{p^{j-i}-1}.
\]
Indeed in odd dimension \(2s+1\) the number of isotropic lines is \((p^{2s}-1)/(p-1)\). In hyperbolic coordinates \(2XY+q_0(v)\), the chart \(X=1\) contributes \(p^{2s-1}\) lines. At \(X=0\) one gets the \(Y\)-axis and \(p\) lifts of each isotropic line for \(q_0\). This gives the formula inductively, starting in dimension one with no lines. Count flags by choosing successive isotropic lines in their orthogonal quotients, divide by the flag count of a \(j\)-space, then include the symmetric lifts. This gives the displayed \(S_j\).

Writing \(\kappa_p=\prod_{l\ge1}(1-p^{-l})^{-1}\), one has
\[
 \frac{\sum_j S_j}{W}\le
       \kappa_p\sum_{e\ge0}p^{-e(e+1)}.
\]
The leading exponent of \(S_j\) is \(j(2h+1-j)=h(h+1)-(h-j)(h-j+1)\); each numerator correction is at most one and the product of denominator corrections is bounded by \(\kappa_p\). Since \(\log\kappa_p\le p/(p-1)^2\), the nongeneric probability \(1-W/\sum_j S_j\) is at most \(8/p\) for \(p>64\). Trial-divide \(B\) up to 64, sampling those prime components directly. On the remaining modulus 32 independent uniform residues expose each prime with probability \(1-(1-1/p)^{32}\ge16/p\). Factor their product's gcd as in the two-row source. Thin independently to the exact nongeneric probability using the finite \(S_j\). No unknown-prime count is evaluated.

To sample the full law at a known prime, draw \(j\) by the displayed weights, then choose a full isotropic flag to dimension \(j\) uniformly. The chart recursion in the line count is itself an exact sampler: choose the chart by its cardinality, and in the recursive case choose a normalized representative of the shorter isotropic line and a uniform \(Y\). Form each orthogonal quotient in a new Witt basis and continue. All complete flags in a given \(j\)-space have equal multiplicity. Finally choose the symmetric lift form. This costs a polynomial in \(h,\log p\) including the exact integer weights. At a retained prime repeat this local method until the result lies outside the open set. The expected number of repetitions is at most \(p+1\), since \(S_h/W=\prod_{l=1}^h(1+p^{-l})\ge1+1/p\). Thus both factoring and local conditional sampling cost in expectation a bit-polynomial times \(1+\sum_{p\mid B}p\,[1-(1-1/p)^{32}]\), which is polynomial. CRT replacement proves the exact full independent local law. For the completely split étale action, the separate arbitrary-submodule sampler applies to even row count. [Even-rank submodules over an unfactored modulus](/tmp/uniform-submodules-in-even-rank-over-an-unfactored-modulus-discussion.md)

## Even ramified row counts and the choice of a maximal family

For \(k=2h\), repeat \(h\) pairs \(z,-z\). The quadratic form on the top projection is split hyperbolic with a written maximal half \(X_0\). At a prime, its total weight at dimension \(j\) is
\[
 S_j^{+}=p^{j(j+1)/2}\prod_{i=0}^{j-1}
       \frac{(p^{h-i}-1)(p^{h-i-1}+1)}{p^{j-i}-1}.
\]
The proof is the same flag calculation. In dimension \(2s\), counting \(x^t y=0\) according as \(x=0\) or \(x\ne0\) gives \((p^s-1)(p^{s-1}+1)/(p-1)\) projective isotropic lines. The orthogonal quotient of a hyperbolic space by a line and its partner is again hyperbolic. For example an isotropic vector with first half \(x\ne0\) can be sent to \((e_1,0)\) by paired dual basis changes and a skew-symmetric shear, and if \(x=0\) exchange the halves first.

In particular \(S_h^{+}=2p^{h^2}\prod_{l=1}^{h-1}(1+p^{-l})\). The leading exponent at dimension \(j\) is \(h^2-(h-j)^2\), and its correction factor is at most \(2\kappa_p^2\). Hence
\[
       \sum_j S_j^{+}\le 2\kappa_p^2 p^{h^2}
                           \sum_{l\ge0}p^{-l^2}.
\]
For \(p\ge3\) these bounds put a uniform probability of at least \(1/16\) on maximal dimension. Among maximal subspaces, the parity of \(\dim(U\cap X_0)\) is a fair bit. To see this, exchange one basis vector of \(X_0\) with its hyperbolic dual, obtaining another maximal half \(X_1\) meeting it in a hyperplane \(H\). Put \(a=\dim(U\cap H)\). Since \(U=U^\perp\), the space \(U\cap H^\perp\) has dimension \(a+1\), and maps to one of the two isotropic lines of \(H^\perp/H\). Thus its intersections with \(X_0,X_1\) have dimensions \(a,a+1\) in one order. The exchange is a measure-preserving involution that interchanges the parities.

On any two primes there is probability at least \(1/512\) that both projections are maximal and the parities differ. Then the ranks of the matrices spanning \(U+X_0\) differ at the two primes. Gcds of the integer Smith entries with \(B\) expose a proper factor; all other CRT components may be arbitrary. This gives an absolute one-draw splitting probability for every positive even row count, independently of its size. Sampling with the factors is polynomial by local flags, symmetric lifts and CRT. Primitive native poles may be obtained at the random paired label, with \(B=N\) in either case.

There is also a polynomial-time globally correlated law with the **correct single-prime marginals** in even rank. Take one fair sign for the entire modulus. At each prime give weight two to each maximal outcome of the indicated parity, zero to each maximal outcome of the other parity, and weight one to every nonmaximal outcome. The total local weight is \(\sum S_j^{+}\) for either sign. For the parity of the open graph chart, take graphs \(y=Kx\), \(K^t=-K\), and uniform symmetric lifts. Choose \(X_0\) as the opposite coordinate half, so the open graphs have intersection zero with it. For the other parity apply the single hyperbolic exchange above. The open chart's weight is \(2p^{h^2}\). The exact formulas show that its complement has weight fraction \(O(1/p)\) uniformly in \(h\) for \(p>64\): the maximal correction \(\prod_{l=1}^{h-1}(1+p^{-l})-1\) is \(O(1/p)\), while all lower dimensions cost \(O(\sum_{l\ge1}p^{-l^2})=O(1/p)\). Conversely the dimension \(h-1\) mass alone is \(\gg p^{h^2-1}\), uniformly, by the same positive product formula (the numerator factors \(\prod_{l\ge1}(1-p^{-l})\) have an absolute positive lower bound). A sufficiently large constant ticket count, with a constant trial-division cutoff raised accordingly, dominates the complement. At a discovered prime sample by the local flag law, accept proportionally to the indicated weight, and condition away from the open chart at expected \(O(p)\) trials. This proves the claimed invoice by the same expectation argument. Averaging the shared sign restores the full marginal separately at every prime. The full independent-prime law in the factoring reduction requires the additional independent parity choices.
