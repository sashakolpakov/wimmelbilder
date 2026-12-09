# Low-precision affine-feature batches on the full product guard

Let \(N\ge64\) be odd, \(L=\operatorname{bitlen}N\), \(M=2^m=2^{L-1}\), and
\[
 q=\lceil m/2\rceil,\qquad R=2^q.
\]
Use \(v_2(0)=+\infty\) when a valuation is subsequently capped.
Fix a binary integer \(E\ge N\) and a positive rational \(\delta\). The physical domain and weight are
\[
 \Omega_M=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N,\
                                      xy\equiv N\pmod M\},
 \qquad
 W_\delta(x,y)=
   \left(\frac{y-x}{4xy+\delta(y-x)^2}\right)^{2E}.              \tag{1}
\]
All coordinates are odd. Let \(1\le j\le m\), \(J=2^j\), \(\beta\) odd, and define the complete low-precision feature fiber
\[
 \mathcal F_{\beta,j,c}
       =\{(x,y)\in\Omega_M:x+\beta y\equiv c\pmod J\}.           \tag{2}
\]
The full product guard remains modulo \(M\). The value \(c\) is reduced modulo \(J\); this is a union over the \(M/J\) possible full feature labels, not a replacement of the product modulus.

This note acquires fine positive sums and conditional updates on (2). A regular, state-independent slope class gives polynomial work for every fiber at \(J\asymp\sqrt M\). Unrestricted fresh slopes give expected polynomial work there. A particular valuation-adaptive partition needs at most two affine cosets for every slope. The global normalizer is not acquired. The [full-feature heat-bath theorem](affine-feature-heat-bath-on-a-dyadic-product-guard.md) is retained unchanged.

## Exact arbitrary-fiber description and deterministic invoice

For odd \(c\) there are no solutions. For even \(c\), the possible first coordinates satisfy
\[
 x^2-cx+\beta N\equiv0\pmod J,\qquad
       (x-c/2)^2\equiv D:=c^2/4-\beta N\pmod J.                \tag{3}
\]
Use a fixed even integer representative of \(c\). The canonical compressed dyadic square-root procedure gives \(\nu\le2\) disjoint first-coordinate classes modulo one period \(r=2^s\). In a nonempty case their exact parameters are as follows.

* If \(D=0\bmod J\), there is one class and \(s=\lceil j/2\rceil\).
* If \(v_2(D)<j\) is odd, there are no classes.
* If \(v_2(D)=2u<j\), put \(t=j-2u\). For \(t=1,2\), a soluble unit target gives one class and \(s=u+1=\lceil j/2\rceil\). For \(t\ge3\), a soluble unit target gives two classes and \(s=u+t-1=j-u-1\). Solubility is tested in the unit-square step.

These statements include \(j=1,2\). A soluble class is odd because the constant coefficient in the first polynomial of (3) is odd. The periods satisfy
\[
                     \lceil j/2\rceil\le s\le j.              \tag{4}
\]
The two-class representation is retained even if its union has an accidentally smaller period. [Dyadic root compression](../fine-line-sums-with-factored-quadratic-congruences.md)

Put \(H=2^{\max(s,q)}\). Refine each class \(x=x_0\bmod r\) into its \(H/r\) disjoint classes \(x=\xi\bmod H\). Since \(H^2\) is a multiple of \(M\), each refined class has the exact inverse-affine description
\[
 \begin{split}
 x&=\xi+Hz,\\
 y&=\eta+\sigma z+Mw,\qquad
 \eta=[N\xi^{-1}]_M,\quad
 \sigma=[-NH\xi^{-2}]_M,\qquad z,w\in\mathbb Z.                \tag{5}
 \end{split}
\]
Indeed \((\xi+Hz)^{-1}\equiv\xi^{-1}-Hz\xi^{-2}\pmod M\). Every resulting point has the full product guard, and its first-coordinate root class in (3) supplies the low feature condition. Conversely every point of (2) has exactly one of these representations. All bases, offsets and inverses have polynomial binary length.

The number of cosets in this explicitly acquired disjoint inventory is
\[
 B=\nu\,2^{\max(0,q-s)}
     \le 2\,2^{\max(0,q-\lceil j/2\rceil)}
     =O(1+\sqrt{M/J}).                                       \tag{6}
\]
Empty physical intersections may occur and are charged. This inventory does not enumerate the \(M/J\) full feature labels.

Each (5), intersected with a supplied physical prefix rectangle and the \(x<y\) half of the product cap, is within the [fine rectangle/coset source](fine-cap-grams-on-prefix-rectangles-and-lattice-cosets.md). Set its high-jet parameters to \(t=1-\delta<1,\ j_{\rm jet}=E\); its reading is exactly (1). Hence the entire fiber, and every prefix restriction, is acquired to relative error \(2^{-b_{\rm out}}\), with exact zero, in
\[
       O\bigl((1+B)\operatorname{poly}
            (L,\log(E+1),\operatorname{height}(\delta),
                              \text{feature data},b_{\rm out})\bigr).
                                                                    \tag{7}
\]
The work is linear in the explicit inventory up to the displayed polynomial. Positive aggregation uses only \(O(\log(B+1))=O(L)\) guard bits. The fine source charges the coset data in binary, not their numerical index.

The prefix construction and lazy fair-bit comparisons from the full-feature note therefore give approximate conditional samples with polynomial dependence on \(\log(1/\eta)\), and exact samples with expected work bounded by (7) times a polynomial in \(L\). All returned words obey the exact fiber guards. No separate reference word or relative masked-Gram inference is needed.

For comparison, without refinement the inverse has the finite polynomial expression
\[
 N(\xi+rz)^{-1}\equiv
 N\xi^{-1}\sum_{\ell=0}^{K-1}(-r\xi^{-1}z)^\ell\pmod M,
                 \qquad K=\lceil m/s\rceil .
\]
At \(j\ge q\) its degree is at most three. This nonlinear coordinate substitution need not preserve the physical convex caps, so fixed polynomial degree alone is not an invocation of the convex source. The acquired decomposition above uses actual affine pieces.

## Regular slopes: constant inventories at half precision

Restrict to the global slope class
\[
                         \beta N\equiv3\pmod4.                \tag{8}
\]
This class is independent of the current state and is uniformly samplable with \(m-2\) fair bits. At every admitted word, \(\beta y\equiv-x\pmod4\), so a compatible \(c\) is \(0\bmod4\). For such a \(c\), \(D=c^2/4-\beta N\equiv1\bmod4\) is a unit. At \(J\ge8\), an incompatible unit target returns empty; every soluble one has exactly two canonical classes modulo \(r=J/2\). Thus
\[
                    B=2\max(1,2R/J).                         \tag{9}
\]
All positive sums and conditional samples in (7) have this uniform invoice, even for an arbitrary supplied \(c\).

In particular \(J=R\) uses at most four cosets, and \(J=2R<M\) uses at most two. The latter batches \(M/(2R)=\Theta(\sqrt M)\) possible full feature labels without listing them. These are actual fine sources for every \(\delta>0\), including the farther-left poles of the guarded menu.

There is also a sharper reach statement for this regular-slope chain. From a current word put \(r_\beta=\beta Nx^{-1}\bmod M\). Then \(x-r_\beta\equiv2\bmod4\). Any successor \(z\) in its low feature fiber obeys
\[
                 (z-x)(z-r_\beta)\equiv0\pmod J.
\]
Exactly one of the two factors has valuation one, so the other has valuation at least \(j-1\). Consequently
\[
                        z\equiv x\ \hbox{or}\ r_\beta
                                             \pmod{J/2}.      \tag{10}
\]
For a fresh uniform slope in (8), and any fixed dyadic \(4\le h\le J/2\), the new class \(r_\beta\bmod h\) is uniform among the \(h/4\) classes congruent to \(-x\bmod4\). For any fixed target set \(\mathcal R_h\) of odd residues, the probability of a first hit in \(T\) proposed fibers is at most
\[
       \Pr(\text{initial hit})+4T|\mathcal R_h|/h,              \tag{11}
\]
capped at one. The statement covers every admitted word of those fibers. Taking the true proper-divisor residue set also covers low-bit divisor-completion tests, as in the full-feature note; both-coordinate inspection uses its inverse-closed version.

## Expected inventory for fresh unrestricted slopes

Now fix an admitted current word, draw \(\beta\) uniformly from all odd residues modulo \(M\), and set \(c=x+\beta y\bmod J\), with \(j\) fixed before this draw. Write \(a_j=\lceil j/2\rceil\), and consider \(v=v_2(x-r_\beta)\), capped at \(a_j\). The uniformity of \(r_\beta\bmod M\) gives
\[
 \Pr(v=t)=2^{-t}\quad(1\le t<a_j),\qquad
                  \Pr(v\ge a_j)=2^{1-a_j}.                    \tag{12}
\]
If \(v<a_j\), then \(2v<j\). In the factored equation
\((z-x)(z-r_\beta)=0\bmod2^j\), a root must agree with exactly one of the two centers modulo \(2^{j-v}\). These are two disjoint classes. If \(v\ge a_j\), the root set is the single class \(x\bmod2^{a_j}\). Thus the exact canonical refinement count is
\[
 B(v)=
 \begin{cases}
 2\max(1,2^{q-j+v}),&v<a_j,\\
 2^{q-a_j},&v\ge a_j .
 \end{cases}                                                  \tag{13}
\]
This argument, unlike a discriminant division, also covers \(j=1,2\) directly: then \(a_j=1\), the first case is absent, and the fiber's first-coordinate condition is simply oddness.

Consequently
\[
 \begin{split}
 \mathbb EB
 &=2\sum_{t=1}^{a_j-1}2^{-t}\max(1,2^{q-j+t})
                                  +2^{q+1-2a_j}\\
 &\le 2+j\,2^{q-j}.                                           \tag{14}
 \end{split}
\]
For the last inequality, bound the part where the maximum equals one by
\(2\sum_{t\ge1}2^{-t}<2\); each other summand equals \(2^{q-j+1}\), and the final term is \(2^{q-j+1}\) for even \(j\), or \(2^{q-j}\) for odd \(j\). If \(j\le q+1\), all summands already use the second branch of the maximum and the exact value is \(j\,2^{q-j}\). In particular \(\mathbb EB=q\) at \(j=q\).

Equation (7) is linear in \(B\) up to a polynomial independent of its realized value, so (14) is an actual expected source bound, not an unpriced expected root count. Choosing \(J=R\) gives an expected-polynomial conditional update for a fresh unrestricted slope, uniformly conditional on the entire previous history. A fixed precision chosen independently of the current state, followed by this fiber heat bath, is reversible for the guarded weight. The worst individual singular query still has the larger deterministic invoice (6).

## A valuation-adaptive partition with at most two cosets

There is a stronger update, with a different precision-selection rule. For a fixed odd \(\beta\), define at a current word
\[
 v_*=\min\{v_2(x-\beta Nx^{-1}),q\},\qquad
                  j_*=\min(m,q+v_*).                          \tag{15}
\]
The capped valuation is computed modulo \(R\), with zero difference assigned value \(q\). Both quantities are acquired by ordinary modular arithmetic.

If \(v_*<q\), then \(j_*=q+v_*\), including when \(m\) is odd and \(j_*=m\). The two roots of the feature equation are exactly
\[
                         z\equiv x\ \hbox{or}\ r_\beta
                                                        \pmod R.
                                                                    \tag{16}
\]
If \(v_*=q\), then \(j_*=m\) and there is just the class \(z=x\bmod R\). These assertions follow from the two valuation cases proving (13). Each class in (16) is already an exact full-\(M\) inverse-affine coset. Every such update therefore needs at most two fine source calls per prefix, independently of the numerical powers and of the slope's singularity.

This state-dependent precision is a genuine fixed-\(\beta\) partition, not an arbitrary state-dependent choice of heat-bath kernel. If \(z\) belongs to (16), then
\[
 z-\beta Nz^{-1}\equiv
       \pm(x-\beta Nx^{-1})\pmod R.
\]
The capped valuation, and hence \(j_*\), is unchanged. Thus for this \(\beta\), the label
\[
               \bigl(j_*(w),\,x+\beta y\bmod2^{j_*(w)}\bigr)
                                                                    \tag{17}
\]
has as its fiber precisely the ordinary low-precision feature fiber used in the update. Resampling that fiber is a reversible heat bath. Choosing \(\beta\) from a state-independent distribution preserves reversibility.

For fresh uniform odd \(\beta\),
\[
 \mathbb E(j_*-q)\le\mathbb Ev_*
           =\sum_{t=1}^{q}2^{1-t}<2.                          \tag{18}
\]
So the feature usually uses only a constant number of bits beyond half precision, and every query has the constant-coset source bound. With uniform slopes the old-or-uniform-reflection reach argument holds modulo \(R\): for any dyadic \(2\le h\le R\) and fixed target residues,
\[
       \Pr(\text{hit by }T)
            \le\Pr(\text{initial hit})+2T|\mathcal R_h|/h.      \tag{19}
\]
This is separate from the predictable-precision bound below; (15) deliberately chooses its precision after the slope is known.

The partition has a simple finite-state interpretation. Let \(\mathcal B_a\) be the full guarded physical bucket \(x=a\bmod R\), and let
\[
                         B_a=\sum_{w\in\mathcal B_a}W_\delta(w).
\]
Each \(B_a\), its exact zero, and its conditional sampler are acquired by one affine-coset source. At a current bucket \(a\), fresh uniform \(\beta\) proposes the uniform odd bucket
\(b=\beta Na^{-1}\bmod R\). The label (17) is exactly the unordered pair of buckets \(\{a,b\}\). If \(a\ne b\), choose bucket \(b\) with probability \(B_b/(B_a+B_b)\), otherwise choose \(a\), and sample its conditional physical law. A zero \(B_b\) rejects; if \(a=b\), simply resample that one bucket.

Off the diagonal, the bucket transition is
\[
                  K(a,b)=\frac2R\frac{B_b}{B_a+B_b}.
                                                                    \tag{20}
\]
This is Barker's acceptance rule for a uniform independence proposal. Detailed balance for \(B_a/\sum_c B_c\) is immediate, and all ratios are acquired by the fine sources and lazy coins. The classical acceptance rule is recorded in [Barker (1965), equation (3), p. 121](https://www.publish.csiro.au/ph/pdf/ph650119#page=3). This identification does not compute \(\sum_c B_c\) or give a global independent sample.

## Predictable precision: an inventory-based reach invoice

The following is a different, deliberately scoped accounting statement. Let \(h\) be dyadic with \(2\le h\) and \(h^2\le R\). Before drawing each fresh unrestricted uniform slope, a procedure chooses \(J=2^j\), \(1\le j\le m\), from the previous history. It may restart from a previously visited state. Assign this query the predictable slot charge
\[
                              C_j=1+R/J.                      \tag{21}
\]
Fix a target residue \(p\bmod h\). Before the first target-class hit, the current \(x\) has \(t=v_2(x-p)<\log_2h\). Any admitted word \(z=p\bmod h\) in the proposed fiber has \(v_2(z-x)=t\). Its product factorization forces
\[
                 r_\beta\equiv p
                       \pmod{\min(h,\,2^{j-t})}
\]
when \(j>t\); when \(j\le t\), impose no condition. Conditional on the past, the probability is in either case at most
\[
 \min\{1,\,2\max(1/h,2^t/J)\}
                 \le\frac{2(1+R/J)}h,                         \tag{22}
\]
because \(2^t<h\) and \(h^2\le R\).

Union over a fixed target set \(\mathcal R_h\) and over the queries, stopping at first hit. If the predictable total slot budget is at most \(C\) on every run, then
\[
          \Pr(\text{hit})\le
             \Pr(\text{initial hit})+2C|\mathcal R_h|/h.        \tag{23}
\]
With a random finite budget, replace \(C\) by the expectation of the sum of the charges. This follows by conditional expectation and summing nonnegative first-hit indicators; no independence of successive states is assumed.

Every nonempty anchored fiber in the explicit canonical refinement has
\(B\ge\max(1,R/J)\), since its root period is at most \(J\). Therefore \(C_j\le2B\). For completed refinement inventories, or a policy charging the full inventory when a query begins, the slot budget in (23) is at most twice the number of listed cosets. Empty physical cosets and failed tests in that inventory count as work. This is not a runtime lower bound for partial early-abort searches, for an alternative cheaper contraction, or for extracting information from a scalar or internal transcript before completing that inventory.

For \(h=2^{\lfloor q/2\rfloor}=\Theta(N^{1/4})\), a residue class can be followed by the paid low-bit divisor-window test, so the same event bound covers these class completions. It covers any admitted point revealed from a proposed fiber. Both-coordinate inspection uses an inverse-closed target set, such as all proper-divisor residues. The initial term is not presumed small; any successful initial arithmetic screen has already supplied its own factor.

The source and transition theorems, the regular-slope bound (11), the valuation-adaptive bound (19), and the predictable-slot bound (23) have different conditioning hypotheses. They do not establish a general factor-search or mixing lower bound, nor do they acquire the global guarded scalar used by the [global-value receiver](factor-recovery-from-global-guarded-profile-values.md). They exclude separate arithmetic exits from scalar values and unrelated proposal/support transcripts. The newly paid operation is the complete low-precision fiber itself, with its stated finite inventory or its proved slope-averaged cost.

