# How many polynomial pieces cover a dyadic inverse graph?

Fix odd \(n>0\), \(R=2^L\) with \(L\ge1\), and \(f(x)=n/x\bmod R\) at odd integers \(x\). An exact count of \(x\in I\) with \(f(x)\in J\) asks for the number of graph points in a rectangle of canonical representatives. The sibling repository gives two Euclidean floor sums per prefix count for \(y=cx\bmod M\), including composite \(M\) and nonunit \(c\). Adding an intercept shifts the two floor-sum offsets. Four prefix counts handle general endpoints. A separate prime-modulus variant with signed windows charges every pair of written terms. [Composite-modulus rectangle counts](../morerumor/research-audits/global-unconditional-audit-2026-12-06/NORM_RECTANGLE_AGGREGATION.md#rectangle-counts) · [Signed windows](../morerumor/PAIRED_STRIDE_STATE.md#counting-a-pair-of-windows)

For the integer product question take \(R>n\). Partition \(2\le x\le\lfloor\sqrt n\rfloor\) into \(O(\log n)\) integer intervals \(I=[a,b]\) with \(b<2a\). On each take \(J=[\lceil n/b\rceil,\lfloor n/a\rfloor]\), clipped to proper positive candidates. Every true pair with first coordinate in \(I\) belongs to that rectangle. Every product there satisfies \(0<xy<2n<n+R\), and \(n-R<0\). Consequently \(xy\equiv n\bmod R\) enforces exact equality inside the rectangle. This observation leaves the cost of counting or locating its inverse-graph points open.

## Degree and number of pieces

Let a piece be any subset of the odd addresses on which a single rational polynomial \(P(x)\) of degree at most \(d\ge0\) agrees with \(f\) modulo \(R\). Its values at the covered points must be integral at 2, meaning their reduced denominators are odd. This includes polynomials in an affine progression index with a chosen integer representative of each coefficient. Put \(D=d+1\) and \(k=\lceil L/D\rceil\).

**Each piece occupies at most \(D\) residue classes modulo \(2^k\).** Otherwise choose \(D+1\) covered addresses \(x_0,\ldots,x_D\) distinct modulo \(2^k\). The polynomial \(F(X)=XP(X)-n\) has degree at most \(D\), and \(v_2(F(x_i))\ge L\), with \(v_2(0)=+\infty\). Lagrange interpolation at zero gives

\[
 -n=F(0)=\sum_{i=0}^D F(x_i)\prod_{j\ne i}\frac{-x_j}{x_i-x_j}.
\]

Each denominator product has valuation at most \(D(k-1)<L\). Each numerator \(x_j\) is odd. Every summand has positive valuation, which contradicts odd \(n\). The argument only uses agreement on the chosen points and permits overlapping pieces.

For an interval of \(H\ge2\) consecutive integers, a piece contains at most \(D\lceil H/2^k\rceil\) of its addresses. Covering **all** its odd graph points therefore requires at least

\[
 \left\lceil\frac{\lfloor H/2\rfloor}{D\lceil H/2^k\rceil}\right\rceil
\]

pieces. For \(H=\Theta(2^{L/2})\) this gives \(\Omega(\min(2^{L/2},2^k)/D)\). The denominator \(D\) matters when the degree grows.

**A matching construction up to the degree factor** uses one piece per represented odd residue \(c\bmod 2^k\). On that class take

\[
 P_c(x)=n\sum_{j=0}^{d}(-1)^j(x-c)^j/c^{j+1}.
\]

The finite geometric sum gives \(xP_c(x)-n=(-1)^d n((x-c)/c)^D\), of valuation at least \(kD\ge L\). Choosing the inverse of \(c\) modulo \(R\) gives ordinary integer coefficients modulo \(R\). The global cover uses \(2^{k-1}\) pieces and an interval can also use one constant per odd address. After reading \(n\) and reducing it modulo \(R\), constructing the coefficients and membership congruence of each represented piece costs polynomial bit work in \(d,L\) for \(0\le x<R\). Counting the canonical outputs of a higher-degree piece in \(J\) is an additional operation.

## Affine congruences allowing either orientation

Let \(Ax+By=C\bmod R\) be primitive at 2, so at least one of \(A,B\) is odd. At any odd inverse-graph point \(Ax^2-Cx+Bn=0\bmod R\). Subtracting the equation at one such \(x_0\) gives

\[
                 2^L\mid(x-x_0)\bigl(A(x+x_0)-C\bigr).
\]

One factor must vanish modulo \(2^{\lceil L/2\rceil}\). For \(A\) odd, this allows at most two input residue classes at that modulus. For \(A\) even, \(B\) and \(C\) are odd and the second factor is odd, forcing \(x=x_0\bmod R\). Thus every primitive line meets the full inverse graph in \(O(1)\) points in an input interval of length \(\Theta(2^{L/2})\). Any explicit cover there by such lines costs \(\Omega(2^{L/2})\) lines.

These bounds concern writing pieces that cover every input address in the chosen interval. A scalar count can use cancellation or a representation of only the clipped relation. An existing Fourier construction for a particular square window evaluates an addressed term and sums two frequency digits exactly. Its remaining expression is an inverse-carry average. The cost of that remaining aggregate is open. [Exact Fourier contraction and its scope](semiprime-recovery-2026-12-01/sharp-witt-sections-and-kloosterman-alias-contraction.md#exact-contraction-of-the-high-frequency-digits)

## An output condition that can be summed through the inverse

A supplied odd residue condition \(f(x)\equiv r\bmod 2^j\), \(1\le j\le L\), is equivalent to \(x\equiv n r^{-1}\bmod 2^j\). For \(I=[a,b]\), the exact count of such \(x\) is \(\lfloor(b-t)/2^j\rfloor-\lfloor(a-1-t)/2^j\rfloor\), where \(t=[n r^{-1}]_{2^j}\). A signed list of such conditions on the output can therefore be summed on any input interval in polynomial bit work per term, charging the coefficient lengths and the resulting sum. A constant term counts all odd \(x\) in \(I\).

The length required by this particular output representation can be seen directly. Take \(L\ge2\) and a consecutive output interval \(J\subseteq[0,R)\) of length at most \(R/2\). Each odd \(y\in J\) has a distinct odd partner \(y+R/2\bmod R\) outside \(J\). Every congruence test modulo a proper power \(2^j<R\) has identical values on the two partners. Thus any signed linear combination that represents the interval indicator **on all odd outputs** needs one term of modulus \(R\) on at least one member of each such pair. The lower bound is the number of odd points in \(J\), and listing those singletons attains it. Applying a representation solely on \(f(I)\), or aggregating a family of terms implicitly, has a different requirement.

The arithmetic note gives the exact Newton degree on each low-bit input cell and a sufficient cost for deciding its remaining two-interval problem. [Inverse coordinates and conditional search bound](semiprime-recovery-2026-12-01/inverse-coordinate-ranges-and-boolean-degree.md#what-theorem-would-pay-the-required-search)

## An identity for the clipped count

In the tight dyadic rectangles above every product also satisfies \(xy>n/2\), because \(x\ge a\), \(y\ge n/b\), and \(b<2a\). Put \(M=R/2>n/2\). For pairs in the rectangle satisfying the coarser congruence \(xy\equiv n\bmod M\), the only possible products are \(n\) and \(n+M\). Let \(C\) count these pairs and let \(S_{11}\) be the sum of their integer products \(xy\). The exact number with product \(n\) is

\[
             \sum_{\text{coarse pairs}}\left(1-\frac{xy-n}{M}\right)
             =\frac{(M+n)C-S_{11}}{M}.
\]

Thus one mixed moment on the **same rectangle and same coarse pairs**, together with their count, distinguishes the two products. For approximate evaluations, an absolute error below \(M/2\) in the combined numerator suffices by integer rounding. At a smaller modulus, a written finite set \(T\) containing every possible integer \(j=(xy-n)/M\) and zero gives the selector \(\prod_{a\in T\setminus\{0\}}(j-a)/(-a)\). Using that identity through moments charges the degree, coefficient precision, and the acquisition of every required joint moment. Availability of the mixed moment at quarter cost is open.

Reducing the modulus by narrowing rectangles has a geometric cost in the existing Fourier estimate. Suppose a positive rectangle \([a,b]\times[c,d]\) has both spans nonzero and certifies the lift solely by \(n-M<xy<n+M\) throughout. Its product span gives \(2M>bd-ac=(b-a)d+a(d-c)\). For balanced factors this forces \(M/(b-a)\) and \(M/(d-c)\) to be at least constant multiples of \(\sqrt n\). These are the modulus-to-window ratios that enter the proved sufficient bandwidth for a smooth congruence reading. The inequality concerns that estimate and whole-rectangle lift certificate. [Smooth-window bandwidth and separately priced means](semiprime-recovery-2026-12-01/matching-two-computable-modular-hyperbola-readings.md#two-affordable-arrays)
