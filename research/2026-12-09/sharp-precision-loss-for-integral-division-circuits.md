# Sharp ternary precision loss for integral division circuits

Take a ternary unit \(x\in\mathbb Z_3^\times\), optionally with a second input \(y=N/x\) in \(\mathbb Z_3\). A written straight-line circuit uses integer constants, addition, subtraction, multiplication, binary nonnegative integer powers and reciprocals of units. Two further operations have the following promises at every input.

* A constant division \(A/3^t\) has \(t\ge1\) and \(v_3(A)\ge t\).
* A variable division \(A/B\) has a supplied integer cap \(t\ge1\), with \(0\le v_3(B)\le t\) and \(v_3(A)\ge v_3(B)\). A denominator of cap zero is a unit.

Assign costs
\[
   h_{\rm const}(t)=\lfloor\log_3(2t+1)\rfloor,\qquad
   h_{\rm var}(t)=\lceil t/2\rceil .                                    \tag{1}
\]
Let \(\Lambda\) be the maximum sum of these costs over a dependency path, with other gates costing zero. For every output and every \(E\ge1\), its value modulo \(3^E\) is determined by \(x\bmod3^{E+\Lambda}\). Each path budget is sharp in the worst case, even for a single output observed modulo 3. This holds for any prescribed sequence of division types and exponents on a path.

Let \(W\) be the maximum corresponding path sum of the actual exponents or caps \(t\). With \(D=E+W\) **numerically charged**, all output charts can be constructed in \(3^\Lambda\operatorname{poly}(D,\text{written input length})\) bit work. They give complete phase sums to \(b\) absolute bits, equality counts, single-label canonical interval counts, and exact conditional sampling at the associated polynomial cost per chart. If the number of sequential division layers is fixed, a second construction using variable-sized input balls costs polynomial work even when (1) for one variable division is large. The input convention is a compatible ternary lift, including \(y=N/x\) when present. On these lifts \((xy-N)/3^t=0\) identically. A quotient formed from a different physical lift can have a different value. [Finite phases and equality tests on ternary balls](modular-circuit-phases-and-equality-predicates-on-the-inverse-graph.md) and [Single-output distributions and conditional inverses](canonical-output-intervals-for-modular-arithmetic-circuits.md)

## The analytic invariant

On an input class \(x=a+3^s z\), call the series \(\sum_{i\ge0}a_i z^i\) normalized if \(a_0\in\mathbb Z_3\) and \(v_3(a_i)\ge i\) for all \(i\ge1\). Such a series converges throughout \(\mathbb Z_3\), and modulo \(3^R\) its terms of degree at least \(R\) can be discarded. Restricting to a subclass \(z=b+3^j T\) preserves normalization, as does translation by any ternary integer. Products and inverses with unit constant preserve it by coefficient convolution and the formal reciprocal recursion. On either initial unit class of depth one the inputs \(x\) and \(N/x\) are normalized. The coefficient algorithms for ordinary gates work modulo \(3^R\) in truncated power series, charging the written bits of exponents.

At each gate \(g\) with incoming normalized classes, the bound in (1) is the additional number of ternary digits sufficient to restore normalization. If incoming chart depths differ, restrict their series to the deepest chart. The uniform depth needed at \(g\) is therefore at most \(1+\Lambda_g\), where the path maximum ends at \(g\). On an output chart, inputs \(z,z'\) with \(z=z'\bmod3^{E-1}\) have equal output modulo \(3^E\), since \(z^i-z'^i\) is divisible by \(z-z'\) and every nonconstant coefficient is divisible by 3. This proves the asserted period once the two local estimates are established.

## Division by a constant power of three

Let \(F(z)=\sum_i a_i z^i\) be normalized and \(3^t\mid F(z)\) throughout the chart. All terms with \(i\ge t\) have integral coefficients after division by \(3^t\). A restriction \(z=b+3^h T\) with \(h\ge1\) normalizes their sum. The remaining finite polynomial \(F_{<t}\) still takes values divisible by \(3^t\). In its Newton expansion after division the coefficient of \(\binom zi\) is \(c_i=3^{-t}\Delta^i F_{<t}(0)\), with \(\Delta F(z)=F(z+1)-F(z)\). For \(i\ge1\),
\[
       v_3(c_i)\ \ge\ \max(0,\ i+v_3(i!)-t).
\]
The first bound follows from the actual values at \(0,\ldots,i\). For the second use \(\Delta^i z^j|_{z=0}=i!\,\left\{\begin{smallmatrix}j\\i\end{smallmatrix}\right\}\), an integer multiple of \(i!\), zero for \(j<i\), and \(3^i\mid a_j\) for \(j\ge i\). The constant is integral.

Choose \(0\le b<3^h\). Vandermonde's identity expresses \(\binom{b+3^hT}{i}\) as an integer combination of \(\binom{3^hT}{u}\) for \(0\le u\le i\). For \(u>0\),
\[
   \binom{3^hT}{u}=\frac{3^hT}{u}
                   \prod_{v=1}^{u-1}\left(\frac{3^h T}{v}-1\right).
\]
A term of degree \(j\) uses \(j\) distinct denominators in \(1,\ldots,i\). Their total valuation in excess of \((h-1)j\) is at most \(\sum_{l\ge h}\lfloor i/3^l\rfloor\), by summing \(\max(0,v_3(v)-(h-1))\) over that entire range. Thus to obtain divisibility by \(3^j\) after multiplication by \(c_i\), it suffices that \(v_3(c_i)\) cover this last sum. It vanishes for \(i<3^h\). For \(i\ge3^h\), the factorial valuation formula shows it suffices that
\[
           t\le i+\sum_{l=1}^{h-1}\lfloor i/3^l\rfloor .
\]
The right side has minimum \((3^{h+1}-3)/2\) on this range. For \(h=h_{\rm const}(t)\), the definition gives \(2t+1<3^{h+1}\), hence the inequality for integer \(t\). This proves the normalized coefficient estimate, including the effects of cancellation in the original numerator.

## Division by a denominator of bounded valuation

On a normalized input chart let \(b\) be an integer center, \(v=v_3(B(b))>0\), and let \(\mu=v_3(B'(b))\), allowing \(+\infty\). If \(\mu\le\lceil v/2\rceil\), substitute \(z=b+3^{v-\mu}w\) and scale \(B\) by \(3^{-v}\). The constant and linear coefficients are units. Every coefficient of index \(j\ge2\) has valuation at least \(j(v-\mu+1)-v\ge v+2-2\mu\ge1\). The reduction is a nonconstant affine function with a simple root. Hensel lifting that root gives a zero of \(B\) in the chart, contrary to its valuation cap. Equivalently one can solve the unit-linear term for \(w\) by iteration, gaining a digit at each step. Thus \(\mu\ge\lceil v/2\rceil+1\).

Set \(u_0=\lceil v/2\rceil-1\). On \(b+3^{u_0}w\) the constant, linear and all higher terms of \(B\) are divisible by \(3^v\), the higher ones because \(2(u_0+1)\ge v\). Integrality of \(A/B\) implies every value of \(A\) there is divisible by \(3^v\). Its constant and higher terms are too. Evaluating at \(w=1\) therefore gives \(v_3(A'(b))\ge v-u_0=\lfloor v/2\rfloor+1\).

Now take \(u=h_{\rm var}(t)\) and restrict to \(b+3^u T\). After scaling both \(A,B\) by \(3^{-v}\), their linear coefficients are divisible by 3 by these derivative estimates. The coefficient at index \(j\ge2\) has valuation at least \(j+ju-v\ge j\). Both constants are integral and that of the scaled \(B\) is a unit. Formal inversion proves normalization of the ratio. At \(v=0\) ordinary unit inversion already suffices.

## Computing the charts

For each output address of uniform depth \(1+\Lambda\), evaluate each gate on the ancestor of that address at the gate's own required depth, transporting earlier series by the corresponding affine substitution. Assign \(E\) ternary digits to the output and pass demands backward. Each dividing gate of exponent or cap \(t\) can request \(t\) additional ternary digits from its parents. All coefficient precisions are at most \(D=E+W\). This precision budget is separate from the sharper depth at which the resulting series is normalized.

Truncate a normalized parent series at its requested precision \(R\) and use integer representatives of the coefficients retaining divisibility by \(3^j\). All omitted coefficients and coefficient errors vanish modulo \(3^R\), and affine substitutions preserve that congruence coefficientwise. For a constant division the Newton differences of the retained polynomial can be computed exactly from integer lifts or by the Stirling formula. Its integer values are divisible by \(3^t\) when \(R\ge t+1\). The substitution and division may equivalently be done by exact binomial expansion on the specified chart, followed by division of the resulting integer coefficients by \(3^t\). The proof of normalization applies to the retained polynomial as well. Errors after division vanish modulo \(3^{R-t}\). For a variable division compute \(v\) from the constant at the new center, scale on the new chart by \(3^{-v}\), then invert the resulting unit series. The cap test is readable at precision \(t+1\). Temporary polynomial degrees are at most \(D\). Factorials, integer translations and power sums in the finite substitutions have polynomial bit lengths in \(D\) and the written input. These operations use no dense expansion of the original straight-line circuit.

For either a unit-congruence prescreen or several outputs take the largest relevant depth, charging the supplied circuits. On a final chart the true phase and all equality tests can be calculated by the complete polynomial-phase and root algorithms linked above. More explicitly, if a physical input period \(3^m\), \(m\ge E+\Lambda\), leaves \(n=m-s\) digits on a depth-\(s\) chart, use a uniform \(z\) with \(\max(n,E)\) digits. If digits were added, divide the unnormalized aggregate by \(3^{E-n}\), or reduce drawn inputs modulo \(3^n\). The true output is periodic in the physical input by the period theorem. If \(n>E\), unused high digits provide their ordinary lift multiplicity. Counts are deterministic, exact conditional draws have expected polynomial cost per polynomial-size component computation, and phases can be summed to absolute \(2^{-b}\) with guards polynomial in \(b,m,D\) and the written sizes. These operations use the actual counting measure on the physical period. On an adaptively refined tree stop at depth \(m\) if reached and evaluate the representative to the full working precision.

There is a cheaper construction for fixed division depth when a variable denominator's cap is large. At each division layer before doing any new divisions, the denominator circuits have normalized jets on the current input cells. Compile on each such cell every \(B=0\bmod3^j\) for \(1\le j\le t+1\) by the polynomial root tree. Refine their low-digit balls jointly by one tree, including all denominators in that layer. Nested or disjoint balls give polynomially many cells per incoming chart. Each has a fixed \(v_3(B)=v\), so the promises allow \(A,B\) both to be divided there by the **constant** \(3^v\). Apply the constant-division construction to both, using a common further subdivision for the parallel gates at that layer, and invert the resulting unit. The number of these further subdivisions is at most \(\max(1,2t_{\max}+1)\) per cell by (1). A layer with only constant divisions uses just this last subdivision. All work and chart counts per incoming cell per layer are polynomial in \(D\) and the program size. At \(k\) sequential division layers the total is bounded by \(\operatorname{poly}(D,\text{written size})^{k+1}\), with an absolute exponent inside the polynomial. Large uniform periods can consequently coexist with short lists of variable-depth cells. The global integrality and cap hypotheses are used over entire input charts.

## Sharpness and binary encoding

Write \(\partial(z)=(z-z^3)/3\) and \(T_h=(3^h-1)/2\). There is a polynomial \(A_h\in\mathbb Z[z]\) with \(\partial^h(z)=A_h(z)/3^{T_h}\). Start with \(A_0=z\) and use
\[
                  A_{h+1}=3^{2T_h} A_h-A_h^3,\qquad T_{h+1}=3T_h+1 .
\]
The numerator has a short straight-line presentation with binary powers. For any \(t\ge1\) and \(h=h_{\rm const}(t)\), \(T_h\le t\), so multiply this numerator by \(3^{t-T_h}\). A single exact division by \(3^t\) then realizes \(\partial^h\). An input of finite valuation \(j\ge h\) loses exactly \(h\) valuation digits under that map, since \(\partial(z)=z(1-z^2)/3\) whenever \(3\mid z\).

For a variable division of cap \(t\), use
\[
               R_t(z)=\frac{3^{\lfloor t/2\rfloor}z}{z^2+3^t}.
\]
The denominator valuation is \(\min(2v_3(z),t)\). In the even tie case \(1+\text{unit}^2=2\bmod3\), so the formula holds there as well. The numerator valuation is at least this minimum. Put \(z=3^{h_{\rm var}(t)}w\). When \(t\) is even the value is \(w/(w^2+1)\), and when \(t\) is odd it is \(w/(1+3w^2)\). Both preserve the valuation of every \(w\), including at zero. Consequently this gate strips exactly \(h_{\rm var}(t)\) valuation digits from any nonzero input divisible by that power.

For a prescribed path compose the chosen gates starting at \(z=x-1\). The two unit inputs \(x=1\) and \(x=1+3^\Lambda\) (for a nonempty path) give respectively zero and a unit at the end. They agree modulo \(3^\Lambda\), proving the matching lower for output precision one and for its zero predicate. For every \(E>1\) start instead with \(x=1\) and \(x=1+3^{\Lambda+E-1}\). The output difference has valuation \(E-1\), giving the same sharp period at the full precision.

The numerical working precision qualification matters even for one dividing gate. The iterated Fermat-quotient digits of \(x\bmod3^{n+1}\) give \(n\) independent ternary digits after fixing \(x=1\bmod3\). The single-modulo-three test for a Boolean formula on \(n\) binary digits is spelled out in the canonical-output note. Flatten its integer circuit by representing each intermediate as an integer numerator times \(3^{-v}\). Addition aligns the numerators at the larger exponent using a power of three. Multiplication adds exponents, and an exact division increments the exponent. The numerators remain short straight-line circuits with shared subexpressions and binary powers, and all denominator exponents have polynomially many bits in the formula size. One final promised exact division suffices to evaluate the same integer expression. Thus charging only the written bit lengths of \(t\) and a supplied valid input period \(3^{n+1}\), while allowing one enormous \(t\), already permits a \(\#\mathrm{SAT}\)-hard unweighted count. The algorithms above charge \(D\). For the arithmetic differential terminology and the relationship of iterated Fermat quotients to local analyticity, see Buium, Ralph and Simanca. [Boolean test on the Fermat-quotient digits](canonical-output-intervals-for-modular-arithmetic-circuits.md#two-independent-labels-and-exact-divisions) and [Buium, Ralph and Simanca, *Arithmetic differential operators on \(\mathbb Z_p\)*](https://arxiv.org/abs/0808.0688)
