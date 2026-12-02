# Rational-twist density for four canonical anchors

Let $`N=pq`$ for distinct primes $`p,q>3`$, and put $`n=\operatorname{bitlength}(N)`$. Fix four integer nodes $`a_i\equiv0\bmod96`$ with pairwise differences invertible modulo $`N`$. Write $`b=\max_i\operatorname{bitlength}(1+|a_i|)`$. The nodes may be drawn with public coins independent of the tags. A uniform bound on $`b`$ then gives the same result after averaging.

Sample independent uniform units $`h_i\bmod N`$ and publish $`R_i=h_i^2\bmod N`$. Use the canonical coefficient lifts and deterministic positivity multiplier of the degree-$`18`$ source. In its field $`K=\mathbb Q(\alpha)`$, put $`P_S(T)=\prod_{i\in S}(a_i-T)`$. With an absolute implied constant, the probability that any nonempty $`S\subseteq\{1,2,3,4\}`$ satisfies $`P_S(\alpha)\in\mathbb Q^\times K^{\times2}`$ obeys

$$
\eta_{\rm any}\ll (1+n+b)^{10}n^{30}/\sqrt N .
$$

Ordinary square relations are included by taking scalar $`1`$. Early factors from unit generation and node gcd tests are separate exits. For $`O(n)`$-bit nodes the prefactor is polynomial in $`n`$; the explicit dependence on $`b`$ also permits larger node-bit budgets.

## The parameter box

Let $`L(T)=\prod_i(T-a_i)`$. The fixed integer $`h_5\in[0,96N)`$ is $`0\bmod N`$, $`1-2N\bmod32`$, and $`1\bmod3`$. The canonical polynomial is

$$
H=T^{14}+h_5T^5+96\sum_{j=0}^3 z_jT^j+96Nc,\qquad 0\le z_j<N,\quad c\in\lbrace0,1,2\rbrace.
$$

Indeed the two prescribed reductions of $`f_0-N^2`$, with $`f_0=N^2+LH`$, are $`T^{18}+(1-2N)T^9\bmod32`$ and $`T^{18}+T^9\bmod3`$. Divide each by $`T^4`$. Modulo $`N`$, interpolate the residual values after subtracting $`T^{14}`$ using the four low coefficients. The constant correction chooses $`f_0(1)\equiv3\bmod9`$.

The equations $`H(a_i)=R_i^{-1}/L'(a_i)\bmod N`$ give an invertible Vandermonde map on the four free residues since $`96`$ and the differences are units. Each occurring $`z`$ determines its tags. Each tag tuple has probability $`(4/\varphi(N))^4\le(8/N)^4`$. This bounds the unconditional point mass for fixed nodes before partitioning the box.

The actual $`H`$ has nonnegative coefficients, hence $`\lVert H\rVert_1=H(1)`$. Partition by the correction and the signs $`\sigma_j\in\{-1,1\}`$ of the 19 coefficients of $`f_0`$, breaking zero ties arbitrarily. On this cell the exact formulas are

$$
U=2+\sum_{j=0}^{18}\sigma_j[T^j]f_0,\quad C=1+H(1)^2U^{28},\quad f=f_0+288NC L^2 .
$$

With $`c,\sigma`$ fixed these are integer polynomials in $`z`$ everywhere. Both $`H(1)`$ and $`U`$ are affine. At most $`3\cdot2^{19}`$ formulas cover all actual inputs.

## An arithmetic specialization for every cell formula and subset

Fix the nodes, a cell formula, and a nonempty $`S`$. Choose a sufficiently large prime $`\ell\nmid 6N\prod_{i<j}(a_i-a_j)`$. The quadratic-character sum of the squarefree $`P_S`$ has absolute value at most $`(|S|-1)\sqrt\ell`$. Thus some distinct $`x,y\bmod\ell`$, outside $`1`$ and all nodes, have opposite nonzero $`P_S`$-characters. [Weil's bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/)

Impose $`H(1)=0\bmod\ell`$, so $`C=1\bmod\ell`$ regardless of the signs, and impose $`H(v)=-N^2/L(v)-288NL(v)`$ for $`v=x,y`$. These three independent value equations leave a free scalar multiple of $`(T-1)(T-x)(T-y)`$ in the four low coefficients. This preserves all three values and varies $`f'(x)`$ and $`f'(y)`$ with nonzero slopes. Avoid at most two scalars to obtain two simple roots.

Independently impose $`f_0(1)=3\bmod9`$ by choosing $`z_0\bmod3`$ after fixing the other three residues modulo 3. Indeed $`96L(1)`$ has exact 3-adic valuation one, and $`f_0(1)\equiv0\bmod3`$ for every choice. This works for the fixed $`c`$. CRT gives an integer specialization $`z_*`$, allowed outside the actual cell. Its $`f_*(T+1)`$ is Eisenstein at 3 since $`f_*\equiv(T-1)^{18}\bmod3`$ and the bump vanishes modulo 9. Thus $`K_*=\mathbb Q[T]/(f_*)`$ is a degree-18 field.

The two simple roots give two embeddings into $`\mathbb Q_\ell`$. At each, $`P_S(\alpha_*)`$ is a unit. If $`\lambda P_S(\alpha_*)`$ were a square for $`\lambda\in\mathbb Q^\times`$, the valuation of $`\lambda`$ would be even. Removing this even power leaves the same scalar unit in both embeddings. Their opposite quadratic characters contradict squarehood. In particular $`E_*=K_*(\sqrt{P_S(\alpha_*)})`$ is a field of degree 36.

## The arithmetic generic fiber

Over $`\operatorname{Spec}\mathbb Q[z,1/\operatorname{disc}_T f]`$ the two successive algebras adjoining $`\alpha`$ with $`f(\alpha)=0`$, then $`w^2=P_S(\alpha)`$, are finite étale. The norm of $`P_S(\alpha)`$ is $`N^{2|S|}`$ throughout. This base contains $`z_*`$. Every connected component of a finite étale cover surjects onto the connected base. The degree-36 field fiber thus makes the cover connected, and normality makes its generic algebra a field $`E`$. Put $`F=\mathbb Q(z)`$, $`K=F(\alpha)`$. The involution $`\iota(w)=-w`$ has fixed field $`K`$.

Any quadratic intermediate $`D/F`$ in $`E`$ outside $`K`$ would be preserved by $`\iota`$, acting nontrivially. Extend $`D`$ as a finite étale subcover over this base via the finite étale Galois closure and subgroup correspondence. Its specialization $`D_*\subset E_*`$ is a field, since a split quadratic algebra cannot embed in $`E_*`$. The nontrivial deck transformation swaps the two geometric points of each quadratic fiber, so $`D_*`$ lies outside $`K_*`$. A nonzero trace-zero $`\xi\in D_*`$ would have rational square and satisfy $`\iota(\xi)=-\xi`$. The anti-invariant line $`K_* w`$ therefore yields a rational twist, contrary to the two simple branches. This excludes the intermediate field over the arithmetic function field $`F`$.

## A separating transversal resolvent

In a splitting field the 36 sheets $`(\alpha_i,\pm w_i)`$ are paired above the 18 roots. A transversal $`J`$ selects one from each pair. There are $`2^{17}`$ unordered partitions $`\{J,J^c\}`$. The generic Galois action is transitive on sheets. If it preserved such a partition, the stabilizer of a half would have index two and contain a sheet stabilizer. Its fixed field would lie in $`E`$. The stabilizer of $`\alpha_i`$ can interchange the two sheets over it, since $`[E:K]=2`$. This interchange exchanges the two halves, placing the quadratic field outside $`K`$. The preceding exclusion thus rules out every invariant partition.

For sign vectors $`\epsilon\in\{\pm1\}^{18}/\{\pm1\}`$, fix one initial lift $`w_i`$ over each $`\alpha_i`$ and put

$$
V_\epsilon(X)=\sum_{j=0}^{17}X^j\sum_{i=1}^{18}\epsilon_i w_i\alpha_i^j .
$$

If two such polynomials agree up to a global sign, the Vandermonde matrix of the distinct $`\alpha_i`$'s, and $`w_i\ne0`$, force their sign vectors to agree up to that sign. Hence the squares of these polynomials are distinct. Each pair excludes at most 34 integer evaluations. Choose $`0\le v\le34\binom{2^{17}}2`$ at which all the $`\theta_\epsilon=V_\epsilon(v)^2`$ are distinct generically. These values label the unordered partitions equivariantly.

The resolvent $`\prod_\epsilon(Y-\theta_\epsilon)`$ is invariant under independent sign changes and permutations of the pairs. As a universal polynomial it therefore uses only the squares $`w_i^2=P_S(\alpha_i)`$, then symmetric polynomials in the $`\alpha_i`$. It lies in $`\mathbb Z[z,Y]`$, and its formula specializes directly. Its discriminant is nonzero. Every generic orbit factor has $`Y`$-degree at least two, is irreducible over $`F`$, and is monic with coefficients in $`\mathbb Z[z]`$ by integrality and normality.

At a specialized admission $`P_S(\alpha)=\lambda b_K^2`$, $`\lambda\in\mathbb Q^\times`$, choose $`\sqrt\lambda`$. The choices $`w_i=\sqrt\lambda\,b_K(\alpha_i)`$ determine a transversal preserved or exchanged with its complement by Galois. Its resolvent value is rational. This includes the case where the specialized square-root algebra splits over $`K`$. Away from the two discriminant zero sets, that rational value is a root of one of the specialized generic orbit factors. Each remains monic of its original $`Y`$-degree, so the factor is reducible.

All degrees and the number of orbit factors are absolutely bounded. To control heights, on $`|z_j|\le R`$, $`R\ge1`$, the coefficients of the cell polynomial $`f`$ are bounded by $`\exp(O(1+n+b))(1+R)^{O(1)}`$ from its explicit formula. The monic root bound gives bounds of the same form for $`\alpha_i,w_i,\theta_\epsilon`$ and each coefficient of each orbit product, since every product has fixed length. Cauchy's coefficient estimate at $`R=1`$ gives logarithmic coefficient heights $`O(1+n+b)`$. Letting $`R`$ grow in the same estimate bounds the total degrees by the absolute exponent of $`1+R`$. The nonzero discriminants of $`f`$ and the resolvent likewise have absolutely bounded degrees.

## Effective count

Theorem 1.10 of *Improvements on dimension growth results and effective Hilbert's irreducibility theorem* bounds the number of integer points in $`[-B,B]^4`$ where an irreducible $`G\in\mathbb Z[z,Y]`$ over $`\mathbb Q`$, of total degree $`D`$ and positive $`Y`$-degree, becomes reducible in $`\mathbb Q[Y]`$. With four parameters and one output variable its bound is

$$
\ll_{1,4}2^{148(D+1)}(1+\log\lVert G\rVert)^{10}
B^{7/2}(\log B)^{30},\qquad B\ge2 .
$$

Here $`\lVert G\rVert`$ is the projective coefficient height. Each orbit factor meets the arithmetic irreducibility requirement by monicity and Gauss's lemma. [Theorem 1.10](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/improvements-on-dimension-growth-results-and-effective-hilberts-irreducibility-theorem/A7BCAEBF00B8B165D6DDB3FFB9B40B97)

Take $`B=N`$. The excluded discriminant zeros contribute $`O(N^3)`$ box points by the polynomial grid zero bound. Sum over the constant number of orbit factors, cell formulas, and 15 subsets, then multiply by the original point-mass bound $`(8/N)^4`$. This proves the theorem for the actual deterministic $`C`$; no distributional hypothesis inside a sign cell is required.

## A finite example at the deterministic multiplier

Take $`N=323=17\cdot19`$. The identity $`3229=27^2+50^2\equiv-1\bmod323`$ supplies the four-node construction. At $`k=1`$ it gives $`x=(1,1,-23,77)`$, ratios $`(0,1,269,122)`$, scale $`128`$, and lifted nodes $`(0,20544,6912,25728)`$. Private units $`(1,2,3,4)`$ give public tags $`(1,4,9,16)`$. The canonical values are

$$
H=T^{14}+13243T^5+22560T^3+13152T^2+5952T+4608,\qquad
U=217444782488471111 .
$$

The actual $`C=1+H(1)^2U^{28}`$ is $`33\bmod47`$. The roots $`26,29\bmod47`$ of $`f`$ have respective derivatives $`23,26\bmod47`$. The corresponding $`L`$-values are $`16`$ and $`10`$, of opposite quadratic character. This example certifies rejection of the full fourfold rational twist on these particular inputs. The bound for all subsets and all admissible fixed nodes follows from the counting proof above.

This is a coefficient and field example; its primes 17 and 19 do not survive preprocessing through 19. The proof above is an ordinary mathematical proof, with no new Lean formalization claim.
