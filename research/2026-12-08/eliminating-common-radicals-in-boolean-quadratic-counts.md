# Exact quotient counts for a vector of Boolean quadratics

Let \(f:V\to E\) be a written vector of multilinear quadratic polynomials over \(\mathbb F_2\), with \(V=\mathbb F_2^n\) and \(E=\mathbb F_2^m\). The query is to count or find inputs with \(f(x)\) in a supplied affine target \(T\subseteq E\). One computation on the coefficients can reduce the input dimension and the number of output directions across all such queries, with an exact lifting multiplicity.

Write \(q(x)=f(x)+f(0)\) and \(B(x,y)=q(x+y)+q(x)+q(y)\). The vector-valued polar form \(B\) is bilinear. Its common radical \(R\) consists of the \(r\) with \(B(r,V)=0\). For \(r\in R\), translating any input by \(r\) changes its output by the constant \(q(r)\); the restriction of \(q\) to \(R\) is linear. Put \(H=q(R)\). On the input class \(x+R\), every value in \(f(x)+H\) occurs exactly \(|R|/|H|\) times. Solving linear equations on the coefficient data finds both subspaces.

## Iterate without branching

Passing to \(V/R\to E/H\) can expose more directions. In original coordinates, start at \(R_0=0,\ H_0=0\), and iterate

\[
 R_{j+1}=\{r\in V:B(r,V)\subseteq H_j\},\qquad
 H_{j+1}= H_j+\operatorname{span}\{q(r):r\in R_{j+1}\}.
\]

The subspaces grow monotonically. To find \(R_{j+1}\), impose \(B(r,e_i)=0\bmod H_j\) on a basis of \(V\). On \(R_{j+1}\) the function \(q\bmod H_j\) is linear and kills \(R_j\), so evaluating on a computed basis suffices for the second update. Stop when both spaces stabilize. In particular, retain a newly enlarged \(R_{j+1}\) even if the output space did not grow. There are at most \(n+m\) strict updates, all requiring polynomial bit work in the written dimensions and coefficient size. Write \(R_*,H_*\) for this terminal pair.

Inductively \(f_j(x+R_j)=f(x)+H_j\) is well-defined. The radical in this quotient is \(R_{j+1}/R_j\), and the image of its constant output shifts is \(H_{j+1}/H_j\). Within a class modulo \(R_{j+1}\), the classes modulo \(R_j\) therefore attain each accessible output class modulo \(H_j\) equally often. Multiplying the successive multiplicities proves that **every terminal input class maps evenly onto \(f(x)+H_*\)**, with multiplicity \(|R_*|/|H_*|\) per individual output value. The restriction of \(q\) to \(R_*\) can be nonlinear; the proof uses linearity in the successive quotients. The iteration from zero is intrinsic under changes of linear coordinates. Selecting an arbitrary larger fixed point of the update equations need not preserve fibers.

## Counts, witnesses and what must be measured

An empty target has count zero. Otherwise let \(T=t+U\), where \(U\) is its direction space, and let \(\pi:E\to E/H_*\). For each terminal input class whose output lies in \(\pi(T)\), the intersection of its output class with \(T\) has size \(|U\cap H_*|\). Hence

\[
 \#\{x:f(x)\in T\}
 =2^{\dim R_*-\dim H_*+\dim(U\cap H_*)}
       \#\{\bar x:f_*(\bar x)\in \pi(T)\}.
\]

This also gives an observable constraint on any claimed reduction. Let \(h_T=\dim H_*-\dim(H_*\cap U)\), the number of target conditions removed by the output quotient. The known multiplier is \(2^{\dim R_*-h_T}\). If the target has \(s>0\) original solutions, then \(\dim R_*-h_T\le v_2(s)\). A small fiber limits the excess of eliminated input directions over eliminated target conditions. For example, an invertible linear \(f\) has singleton point fibers and still eliminates its entire domain and codomain together.

For a witness, take a representative \(x\) of a successful terminal class and solve for \(y\in T\cap(f(x)+H_*)\). In reverse stage order choose \(r\in R_j\) with \(q(r)=y+f(x)\bmod H_{j-1}\), a consistent linear solve in that quotient. Replace \(x\) by \(x+r\). Since \(B(r,x)\in H_{j-1}\), the discrepancy drops into \(H_{j-1}\). At the last step \(f(x)=y\).

Quotient coordinate charts and the terminal written quadratics follow by ordinary basis changes. With \(n'=n-\dim R_*\) and \(c=\operatorname{codim}_{E/H_*}\pi(T)\), a direct upper for one query is \(2^{\min(n',c)}\operatorname{poly}(n,m,\text{input bits})\). One may enumerate the terminal inputs, or expand the \(c\) affine output conditions into \(2^c\) ordinary quadratic Gauss sums. Fixing terminal input bits for witness recovery only adds polynomially many such queries. For queries on named original address readouts, include those readouts among \(f\)'s coordinates before computing the flag. Their prescribed bits can then be imposed in \(T\). Their inclusion can change the savings. [Quadratic Gauss-sum cost](counting-written-boolean-quadratics-by-rank-and-fixed-variables.md)

## Two boundaries of the result

- For \(k\) outputs in variables \(a,b,u_1,\ldots,u_k,v_2,\ldots,v_k\), take \(f_1=u_1+ab\) and \(f_i=u_i+u_{i-1}v_i\) for \(i\ge2\). All \(k\) quadratic parts are independent; no nonzero equation-row combination is affine. The first radical contains \(u_k\)'s coordinate direction alone and removes the final output. Each successive quotient removes the next output, also accounting for the newly unused \(v\) coordinate. Finally \(a,b\) contribute four free choices. Every output has exactly \(2^{k+1}\) preimages. Independently, choose \(a,b,v_2,\ldots,v_k\) freely and solve for the \(u_i\) in order. The quotient detects the reduction from the written coefficients, including after invertible linear relabelings.
- For odd \(d\ge3\), \(x\mapsto x^3\) on \(\mathbb F_{2^d}\) is a quadratic map on the underlying binary vector space because squaring is binary-linear. It is a permutation since \(3\) is coprime to \(2^d-1\). Every output has one preimage, yet the common radical is zero: \(B(r,x)=rx(r+x)\) is nonzero for \(r\ne0\) and \(x\notin\{0,r\}\). The method therefore certifies some balanced fibers while leaving other exact symmetries undetected.

The sibling grade atlas instead branches on cosets of the radical of a scalar combination of equations. The bounded-degree saturation note computes a space of polynomial consequences. The quotient here uses common constant output shifts of the entire written vector and accounts for the number of lifts at every stage. [Grade atlas](../morerumor/QUADRATIC_GRADE_ATLAS.md) · [Incremental saturation](wimmelbilder/notes/incremental-quadratic-saturation.md)
