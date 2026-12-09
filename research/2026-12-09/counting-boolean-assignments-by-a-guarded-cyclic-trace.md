# Counting Boolean assignments by a guarded cyclic trace

Given a formula with \(s\ge2\) Boolean variables and \(C\) clauses of three literals each, one can construct a sparse Laurent polynomial \(D\) with real dyadic coefficients. It satisfies \(D(z)=D(z^{-1})\) and \(D(z)\ge1\) on the whole unit circle. With \(M=9^s\) and \(e_M(t)=\exp(2\pi i t/M)\), either sum
\[
       \sum_{t=0}^{M-1}D(e_M(t))^{-1},\qquad
       \sum_{\substack{0\le t<M\\3\nmid t}}D(e_M(t))^{-1}
\]
determines the number of satisfying assignments from an absolute approximation of error \(1/4\). The expanded coefficient list, its binary exponents, and the construction time have polynomial size in the formula length. Thus a general trace algorithm priced polynomially in these sparse input sizes and the requested bits would count satisfying assignments in polynomial time. The unit sum is already an operand-phase trace \(x\mapsto e_M(x)\) on a ternary modular inverse graph.

Plaisted established earlier complexity results for sparse polynomials with unit-circle roots. The construction below uses an everywhere positive denominator and a fixed prime-power grid. The [cyclic-grid trace algorithm](rational-traces-on-cyclic-phase-grids.md) charges the numerical Laurent degree. [Plaisted, *New NP-hard and NP-complete polynomial and integer divisibility problems*](https://doi.org/10.1016/0304-3975%2884%2990130-0)

## Reading a digit to guarded accuracy

Write \(t=\sum_{i=0}^{s-1} d_i9^i\). Encode false and true by digits \(2,7\), respectively. Every legal digit string is a unit modulo \(M\). At digit \(i\) the angle \(y_i=\{t/9^{i+1}\}\) has the form \((d_i+u)/9\). If all lower digits are legal then \(0\le u\le\sum_{j\ge1}7/9^j=7/8\). This applies also to the first illegal digit. The nine arcs \(I_d=[d/9,(d+7/8)/9]\) on the circle have gaps \(1/72\), including at the seam.

For \(d=2,7\) construct a real trigonometric polynomial \(L_d\) taking values in \([0,1]\) everywhere, at least \(1-\epsilon\) on \(I_d\), and at most \(\epsilon\) on the other eight arcs. Here \(\epsilon\) is a supplied dyadic in \((0,1/10]\). A fixed seed at \(c_d=(d+7/16)/9\) is
\[
  p_d(y)=\tfrac12+\tfrac18[\cos(2\pi(y-c_d))-\cos(\pi/9)] .
\]
The circular distance to \(c_d\) on \(I_d\) is at most \(7/144\). On the other arcs it is at least \(9/144\). The threshold cosine is taken at distance \(8/144\). The two cosine differences have magnitude at least \(2\sin(15\pi/144)\sin(\pi/144)\ge5/864\) at the two nearest endpoints, using \(\sin v\ge2v/\pi\) on \([0,\pi/2]\). The exact seed lies in \([1/4,3/4]\). Round its constant, sine and cosine coefficients to fixed dyadics with total error at most \(2^{-16}\). The resulting seed stays in \([0,1]\) everywhere and is on the required side of \(1/2\) by at least \(2^{-11}\) on each test arc. These fixed coefficients can be computed once by ordinary convergent trigonometric series.

Apply the binomial majority polynomial of odd order \(T\) to the rounded seed. For a seed value \(p\le1/2-\eta\), its upper majority tail is at most \((2\sqrt{p(1-p)})^T\le\exp(-2\eta^2 T)\). Indeed each upper-half summand is at most \(\binom{T}{j}[p(1-p)]^{T/2}\). The complementary bound follows by symmetry. Thus \(T=O(1+\log(1/\epsilon))\) suffices with the fixed margin \(\eta=2^{-11}\). Expansion as a Laurent polynomial in \(e^{2\pi i y}\) uses at most \(2T+1\) coefficients of polynomial bit height, with conjugate symmetry ensuring reality.

## A positive penalty for each failed test

Let \(B=s+C\), take \(\delta=2^{-\lceil\log_2 M\rceil-8}\), and choose a power of two \(\epsilon\) within a factor of two below \(\delta/[64(B+1)]\). At digit \(i\) evaluate each selector at \(z^{9^{s-i-1}}\), where \(z=e_M(t)\). Write \(L_{d,i}(z)\) for this Laurent polynomial. Set
\[
 P(z)=\sum_{i=0}^{s-1}(1-L_{2,i}(z)-L_{7,i}(z))^2
       +\sum_{\text{clauses }c}
           \left(\prod_{\ell\in c}L_{d(\ell),i(\ell)}(z)\right)^2 .
\]
Here \(i(\ell)\) is the variable of the literal and \(d(\ell)\) encodes the assignment that makes the literal false. On the whole circle \(0\le P\le B\). For a satisfying string every digit penalty is at most \(\epsilon^2\), and each clause has at least one false-literal selector at most \(\epsilon\). Hence \(P\le B\epsilon^2\) there. At the first illegal digit both selectors are at most \(\epsilon\), giving a penalty at least \((1-2\epsilon)^2\). A legal string failing a clause has clause penalty at least \((1-\epsilon)^6\). Every nonsatisfying grid site therefore has \(P\ge1/4\).

Let \(V\) denote the satisfying sites. The sets \(V\) and \(-V\bmod M\) are disjoint. For a legal \(t\) its lowest digit is nonzero, so the second digit of \(M-t\) is \(8-d_1\), either 1 or 6. Take
\[
                  D(z)=1+P(z)P(z^{-1})/\delta .
\]
Both factors are nonnegative on the circle, and reflection symmetry gives real symmetric Laurent coefficients. On \(V\cup(-V)\) we have \(P(z)P(z^{-1})\le B^2\epsilon^2\), hence \(0\le1-D(z)^{-1}\le B^2\epsilon^2/\delta\). Elsewhere the reciprocal is at most \(16\delta\). On either the full grid or the unit grid the absolute error from \(2|V|\) is at most
\[
           M B^2\epsilon^2/\delta+16M\delta < 1/8 .
\]
This leaves room for the stated evaluation error before dividing by two and rounding.

Each dilated selector has \(O(T)\) terms and index bit length \(O(s+\log(T+1))\). A squared three-literal product expands into at most \((2T+1)^6\) terms before collecting equal indices. Reflection and one final multiplication at most square the polynomial list size. Fixed dyadic seeds, binomial coefficients with \(O(T)\) bits, and a bounded number of products per summand give polynomial ordinary coefficient heights throughout. This proves the reduction for an explicit coefficient list. The number of distinct exponents grows with the formula. Fixed-degree bivariate kernels used for divisor traces require a separate analysis.
