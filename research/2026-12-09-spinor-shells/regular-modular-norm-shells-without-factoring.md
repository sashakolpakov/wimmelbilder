# Exact uniform sampling of regular modular norm shells

Supply an odd integer \(d>1\), a symmetric \(r\times r\) matrix \(G\) of unit determinant over \(R=\mathbb Z/d\), and **any** \(t\in R\). For \(r\ge3\) one can sample uniformly from the entire finite set
\[
                 S_G(t;d)=\{x\in R^r:x^tGx=t\}
\]
in expected bit work polynomial in \(r,\log d\), without supplying the factors of \(d\). The same holds if the sample must be primitive, meaning its coordinates generate \(R\). An exact sampler for all full shells in rank two would instead give an algorithm for factoring arbitrary odd integers, already for the split form at target zero.

## Acquiring the primitive orbit

Write \(Q(x)=x^tGx\) and \(B(v,w)=v^tGw\). Work over any divisor \(D>1\) of \(d\), including \(D=d\). Diagonalize by splitting off unit-norm vectors, retaining the invertible basis change, as in the regular orthogonal sampler. Write \(a,b,c\) for the first three unit coefficients. Choose \(z\) uniformly modulo \(D\) until \(t-cz^2\) is a unit. At each \(p\mid D\) this excludes at most two residues, so the acceptance is at least \(\prod_{p\mid D}(1-2/p)\ge1/(2\omega(D)+1)\); the \(i\)-th distinct odd prime is at least \(2i+1\). The Adleman–Estes–McCurley unit norm-congruence theorem supplies a verified solution of
\[
                 x^2+(b/a)y^2=(t-cz^2)/a\bmod D
\]
in expected polynomial bit work. Its two parameters are units. In the diagonal basis, \(v=(x,y,z,0,\ldots,0)\) has norm \(t\) and is primitive, since \(a x^2+b y^2\) is nonzero modulo every \(p\mid D\). Return \(Tv\) in the written basis for an independent Haar-uniform \(T\in\mathrm{SO}(G,\mathbb Z/D)\). [Adleman–Estes–McCurley, unit norm congruences](https://doi.org/10.1090/S0025-5718-1987-0866095-8) · [Regular special orthogonal sampling](special-orthogonal-sampling-modulo-unfactored-integers.md)

Here is transitivity on primitive vectors, including at target zero. It is enough to work over each odd prime power \(p^e\parallel D\) by CRT. If \(v,w\) have the same unit norm, \(Q(v-w)+Q(v+w)=4Q(v)\) is a unit. Reflection in \(v-w\), or consecutive reflections in \(v+w\) and \(w\), takes \(v\) to \(w\) using unit-norm reflecting vectors. If needed, a reflection in a unit vector of \(w^\perp\) corrects the determinant.

When \(p\mid t\), start with a primitive \(v\). Modulo \(p\) it is a nonzero isotropic vector. Choose \(f_0\) with \(B(v,f_0)=1\) there and replace \(f_0\) by \(f_0-Q(f_0)v/2\). This solves \(B(v,f_0)=1,\ Q(f_0)=0\bmod p\). These two equations in \(f\) lift to the full prime power: the derivative rows \(B(v,\cdot),2B(f_0,\cdot)\) are independent modulo \(p\), since \(v\) and \(f_0\) span a hyperbolic plane there. At every next digit the two linear corrections are thus solvable. For a resulting \(f\), the pair \(v-(t/2)f,f\) is an exact hyperbolic pair. Make the same construction for \(w\). The complements are regular of rank \(r-2\) with the same determinant squareclass, since both planes have determinant \(-1\).

Over an odd local ring, two regular forms of equal rank and equal unit determinant squareclass are isometric. To verify this statement, diagonalize each by unit pivots; whenever the residual rank is at least two, its first two diagonal coefficients represent 1 by the same binary unit norm-congruence theorem. Split off that unit line, leaving in the end \(\langle1,\ldots,1,b_0\rangle\). The last two coefficients for the two forms differ by a unit square and can be matched by rescaling. This also handles rank one directly. Matching the hyperbolic bases and the complements thus takes \(v\) to \(w\). If this local matching has determinant \(-1\), compose with a reflection in a unit vector of the target complement, which has positive rank and is orthogonal to \(w\). The resulting transporter has determinant one. Global transitivity follows, so the Haar draw gives the exact uniform primitive law conditional on any initial seed. These local arguments prove the orbit assertion; the sampling step itself works at the unfactored modulus.

## Counting and drawing the imprimitive strata

Fix \(p^e\parallel d\). For \(u\in\mathbb F_p\) let \(C_p^*(u)\) count the **nonzero** vectors in \(\mathbb F_p^r\) of norm \(u\). For explicit computation, put \(s=\lfloor r/2\rfloor,\ \eta=\bigl(\frac{(-1)^s\det G}{p}\bigr)\), and let \(\chi\) be the Legendre symbol. The finite-field counts are
\[
\begin{array}{c|cc}
 & C_p^*(0) & C_p^*(u),\quad u\ne0\\ \hline
r=2s & p^{r-1}+(p-1)\eta p^{s-1}-1 & p^{r-1}-\eta p^{s-1}\\
r=2s+1 & p^{r-1}-1 & p^{r-1}+\eta\chi(u)p^s .
\end{array}
\]
These follow by diagonalizing the form and applying quadratic Gauss sums, with one subtracted at zero for the zero vector. In ranks \(r\ge3\) both columns lie between \(p^{r-1}/2\) and \(2p^{r-1}\). In particular the zero-target shell has primitive points at every odd prime. [Finite-field counts in the regular orthogonal sampler](special-orthogonal-sampling-modulo-unfactored-integers.md)

Partition local vectors by their coordinate content. For \(0\le 2j<e\), the exact content \(p^j\) occurs only if \(p^{2j}\mid t\) locally. Its mass is
\[
        W_j=p^{rj+(r-1)(e-2j-1)} C_p^*((t/p^{2j})\bmod p).       \tag{1}
\]
For an inadmissible stratum set \(W_j=0\). Indeed, \(x=p^j y\) requires a primitive solution for \(y\bmod p^{e-2j}\), with \(j\) additional free digits per coordinate up to modulus \(p^{e-j}\). Each primitive residue solution modulo \(p\) has exactly \(p^{(r-1)(e-2j-1)}\) lifts to the equation: its derivative \(2G y\) has a unit coordinate, so \(r-1\) digits at every step are free and the last is determined. There is one final stratum with all coordinates divisible by \(p^{\lceil e/2\rceil}\). It has mass \(W_\infty=p^{r\lfloor e/2\rfloor}\) if \(t=0\bmod p^e\), and zero otherwise.

Let \(q_p\) be the local probability of being imprimitive on the full uniform shell. The primitive mass \(W_0\) is at least \(p^{(r-1)e}/2\). Thus \(W_j/W_0\le4p^{-(r-2)j}\) for \(j\ge1\). The terminal term fits the same majorant at \(j=\lceil e/2\rceil\): its ratio is at most \(2p^{-(r-2)j}\) for even \(e\) and \(2p^{-(r-2)j-1}\) for odd \(e\). Summing gives
\[
       \frac{q_p}{1-q_p}\le\sum_{j\ge1}4p^{-(r-2)j}\le\frac4{p-1},
       \qquad q_p\le\frac4{p+3}\le\pi_p=1-(1-1/p)^4 .             \tag{2}
\]
The last inequality is equivalent to \((1-1/p)^3(1+3/p)\le1\), which follows by the binomial inequality for \((1-1/p)^{-3}\).

## Combining the local laws without a factor list

Draw four independent uniform residues \(U_i\bmod d\). Propose each \(p\mid d\) dividing at least one ticket. These indicators are independent across the primes and have probabilities \(\pi_p\). To identify all proposals, sieve through \(\max(16,L^2)\), where \(L=\operatorname{bitlen}(d)\), test the ticket divisibilities for the small primes of \(d\), and remove their full powers from a working modulus. For the remaining \(d_{\rm rough}\), factor each \(g_i=\gcd(U_i,d_{\rm rough})\) by trial division up to the square root of the current residual integer. This charge includes rare tickets divisible by a large factor: \(\Pr(p^j\mid g_i)=p^{-j}\) for \(j\le v_p(d_{\rm rough})\), independently across primes. Consequently
\[
 \mathbb E\sqrt{g_i}
 \le\prod_{p\mid d_{\rm rough}}\left(1+\frac1{\sqrt p-1}\right)
 \le\exp(2\omega(d)/L)\le\exp(2).
\]
The trial division work is at most \((1+\sqrt{g_i})\operatorname{poly}(L)\) per ticket. [Uniform residue tickets and the rough-gcd bound](unfactored-cyclic-lattice-neighbors.md)

For each proposed prime obtain \(p^e\parallel d\) by division, compute \(q_p\) from the masses, and retain that prime independently with exact rational probability \(q_p/\pi_p\). Inequality (2) proves validity. The retained indicators have precisely the independent probabilities \(q_p\) required by CRT. Remove the retained full prime powers from \(d\). On the cofactor, if greater than one, make a single uniform primitive draw by the first section, with \(G,t\) reduced to that cofactor.

At each retained \(p^e\), choose among the positive masses \(W_j\) for \(j\ge1\) and \(W_\infty\), proportionally to their integer weights. The terminal draw is a uniform vector divisible by \(p^{\lceil e/2\rceil}\). For a finite \(j\), draw a primitive vector \(y\bmod p\) of norm \(t/p^{2j}\) as follows. Use unit-diagonal coordinates and propose its first \(r-1\) entries uniformly. Solve the square equation for its last entry, omitting the full zero vector. Accept with probability half the number of admissible roots and choose one of them uniformly upon acceptance. Each admissible vector has identical one-attempt probability, and acceptance is \(C_p^*/(2p^{r-1})\ge1/4\). Square roots at the known odd prime can be obtained by expected-polynomial prime-field arithmetic. Lift the solution uniformly by the derivative rule in (1), append its free \(j\) digits per coordinate, and return \(p^j y\bmod p^e\). Combine with the cofactor draw by CRT.

Conditional on the indicator pattern, these are independent uniform draws on the prescribed local subsets. Mixing over that pattern gives the uniform law on the whole shell. At most \(L\) primes are proposed, each has \(e\le L\), and the integer stratum counts have \(O(rL+1)\) bits. Cumulative integer weights and binary rejection implement all finite choices and rational coins. The local lift and basis computations, sieve, CRT and the expected ticket and primitive-orbit work are polynomial in the written size. This includes the cases where no prime is retained, every prime is retained, or the target vanishes at only part of the modulus.

## The rank-two boundary

Over an odd modulus the binary form \(Q(x,y)=xy\) is regular, with Gram off-diagonal entries \(1/2\). On its full zero shell at \(p^e\), fixing the truncated valuation \(j=v_p(x)<e\) gives \((1-1/p)p^{e-j}\) choices of \(x\) and \(p^j\) choices of \(y\). The final \(x=0\) gives \(p^e\) choices of \(y\). Thus
\[
 \Pr(x\text{ unit at }p)=\frac{1-1/p}{1+e(1-1/p)}\le\tfrac12,\qquad
 \Pr(x=0\bmod p^e)=\frac1{1+e(1-1/p)}\le\tfrac35 .
\]
If \(d\) has at least two distinct primes, CRT independence bounds the probabilities of \(\gcd(x,d)=1\) and \(d\) by \(1/4\) and \(9/25\), respectively. A full uniform draw therefore gives a proper factor with probability at least \(39/100>1/3\). Independent calls, primality and perfect-power tests, and recursion turn a uniform binary zero-shell sampler on all odd moduli into a factorization algorithm with polynomial overhead. The primitive transitivity and imprimitive-stratum sampler above apply in rank at least three.
