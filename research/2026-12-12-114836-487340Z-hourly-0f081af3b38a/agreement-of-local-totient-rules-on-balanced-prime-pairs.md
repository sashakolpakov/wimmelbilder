# Agreement of local totient rules on balanced prime pairs

Alexander Kolpakov — Thanksgiving 2026

Let \(p,q\) be independent uniform primes in two disjoint fixed dilates of \([1,2]\), or more generally in disjoint intervals of lengths comparable to \(X\) inside \([cX,CX]\), where \(0<c<C\) are fixed. Write \(n=pq,\ L=\log X\), and \(Q=L^{1/4}(\log L)^{3/4}\). All logarithms are natural except in the finite experiment. The question is how accurately small auxiliary fields can predict \(\phi(n)\) modulo their characteristics. A prediction made separately in each field can look as if it uses every bit of \(n\), for example when \(n\) occurs as the scalar in elliptic-curve multiplication.

## Local observations and a population bound

Fix a set \(\mathcal P\) of odd primes at most \(Y\). Fix \(K\) collections of rules before drawing the two primes. For each collection and each \(\ell\in\mathcal P\), a terminating rule reads residues of \(n\) successively, choosing the next modulus using its earlier answers. At its leaf it supplies a real or complex subspace \(V_\ell\) of score vectors indexed by \(\mathbb F_\ell\), of dimension at most \(r\). Include the observation \(n\bmod\ell\) throughout. The least common multiple of the moduli along any possible transcript for this *one* rule is at most \(e^H\), where \(H\ge\log(2Y)\). This bound concerns one characteristic at a time. There is no constraint on the lcm across the full collection. External random choices independent of the input may be fixed first.

After these computations allow the full input to select one of the \(K\) collections and any vectors \(w_\ell\in V_\ell\) independently. For a nonzero family set
\[
 \Gamma=\frac{\left|\sum_\ell w_\ell(\phi(n)\bmod\ell)\right|^2}
                   {\sum_\ell\|w_\ell\|_2^2/\log\ell}.
\]
If every vector is zero, set \(\Gamma=0\). The norm is the unnormalized Euclidean norm over all \(\ell\) residues. For lists \(S_\ell\), one may take \(w_\ell=\log(\ell)\mathbf1_{S_\ell}\). Then \(\Gamma=G^2/B\), where \(G\) sums \(\log\ell\) over hits and \(B=\sum |S_\ell|\log\ell\). A published sufficient lattice-interpolation criterion is \(B\ge\log(2n)\) and \(\Gamma>16\log(2n)\). Conversion from base two gives exactly these constants. [Cyclic quadrics and the list-agreement criterion](https://github.com/sashakolpakov/wimmelbilder/blob/657b928af6ca2f03050f9c236c7d0a664517da4f/research/2026-12-12-113440-342242Z-hourly-0ab22f720c4e/cyclic-quadrics-and-auxiliary-prime-count-residues.md)

**Theorem.** Let \(s_{\mathcal P}=\sum_{\ell\in\mathcal P}(\log\ell)/(\ell-1)\) and \(b_Y=\log(2Y)\). For \(X\) sufficiently large, \(z>0\), and any positive integer \(t\) with \(tH\le L/2\),
\[
 \Pr\big[\sup\Gamma\ge z\big]\ \le\
 C_1 K L^2\exp\!\left(C_2 r\,s_{\mathcal P}/b_Y\right)
 t!\,(b_Y/z)^t.                                                    \tag{1}
\]
Constants can depend on the two interval bounds. Here the supremum includes both the choice of collection and all subsequent score coefficients, even coefficients chosen using the actual factors.

In particular take \(H=O(Q)\), \(\log K=O(Q)\), and \(z=c_0L\) for any fixed \(c_0>0\). The probability in (1) is at most \(\exp[-\Omega(L/H)]\) whenever \(r=o(L/H)\). For a single dyadic band \(Y/2<\ell\le Y\), the larger range \(r=o(Lb_Y/H)\) suffices. Taking dimension one covers a list of any size if the observed transcript determines the list. Large lists pay their actual size in \(B\).

### Proof

For a leaf space let \(\Pi_\ell\) be its orthogonal projector and \(h_\ell(a)=\|\Pi_\ell e_a\|_2^2\). Then \(0\le h_\ell(a)\le1\) and \(\sum_a h_\ell(a)\le r\). Apply Cauchy–Schwarz in the direct sum of spaces to bound \(\Gamma\), for each collection, by
\[
 V=\sum_{\ell\in\mathcal P}\log(\ell)\,h_\ell(\phi(n)\bmod\ell).
\]
The estimate is uniform over the fitted vectors. In fact equality is possible by aligning each vector with the corresponding projected coordinate vector, with the factor \(\log\ell\).

Expand \(V^t\) as a sum over ordered tuples of characteristics, retaining repetitions. For one tuple, run the rules at its distinct characteristics. A joint transcript of exact residue answers fixes one product class \(a\bmod M\), where \(M\) is its lcm and \(M\le e^{tH}\le\sqrt X\). Inconsistent answers give no classes. Every prime from either input interval is coprime to every such \(M\) for large \(X\). On a fixed leaf the factors in this moment monomial are nonnegative functions of the pair of classes \(p,q\bmod M\).

Compare with two independent random units whose reductions are uniform at every modulus. This comparison may be made on a single finite modulus by taking the lcm of all moduli in the finite trees for this tuple. No algorithm constructs that modulus. On each leaf, one given pair of unit classes mod \(M\) has comparison probability \(1/\varphi(M)^2\). Its true probability is at most \(C_1L^2/\varphi(M)^2\). Indeed, each class has at most \(1+CX/M\) integers in either interval, whereas the prime populations are \(\gg X/L\). This only uses the ordinary prime number theorem. Sum over pairs with the specified product and then over the disjoint transcript leaves. The comparison incurs \(C_1L^2\) once for the whole monomial. This argument permits different final moduli on different leaves. [NIST Digital Library of Mathematical Functions, §27.2, prime number theorem](https://dlmf.nist.gov/27.2#E3)

Under the comparison law, conditional on the leaf, the first unit \(u\bmod M\) remains uniform, because its product with the independent second unit is independent of \(u\). Its residues at the distinct tuple primes are consequently independent. With \(a\) the observed product, the formal totient residue at \(\ell\) is \(a+1-u-a/u\). Each output has at most two preimages, by the quadratic equation in \(u\). For any positive integer multiplicity \(j\),
\[
 {\mathbb E}\big[h_\ell(a+1-u-a/u)^j\mid\text{leaf}\big]
 \le \min(1,2r/(\ell-1))=\rho_\ell.
\]
Thus the moment monomials are bounded by those for independent Bernoulli variables of means \(\rho_\ell\), with the same single comparison factor. If \(W=\sum_\ell\log(\ell)\xi_\ell\) denotes that Bernoulli sum, then \(\mathbb EV^t\le C_1 L^2\mathbb EW^t\). The bound \(e^v-1\le(e-1)v\) on \([0,1]\) gives
\[
 {\mathbb E}e^{W/b_Y}\le\exp(C_2 r\,s_{\mathcal P}/b_Y).
\]
Use \(W^t\le t! b_Y^t e^{W/b_Y}\), Markov's inequality and a union bound over collections to get (1). Partial summation of \(\sum_{p\le y}\log p=O(y)\) gives \(s_{\mathcal P}=O(b_Y)\), or \(O(1)\) on one dyadic band. Choosing \(t=\lfloor c_1 L/H\rfloor\) for a sufficiently small fixed \(c_1>0\) makes \(t b_Y/z\le1/4\). The logarithms of the remaining factors are \(o(t)\) in the stated ranges, since \(Q^2=o(L)\). This proves the claimed exponential bound.

## Two arithmetic tests of the hypotheses

The elementary field rule \(a^n\bmod\ell\) for a unit reads \(n\bmod(\ell-1)\) once \(a\) is known. A curve chosen from \(n\bmod\ell\) may likewise compute \([n]P\) using only one additional residue, \(n\bmod\#E(\mathbb F_\ell)\). The curve order is at most \(2\ell+1\) for an odd-characteristic short Weierstrass model, by counting at most two ordinates over each abscissa and the point at infinity. The transcript lcm for this rule is at most \(\ell(2\ell+1)\), including when the order changes with the first observation. These examples allow full binary exponentiation as an implementation. Reading unrestricted full-input data to choose unrelated spaces at each prime would exceed the hypotheses.

A separate exact test applies to a guess \(d=d(n)\) for the integer factor gap, obtained by any procedure and satisfying \(|d|\le n\). Form lists of \(n+1-s\bmod\ell\) with \(s^2\equiv4n+d^2\bmod\ell\). If \(d^2\ne(p-q)^2\), every correct prime divides the same nonzero integer \((p-q)^2-d^2\) of absolute value at most \(n^2\). Thus \(G\le2\log n\) and \(G^2/B\le G\) for nonempty lists. If the two squares agree, an integer square root of \(4n+d^2\) gives \(p+q\). This test includes full-input gap guesses outside the transcript model.

## Finite experiment

A factor-blind predictor received \(n\) for 32 independently generated pairs, with the first prime in \([2^{47},5\cdot2^{45})\) and the second in \([7\cdot2^{45},2^{48})\). The grader retained the factors. Each of the 464 primes \(\ell\in[4096,8192]\) supplied one address per input. For the curve rule we took \(P=(0,1)\) on \(y^2=x^3+(n\bmod\ell)x+1\) and tried the two operands \(x([n]P)+1,x([n]P)+2\). At infinity or on a singular curve the rule used \(1,2\). Each nonzero guessed operand \(u\) produces \(n+1-u-n/u\bmod\ell\). The square-root comparison uses \(\lfloor\sqrt n\rfloor,\lfloor\sqrt n\rfloor+1\) and lies outside the local model.

| Operand rule | Correct lists among 14,848 | Largest \(G/(4\sqrt{B\log(2n)})\) on any input |
|---|---:|---:|
| \(1,2\) | 9 | 0.00594750 |
| Auxiliary elliptic curve | 7 | 0.00590791 |
| Integer square root | 5 | 0.00297396 |

The protocol fixes the seed at 20261212. For each nonsingular curve on the first input the code also counts its order and independently repeats the multiplication with the reduced exponent. The table measures the specified agreement criterion. It gives no success threshold for other decoders, and the population theorem uses its own asymptotic hypotheses. The outstanding constructive question is how to obtain enough correct residues of the raw quadric counts from the full integer input at quarter-scale cost.
