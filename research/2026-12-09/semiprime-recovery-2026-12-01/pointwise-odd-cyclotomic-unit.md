# An odd power of the mixed Pell unit on every input distribution

Let \(N=pq\) with \(p,q\) distinct odd primes. Inputs divisible by 3 can be handled by one gcd, so assume \(3\nmid N\). Use the [pointwise sampler](pointwise-polynomial-conductor-mixed-pell-fields.md), which gives the public list \(N,Nr,Nrs\) with two different known primes \(r,s>N\) and \(r,s>3\). Each field discriminant is \(N^{O(1)}\). With probability at least \(1/3072\), one of the listed radicands \(D\) satisfies all three of the following conditions:

1. \(K=\mathbf Q(\sqrt D)\) has no unit of norm \(-1\).
2. Its fundamental unit \(\epsilon_D>1\) has opposite scalar signs at the two ramified primes over \(p,q\).
3. Its ordinary class number \(h_D\) has \(v_2(h_D)=\omega(\Delta)-2\), where \(\Delta\) is the field discriminant. For \(D\) with \(k\) helpers this is the public candidate value \(k+\mathbf1_{D\equiv3\pmod4}\), at most three.

The third condition holds on the same sufficient events used to prove the first two. It makes the power to retain in a cyclotomic product explicit. On those events the factor \(2^{v_2(h_D)}\) in the earlier [analytic phase tolerance](analytic-phase-recovery-on-polynomial-helper-fields.md) is at most eight. Other good draws can have a different class number.

## The rank calculation

Work over \(\mathbf F_2\), encoding a negative symbol by 1. For each ramified odd prime \(l\), let \(l^*=(-1)^{(l-1)/2}l\). Include \(2^*=-4\) exactly when \(D\equiv3\pmod4\). Form the matrix \(M\) with off-diagonal entry \(M_{ij}=(i^*/j)\) in bits and diagonal chosen so each column sums to zero. The narrow class group has 2-rank \(\omega(\Delta)-1\) and 4-rank \(\omega(\Delta)-1-\operatorname{rank}M\). [Stevenhagen, Theorems 2.1 and 3.1 and formula (16)](https://arxiv.org/pdf/1806.06250#page=5)

Here is a left-kernel check for each event. It uses only reciprocity and, in the dyadic cases, \(M_{2j}=(-1/j)\), \(M_{j2}=(2/j)\). Constant vectors are always in the left kernel.

* If \(p,q\equiv3\bmod4\), use \(D=N\). The two entries in each column coincide, and the entries of the first row differ by one, so the rank is one.
* If \(p\equiv1,\ q,r\equiv3\bmod4\) with \((r/p)\) negative, the row sums of \(M\) in order \(p,q,r\) are \(0,1,1\). Thus a kernel vector has equal \(q,r\) coordinates. Subtract the constant to make both zero. Column \(r\) kills the \(p\) coordinate.
* In the exceptional alternative for these input residues, \(r\equiv5\bmod8\) is a nonresidue at both \(p,q\). Set the coordinate at 2 to zero by subtracting the constant. The sum of the three odd-column equations now sets the \(q\) coordinate to zero. Column \(r\) sets the \(p\) coordinate to zero, and column \(p\) then sets the \(r\) coordinate to zero.
* When \(p,q\equiv1\) and \(r,s\equiv3\bmod4\), write \(R=((r/p),(r/q))\), \(S=((s/p),(s/q))\) in bits. The successful event has \(R,S\) independent. The row sums are \(0,0,1,1\), so the \(r,s\) coordinates agree. After subtracting the constant, columns \(r,s\) force the remaining pair to be perpendicular to both \(R,S\).
* In the exceptional alternative for two \(1\bmod4\) inputs, \(r\equiv3,\ s\equiv5\bmod8\). Normalize the coordinate at 2 to zero. Summing the odd-column equations kills the \(r\) coordinate. Let \(x\) be the pair at \(p,q\), \(z\) the coordinate at \(s\), \(t=((2/p),(2/q))\) and \(f=(r/s)\) in bits. Columns \(2,r,s\) give
  \[
  z=t\cdot x,\qquad R\cdot x=fz,\qquad S\cdot x=(S_1+S_2+f)z .
  \]
  For \(z=0\), independence forces \(x=0\). For \(z=1\), \(t=0\) is impossible. The sampler excludes \(t=R+S\), prescribes \(f=0\) for \(t=R\), and prescribes \(f=S_1+S_2\) for \(t=S\). Each prescription contradicts the corresponding equation.

In every case the only left-kernel vectors are constant, so the narrow Sylow 2-group is elementary of order \(2^{\omega(\Delta)-1}\). Quotienting by the nontrivial order-two infinite class gives the ordinary claim. The successful branch is latent, and the sampler never queries this matrix.

## A triangular formula using public characters

Partition the prime discriminants into the public blocks
\[
 b_0=p^*q^*=(-1)^{(N-1)/2}N,\quad r^*,s^*\ \text{when present},\quad -4\ \text{when present}.
\]
There are \(m=\omega(\Delta)-1\le4\) blocks. Their conductors are pairwise coprime. Write \(b_S=\prod_{i\in S}b_i\), \(f_S=|b_S|\), and \(\chi_i=(b_i/\cdot)\). For each nonempty \(S\) with \(b_S>0\), specify the product
\[
 U_S=\prod_{\substack{a\in(\mathbf Z/f_S)^\times\\
                      \chi_i(a)=1\ \forall i\in S}}(1-\zeta_{f_S}^{\,a}).
\]
All indexing conditions are public. Put \(V_S=|U_S|/\Phi_{f_S}(1)^{1/2^{|S|}}\) in the chosen complex embedding. The denominator is one except at a singleton positive prime block \(l\), when it is \(\sqrt l\). In that case the half-product has the same ideal as \(\sqrt l\) in the prime cyclotomic field, since each of its \((l-1)/2\) factors has valuation one above \(l\). In every other case the individual factors are units.

For nonempty positive \(b_J\), let \(h_J,R_J\) be the ordinary class number and regulator of the quadratic subfield of discriminant \(b_J\). A proper subfield can have a norm-minus-one unit. The expansion of each indicator as \((1+\chi_i)/2\) gives
\[
 \log V_S=-\!\!\sum_{\substack{\varnothing\ne J\subseteq S\\b_J>0}}
    c(S,J)\,\frac{h_J R_J}{2^{|J|-1}},\qquad
 c(S,J)=\frac{\prod_{l\mid f_S/f_J}(1-\chi_J(l))}
                   {2^{|S|-|J|}},\quad\chi_J=\prod_{j\in J}\chi_j .
\]
The trivial-character term is exactly the normalizing logarithm. Odd terms cancel by conjugation. For a primitive real even character, summing \(\chi(a)\log|1-\zeta^a|\) gives \(-\sqrt f L(1,\chi)=-2hR\). Each newly omitted prime in the primitive conductor contributes the Euler factor in the display when lifting to the larger conductor. This also works for a new factor 4, since excluding its even lifts costs one Euler factor at 2. [Earlier conductor calculation](cyclotomic-products-and-mixed-unit-residues.md) · [Quadratic class-number formula](https://www.math.toronto.edu/~ila/2018_Book_NumberFields.pdf#page=159)

Every ordinary omitted block contributes one prime; omitting \(b_0\) contributes two. Consequently \(c(S,S)=1\) and every other coefficient is \(0,1,\) or \(2\). Enumerate the input-hidden values \(\chi_i(p)\) for \(i\ne0\), at most eight sign vectors. These determine \(\chi_i(q)\) from \(\chi_i(N)\), whenever a helper-only \(\chi_J\) must be evaluated on the omitted input primes. All other character evaluations are direct.

For each guessed vector recursively set
\[
 W_S=V_S\prod_{\substack{\varnothing\ne J\subsetneq S\\ b_J>0}}W_J^{-c(S,J)} .
\]
For the correct choice the real logarithm of \(W_S\) is \(-h_JR_J/2^{|J|-1}\) with \(J=S\). In particular
\[
 W_{\rm all}=\epsilon_D^{-h_D/2^{m-1}}.
\]
The exponent is odd on the successful events. No class number, regulator or intermediate real logarithm must be computed in this recursion if the product coordinates are available.

## Finite arithmetic and what still has to be measured

All \(U_S\) lie in the multiquadratic field generated by their block radicals, by Galois invariance of the indexing sets. Each \(U_S/\overline{U_S}\) is a root of unity, since this is true factor by factor. Its order divides 24: a primitive root contained in a multiquadratic field must have a cyclotomic Galois group of exponent at most two. With \(3\nmid f_S\), its order divides four, since no such conductor field contains \(\zeta_3\) or \(\zeta_8\) (its 2-part divides four). Thus replacing all the \(|U_S|\) in the recursion by \(U_S\) changes the final answer by one element of \(\mu_8\). Enumerate these eight phases once.

Use the containing field \(L=\mathbf Q(\zeta_8,\sqrt{b_0},\sqrt{r^*},\sqrt{s^*})\), omitting absent helper blocks. The odd blocks have independent squareclasses and coprime odd discriminants, prime to the discriminant of \(\mathbf Q(\zeta_8)\). The product of the usual integral bases is an integral basis of \(L\), of degree \(d\le32\). This gives explicit multiplication and trace modulo \(N\) with polynomial-size structure constants. The denominators \(\sqrt l\) above lie over known primes coprime to \(N\), and normalized factors are global units, so all divisions can be implemented in this algebra. For the correct guesses the trace of the resulting word is \(d\bmod p\) and \(-d\bmod q\), or the reverse, because it is an odd power of the mixed unit. Its trace minus \(d\) therefore gives a proper gcd. The total number of subsets, guesses, arithmetic operations and gcd tests is bounded by an absolute constant per field after the product residues have been acquired.

The nonexceptional two-helper and single-helper cyclotomic identities were already derived in the [earlier product proof](cyclotomic-products-and-mixed-unit-residues.md). The construction here covers both exceptional branches as well, uses polynomial numerical conductors, and needs only ordinary quadratic characters. Conditional on a procedure supplying these residues at cost \(C(N)\) on every trial, this gives expected work \(O(C(N)+\operatorname{poly}(\log N))\) on every input. For a provider that can fail, a lower bound on joint provider success and field success is required. The formulas specify products with up to order \(f_S\) terms. A bound \(C(N)=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) has not been established.
