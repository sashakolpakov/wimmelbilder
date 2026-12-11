# Factoring tests with a canonical lift as the exponent

A scalar power mod \(N^2\), written as its least nonnegative integer, can be used as the exponent of a second power test. The integer representative matters. It carries information from every prime dividing \(N\), even when the second test is viewed at only one prime. We give a way to remove this exponent from a frequently successful test while retaining a verified factor. For an affine base the probability bound holds on each admissible input.

## Inputs and conclusions

Let \(N>1\) be odd and squarefree with at least two prime divisors, and suppose \(\gcd(N,\varphi(N))=1\). This includes every pair of distinct odd primes \(N=pq,\ p<q<2p\). Draw \(a\) uniformly from the units modulo \(N\). Write
\[
 T=[a^N]_{N^2}\in[0,N^2),\qquad E=1+T.
\]
The value of \(T\) is independent of which integer lift of \(a\bmod N\) is powered. Compute it by binary powering. Let \(A\) be a supplied finite free commutative unital algebra over \(\mathbb Z/N\) of rank \(r\). From the same seed obtain two elements \(x,y\in A\). Assume that for each \(p\mid N\) their images in \(A/pA\) are determined by \(a\bmod p\) and the fixed input data. Polynomial circuits modulo \(N\) satisfy this condition. A fixed algebra and local functions may depend on \(N\). Their description and evaluation costs are charged.

Let \(\eta>0\) lower-bound the probability that the gcd with \(N\) of the multiplication determinant of \(x^E-y\) is strictly between 1 and \(N\). Write \(L=\lceil\log_2(N+1)\rceil\). **A factor can then be recovered in expected work polynomial in \(L,r,1/\eta\), the supplied description size and the cost of obtaining \(x,y\).** After a small-prime search, the replacement uses only small powers of \(x\), linear algebra and integer gcds. In particular it does not require \(T\) to set any tested exponent. If obtaining \(x,y\) itself costs \(L_N[1/4,O(1)]\) and the other parameters fit that budget, so does the factor search. The theorem is conditional on the success of the original test, and gives one proper divisor. No factorization of \(N\) is an input.

There is a stronger consequence for the original proposed affine base. Put \(x=a+u\), \(y=a+v\) with fixed \(u,v\in A\), and let \(P\) be the least prime factor of \(N\). The probability that the determinant is even a nonunit is
\[
                    O\!\left(Lr P^{-1/8}\log(2N)\right).
\]
For balanced semiprimes this rules out the required success frequency on every sufficiently large input at ranks \(r=L_N[1/4,O(1)]\). A prescribed seed, for example \(a=2\), has a different law.

## Conditional distribution of the canonical integer

For an odd \(q\mid N\), let
\[
 \Gamma_q=\{s^q\bmod q^2:1\le s<q\}.
\]
This is a group of order \(q-1\) reducing bijectively to \(\mathbb F_q^\times\). The binomial theorem shows that a \(q\)-th power modulo \(q^2\) depends only on its input modulo \(q\). Raising \(\Gamma_q\) to \(N/q\) is a permutation, because \((N,q-1)=1\). Thus \(T\bmod q^2\) is uniform on \(\Gamma_q\), independently at the different primes.

Fix \(q\), and condition on the seed at every other prime. Put \(M=N/q\). The canonical residue \(r_0=[T]_{M^2}\) is fixed, and
\[
                 T=r_0+M^2 k,\qquad 0\le k<q^2.
\]
Modulo \(q^2\), \(k\) is uniform on the affine image \(M^{-2}(\Gamma_q-r_0)\). Every nonconstant additive Fourier coefficient of this probability law is \(O(q^{-1/8})\). For a unit frequency this follows from the complete Heilbronn sum bound of Heath-Brown and Konyagin after removing the zero summand and dividing by \(q-1\). For a nonzero frequency divisible by \(q\), reduction of \(\Gamma_q\) modulo \(q\) gives normalized modulus \(1/(q-1)\). An invertible affine change preserves this estimate. [Heath-Brown, statement and attribution of the \(7/8\) bound](https://ora.ox.ac.uk/objects/uuid%3A588049e1-2c7e-459c-a637-1e2c46dd0c94/files/m9bce7db900880b619ff55a6883c372a1#page=1)

For any integer \(d\ge1\) coprime to \(N\) and any residue \(z\bmod d\), the condition \(T\equiv z\bmod d\) puts \(k\) in one progression with step \(d\) in its canonical interval. Its count differs from \(q^2/d\) by at most one, including \(d>q^2\). After reduction modulo \(q^2\) this is an interval followed by multiplication by a unit and translation. Its indicator has normalized Fourier coefficient sum in absolute value \(O(\log(2q))\). Indeed the geometric sum at frequency \(h\ne0\), divided by \(q^2\), is bounded by the smaller of the relative interval length and \(1/(q^2|\sin(\pi h/q^2)|)\). Summing over \(h\) gives the claim. Fourier inversion therefore gives, conditionally,
\[
             \Pr(T\equiv z\bmod d)=1/d+O(q^{-1/8}\log(2q)).        \tag{1}
\]
For \(d\) sharing a prime \(q\mid N\), the condition implies an equality modulo \(q\). When the residue to be tested has been fixed independently of \(a_q\), its probability is at most \(1/(q-1)\). This last argument will be used only with \(q\) different from the prime whose component sets the residue.

## Large residue orders

Fix a prime \(p\mid N\), its local seed \(a_p\), and one residue field of \(A/pA\). Denote the two images of \(x,y\) by \(\xi,\upsilon\). If \(\xi\ne0\) has multiplicative order \(d\), the equation \(\xi^{1+T}=\upsilon\) is impossible or requires one fixed residue \(T\bmod d\). The order is coprime to \(p\). If \(d\) is coprime to \(N\), choose any other prime \(q\mid N\) and apply (1) after fixing the remaining seed components. If \((d,N)>1\), choose \(q\mid(d,N)\); it differs from \(p\), so \(a_q\) is still independent of the specified local data. Reduction modulo \(q\) gives the preceding \(1/(q-1)\) bound. For \(d>D\), either case gives conditional probability at most
\[
                 D^{-1}+C P^{-1/8}\log(2N)
\]
for an absolute effective constant \(C\). Each prime has at most \(r\) residue fields. By a union bound over these fields and over at most \(L\) primes, the probability of even one equality at an order greater than \(D\) is at most
\[
                  Lr\big(D^{-1}+C P^{-1/8}\log(2N)\big).           \tag{2}
\]
No conditioning on the outcome of any factor or rank test is made here.

For the affine base, in a given residue field the equation \((a_p+u)^v=1\) has at most \(v\) possible \(a_p\) for every \(v\ge1\). A zero base contributes at most one further seed. Thus the probability of a zero base or order at most \(D\) in that field is at most \((1+D(D+1)/2)/(p-1)\). Taking \(D=\lceil P^{1/3}\rceil\) in the proof yields the asserted pointwise nonunit bound. This use of \(P\) is solely for the estimate.

## Recovering differences between the small orders

The following tests use the observed \(x,y\). For each \(1\le d\le D\) and \(0\le e<d\), form the block matrix for the maps of multiplication by \(x^d-1\) and by \(x^e-y\), with the two images placed side by side. Modulo a prime \(p\mid N\), the codimension of its image is
\[
 b_p(d,e)=\dim_{\mathbb F_p}(A/pA)/(x^d-1,x^e-y).
\]
Use the same construction with \(x,y\) in place of the two generators. A proper gcd of any proposed nonzero pivot with \(N\) gives a factor. Otherwise unit row and column elimination yields the same dimension at every prime. This works over the composite ring without knowing any of the primes: a nonzero entry is either a unit or immediately supplies a proper gcd, and the remaining zero block is zero at every prime.

Suppose \(P>D\). Decompose \(A/pA\) abstractly into local Artin algebras. In a component whose residue \(\xi\) is nonzero of order \(v\), the ideal \((x^d-1)\) is the whole component unless \(v\mid d\). In the latter case
\[
 (x^d-1)=(x^v-1),
\]
since the other factor reduces to the unit \(d/v\bmod p\). After quotienting by \(x^v-1\), the equation \(x^e=y\) depends only on \(e\bmod v\). Let \(m_p(v,j)\) sum the dimensions of these local quotients with exact residue order \(v\) and with the second generator \(x^j-y\) imposed. Each contributing dimension is positive exactly when \(\xi^j=\upsilon\) in that residue field. A zero residue \(\xi\) contributes nothing to \(b_p(d,e)\). Consequently
\[
                b_p(d,e)=\sum_{v\mid d}m_p(v,e\bmod v).            \tag{3}
\]
Subtracting the proper-divisor contributions in increasing order of \(d\) determines every \(m_p(d,e)\). This accounts for nonreduced components without assuming that a positive dimension counts distinct roots. The codimension obtained from the generators \(x,y\) is positive exactly when some component satisfies \(\xi=\upsilon=0\). Such a component gives equality for every positive exponent.

If all the rank calculations finish without a factor, their codimensions match at every prime. Equation (3) then shows that the **set of positive exponents** producing an equality at a zero or small-order component is the same at every prime. For the observed exponent, either every prime has such an equality or none does. In the first case the norm gcd is \(N\), by squarefreeness. In the second, a proper norm gcd requires a large-order equality. Hence
\[
 \Pr(\text{original proper gcd})\le
 \Pr(\text{rank procedure yields a factor})+
 Lr\big(D^{-1}+C P^{-1/8}\log(2N)\big).                            \tag{4}
\]

Take \(D=\lceil4Lr/\eta\rceil\). First search for a divisor through the smaller of \(\lfloor\sqrt N\rfloor\) and \(\lceil(4(C+1)Lr\log(2N)/\eta)^8\rceil\). Direct trial suffices for the stated polynomial cost. If it returns no divisor then \(P>D\) and the error in (4) is at most \(\eta/2\). Constants in the analytic estimate can alternatively be handled by doubling the cutoff scale and interleaving verified trials. Repeating the rank procedure on fresh seeds now needs at most \(2/\eta\) trials in expectation. A uniform unit seed can be drawn by sampling residues and testing their gcd; retain a proper gcd immediately. The \(O(D^2)\) matrices per trial, of size at most \(r\) by \(2r\), and the powers used to construct them all have polynomial cost in the asserted parameters. Every proposed divisor is checked by integer division.

The earlier canonical-carry calculation concerns the residue and its first digit. Here the full representative is reused as a binary exponent, and the small-order tests recover any frequent separation that this use can supply. The hypothesis of locality is essential to the conditioning proof. Allowing the second base to depend on the raw digits at other primes, or attempting to infer a frequency from the single seed \(a=2\), requires a separate argument.
