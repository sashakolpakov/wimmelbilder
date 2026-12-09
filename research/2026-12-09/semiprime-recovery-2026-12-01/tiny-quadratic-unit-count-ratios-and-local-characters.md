# Tiny quadratic-unit count ratios and local characters

The ratio to the square-parameter count has an exact four-bit expression for every odd modulus. One bit is public by Jacobi on squarefree inputs. The next bit is the quadratic character of the product of the inert primes. At precision sixteen, multiplicative differences also recover a character for the primes three modulo eight. Precision thirty-two supplies a third difference that can separate the individual inert characters, conditional on the count residues. [Variable unit counts](variable-quadratic-unit-counts-factor-every-input.md) · [Fixed-shift parity from an unnormalized count](gaussian-line-moments-and-a-principal-character-count.md#a-four-bit-receiver-without-a-supplied-factor-count-parity)

Let \(N>1\) be odd, \(a\bmod N\) a unit, and \(K_a=\#\{x\bmod N:\gcd(x^2-a,N)=1\}\). Put
\[
 R(a)=K_a/K_1,\qquad n_p(a)=(1-(a/p))/2,\qquad
 n_j(a)=\sum_{\substack{p\mid N\\p\equiv j\bmod8}}n_p(a)
 \quad (j=1,3,5,7).
\]
Prime sums and products are over distinct primes unless an exponent is given. The count product gives
\[
               R(a)=\prod_{p\mid N}(1-2/p)^{-n_p(a)} .
\]
In particular the ratios are dyadic units independently of the multiplicities in \(N\). Write
\[
 R(a)\equiv (-1)^{n_1+n_3+n_5+n_7}5^{g(a)}\pmod{16},
 \qquad g(a)\equiv3n_3(a)+2n_5(a)+n_7(a)\pmod4.                 \tag{1}
\]
For \(p\equiv1,3,5,7\bmod8\) the values of \(1-2/p\bmod16\) are respectively \(15,11,7,3\). The inverse of each is minus the corresponding power \(5^0,5^3,5^2,5^1\). The sign of \(R(a)\) is read modulo four and \(g(a)\) is the base-five exponent of its principal part.

## Public bits and congruence tests

The residue modulo four is \((a/\operatorname{rad}N)\). On squarefree inputs this is the ordinary Jacobi symbol \((a/N)\). On general odd inputs its ratio to \((a/N)\) is the character of the product of primes with even positive exponent in \(N\). Modulo eight the principal bit is \((a/P_{\rm in})\), where \(P_{\rm in}=\prod_{p\mid N,\ p\equiv3\bmod4}p\). These are exact descriptions of the information in the normalized residues.

For squarefree \(N\), the earlier normalized Gauss trace \(c(a)=N^{-1}\sum_{d\mid N}\varphi(d)(a/d)\) satisfies \(R(a)\equiv(a/N)c(a)\pmod8\). Its local factor is one if \((a/p)=1\) and is \(-(1-2/p)\) otherwise. Every dyadic unit is its own inverse modulo eight. The local trace factors differ for repeated prime powers, so the identification applies on squarefree inputs. The earlier trace calculation still has an unpaid gcd-weighted summation at target cost. [Reciprocity and Dirichlet quotients for the Gauss trace](reciprocity-and-dirichlet-quotients-for-the-gauss-trace.md)

For a square parameter the ratio is one exactly. For a negative square parameter the nonsquare support is the inert primes. On squarefree \(N\), its parity is public from \((-1/N)\), and the ratio modulo eight is \(1\) for \(N\equiv1\bmod4\) and \(3\) for \(N\equiv3\bmod4\).

More generally, if every prime dividing \(N\) is one modulo \(2^{j-1}\), then \(1-2/p\equiv-1\bmod2^j\) and
\[
                   R(a)\equiv(a/\operatorname{rad}N)\pmod{2^j}
\]
for **every** unit parameter, even if chosen adaptively. In particular on distinct-prime semiprimes in this family, \(K_a\equiv N(a/N)\pmod{2^j}\), by the two local signs. For every fixed \(j\ge2\), Dirichlet's theorem gives infinitely many such distinct-prime semiprimes. This is an identity for these count replies.

There is also an infinite family on which the identity applies to any prescribed \(j(N)=o(\log N)\). Put \(Q=2^\ell\) and use the least primes in the classes \(1\) and \(1+Q\bmod Q^2\). Both are one modulo \(Q\) and they are distinct. Linnik's bound gives an upper bound \(CQ^{2L_0}\) for each with absolute constants \(C,L_0\). Their product exceeds \(Q^3\), since the first prime exceeds \(Q^2\) and the second exceeds \(Q\), and is at most \(C^2Q^{4L_0}\). Thus \(\ell=\Theta(\log N)\) and \(j(N)\le\ell+1\) eventually. This does not require a balanced pair or a paid prime search. [Linnik bound as stated by Xylouris](https://arxiv.org/abs/0906.2749)

Conversely, fix a nonzero integer \(a\) whose square class is neither \(1\) nor \(-1\). The mod-eight ratio on distinct-prime semiprimes with \(a\) a unit is not a function of \(N\bmod L\) for any fixed \(L\). Enlarge \(L\) to include eight and the conductor of the quadratic character of \(a\). Choose an invertible class \(R_0\bmod L\) that is one modulo four and has character \(-1\) for \(a\). An odd prime in the squarefree part of \(a\) permits choosing its local sign independently by CRT. For the two remaining square classes \(2,-2\), the class five modulo eight suffices. Choose also a unit \(u\equiv3\bmod4\). Dirichlet supplies distinct-prime products from both pairs of classes \((1,R_0)\) and \((u,R_0u^{-1})\). The primes within each pair are distinct since their signs at \(a\) differ. Both products are \(R_0\bmod L\) and have one nonsquare sign. The split pair gives ratio seven modulo eight. The inert pair gives ratio three.

For fixed negative square \(a\) the analogous separation occurs modulo sixteen. Choose \(R_0\equiv3\bmod8\) and \(u\equiv5\bmod8\) among the units modulo \(L\). The class pairs \((1,R_0)\) and \((u,R_0u^{-1})\) give prime residues \(\{1,3\}\) and \(\{5,7\}\bmod8\). Their products remain \(R_0\bmod L\), and the negative-square ratio is respectively three and eleven modulo sixteen.

For arbitrary multiplicities and any fixed nonsquare \(a\), the mod-four ratio fails the same fixed-progression test. Choose \(p\) in one of two classes with opposite quadratic signs for \(a\) and choose a distinct \(q\) in the paired class that makes \(p^2q\equiv R_0\bmod L\). The sign of \(q\) is fixed by \(R_0\), whereas the sign of \(p\) changes. These are non-perfect-power inputs with the same ordinary Jacobi value for \(a\) and opposite mod-four ratios.

A fixed finite menu of rational Jacobi queries has a common modulus of dependence and can be included in \(L\). This also holds for the previously analyzed fixed Gaussian quartic menu. Its fixed-numerator reciprocity law works with repeated prime powers by denominator multiplicativity. These constructions establish existence at fixed residue classes and impose no prime-search or balance guarantee. They leave open full-integer algorithms and unrestricted \(N\)-dependent reciprocity. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1) · [Fixed Gaussian numerator formulas](full-gaussian-quartic-symbols-on-rational-moduli.md)

## What the second difference supplies

Products of parameters add each \(n_p\) modulo two. From (1),
\[
 B(a,b)=\frac{g(a)+g(b)-g(ab)}2\bmod2
       =\sum_{p\mid P_{\rm in}}n_p(a)n_p(b)\bmod2 .               \tag{2}
\]
The numerator is given modulo four, so it retains the guard bit for division by two. Taking \(b=2\) selects the inert primes three modulo eight. Thus (2) supplies their product character on \(a\). Combining it with the inert product character gives the product character of the primes seven modulo eight. On the three parameters \(-1,2,-2\), (2) gives \(B(-1,2)\), the parity of the number of primes three modulo eight. Also \(R(2)\bmod4\) gives the parity of the total number in classes three and five. The three normalized ratios therefore determine the class-five parity for all multiplicities. The unnormalized count interface already has a one-parameter receiver for this parity. [Fixed-shift count receiver](gaussian-line-moments-and-a-principal-character-count.md#a-four-bit-receiver-without-a-supplied-factor-count-parity)

For independent uniform unit seeds \(u_1,\ldots,u_k\), let \(t=\omega(P_{\rm in})\) and form the \(k\times t\) matrix \(V\) with rows \((n_p(u_i))_{p\mid P_{\rm in}}\). The Gram matrix supplied by (2) is \(VV^{\mathsf T}\) over \(\mathbb F_2\). If \(V\) has full column rank, this matrix has rank \(t\), since \(V\) is injective and \(V^{\mathsf T}\) is surjective. With \(k=\lceil\log_2N\rceil+3\), the probability of a nonzero column relation is at most \((2^t-1)2^{-k}\le1/8\), by independent uniform CRT signs. The rank therefore gives \(t\) with probability at least \(7/8\) using \(O(k^2)\) exact mod-sixteen ratio queries. The computation does not certify the full-rank event.

## Separating individual inert characters with one further bit

Use the same principal base-five exponent \(g\) now modulo eight, supplied by ratios modulo thirty-two. For each \(p\) its coefficient is the base-five logarithm of \(-(1-2/p)^{-1}\) at that precision. It is odd exactly when \(p\mid P_{\rm in}\), by (1). The third multiplicative difference satisfies
\[
 \begin{split}
 T(a,b,c)
 &=\bigl(g(a)+g(b)+g(c)-g(ab)-g(ac)-g(bc)+g(abc)\bigr)/4\bmod2\\
 &=\sum_{p\mid P_{\rm in}}n_p(a)n_p(b)n_p(c)\bmod2.
 \end{split}                                                    \tag{3}
\]
The pointwise expression with the three binary indicators equals four times their product over the integers. The division uses two guard bits in the exponent.

Use the \(k\) seeds above. Compute the rank of the Gram matrix and choose a maximal independent set \(I\) of its rows. On the full-rank event this set has size \(t\), the square matrix \(V_I\) is invertible, and \(G=B_{I,I}=V_I V_I^{\mathsf T}\). For each \(i\in I\), let \(T_i\) be the restriction to \(I\times I\) of the matrix with entries \(T(u_i,u_j,u_\ell)\). If \(v_i\) is row \(i\) of \(V\), then
\[
              T_iG^{-1}=V_I\,\operatorname{diag}(v_i)\,V_I^{-1}.
\]
Successively restrict common eigenspaces to the kernels of each matrix and of its difference from the identity. The columns of \(V_I\) have pairwise distinct joint bit labels, since \(V_I\) is invertible, so the terminal nonzero spaces are \(t\) one-dimensional lines. Over \(\mathbb F_2\) their nonzero vectors recover \(V_I\) up to a column permutation. If \(t=0\) there are no inert labels.

The setup uses \(O(k^3)\) exact mod-thirty-two ratio queries and polynomial-bit linear algebra. For any subsequent unit \(a\), the vector \((B(u_i,a))_{i\in I}=V_I(n_p(a))_{p\mid P_{\rm in}}\) gives all the individual inert signs using \(O(k)\) additional mod-sixteen ratio queries. Each label consistently corresponds to one unknown prime on the full-rank event. The algorithm does not identify that prime as an integer. This is a Monte Carlo character interface even with exact residues, because full rank of the unknown signature matrix is not certified. Uniform unit seeds take expected polynomial work by gcd rejection since \(\varphi(N)/N\ge1/(\omega(N)+1)\), by ordering the distinct primes and bounding the \(i\)-th prime below by \(i+1\). The count precision is five bits in setup and four bits in use, with one shared query for the denominator \(K_1\) if the evaluator supplies raw residues.

The public cases above use Jacobi or reciprocity data. Acquiring the general low-bit ratios and splitting at the classical quarter-exponential target remain open here.

Fixed arithmetic checks on eight odd moduli, including repeated prime factors, compared 138 direct ratios, 414 second differences, 414 third differences, and eight class-five parity readouts.
