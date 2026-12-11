# Exact protected sampling in the principal genus of two quadratic orders

Let \(N>3\) be odd and nonsquare, let \(u\in\{1,2\}\), and put \(D=uN\), \(\Delta=-4D\), \(O=\mathbb Z[\sqrt{-D}]\), \(G=\operatorname{Pic}(O)\). For these orders, the ideal classes whose norms are squares modulo \(N\) form **exactly the subgroup \(G^2\)**. Consequently an independent uniform ordinary class suffices to turn any one protected square-norm record from the shrinking-parent sampler into an exactly uniform protected record on \(G^2\). This applies to arbitrary multiplicities in \(N\).

## The norm kernel

The norm squareclass of an ideal representative prime to \(2N\) gives a well-defined homomorphism \(\gamma:G\to(\mathbb Z/N)^\times/((\mathbb Z/N)^\times)^2\). In a principal change between such representatives its multiplier is a unit locally at the primes dividing \(N\). Its norm modulo \(N\) is the square of its scalar coefficient. One can choose integral representatives of each class of norm prime to \(2N\). In particular \(G^2\subseteq\ker\gamma\).

For the reverse inclusion use the genus map for primitive positive binary quadratic forms of order discriminant \(\Delta\). On a class representing an integer \(n\) prime to \(\Delta\), this map records the coset of \(n\bmod|\Delta|\) modulo the subgroup of unit values represented by the principal form. Its kernel is the principal genus, equal to \(G^2\). Equivalently the same map can be evaluated at the norm of an integral invertible ideal of that class prime to \(\Delta\), with the inverse-class convention giving the same genus. Dividing an ideal by its integer content changes that norm by a square unit, and its primitive representative has the corresponding form with that norm as leading coefficient. These results allow all negative order discriminants in question. [Cox, Proposition 3.11 and the genus map](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf#page=65), [Cox, Theorem 3.15](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf#page=66)

The principal form is \(x^2+uNy^2\). Modulo \(N\) its unit values are precisely the squares. Modulo \(4u\) its unit values form the set
\[
 H_2=
 \begin{cases}
  \{1,N\bmod4\},& u=1,\\
  \{1,1+2N\bmod8\},& u=2.
 \end{cases}
\]
For \(u=1\), an odd value has exactly one of \(x,y\) odd. For \(u=2\), \(x\) must be odd and the parity of \(y\) determines the value. CRT on \(x,y\) separately shows that the entire subgroup of principal values modulo \(4uN\) is \(H_2\times ((\mathbb Z/N)^\times)^2\).

Now choose a norm \(n\) prime to \(2N\) representing a class in \(\ker\gamma\). Such ideal norms have \((\Delta/n)=1\), since every inert prime has even exponent and the remaining prime divisors split. The native square condition implies the Jacobi symbol \((n/N)=1\), including when \(N\) has repeated prime factors. Quadratic reciprocity gives
\[
 1=(\Delta/n)=
 (-1/n)^{(N+1)/2}\,(2/n)^{\boldsymbol{1}_{u=2}}\,(n/N).
\]
Here \((-1/n),(2/n)\) are the ordinary complementary Jacobi symbols. The kernel of the displayed dyadic character on the units modulo \(4u\) is exactly \(H_2\). Explicitly for \(u=1\) it is \(\{1\}\) when \(N\equiv1\bmod4\) and both units when \(N\equiv3\bmod4\). For \(u=2\) it is \(\{1,3\}\) and \(\{1,7\}\) respectively. Thus \(n\) belongs to the principal value subgroup modulo the entire order discriminant. Its class lies in \(G^2\), proving the assertion. Testing quadratic residuosity at unknown factors of \(N\) is unnecessary for the algorithm because its protected input already supplies a root.

## Public randomization and the private square root

Take an integral invertible ideal \(I\) of norm \(m\) with \((m,N)=1\) and a saved \(z^2=m\bmod N\), conditionally uniform on all roots given the complete public transcript. Its class \(g\) is in the kernel just identified. For an even \(m\), the same conclusion follows by choosing a representative prime to \(2N\). The native norm squareclass is unchanged. The shrinking-parent construction gives an odd \(m\) directly. [Protected imaginary ideal classes from shrinking rational parents](protected-imaginary-ideal-classes-from-shrinking-rational-parents.md)

Draw an independent uniform **ordinary** class \(c\in G\) by the existing held-order sampler. It proposes factored integers and canonical reduced forms, with exactly the same acceptance weight for every class of the written order. Its expected bit cost is \(\operatorname{poly}(\log(2|\Delta|))\max(1,\sqrt{|\Delta|}/|G|)\). It uses no factorization of \(N\) or its conductor. [Uniform sampling in a held order](https://github.com/sashakolpakov/wimmelbilder/blob/49764c5474d6ee2ad91e0cdb5be63c7dd57d90bb/research/2026-12-10-105511-750594Z-hourly-66a6950c7c0f/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md)

Keep this particular \(c\) and choose a representative \(J\) with norm \(b\) prime to \(N\). For a corresponding primitive reduced form \(F\), draw \(t\) uniformly modulo \(N\) and use the primitive vector \((1,t)\). At each odd \(p\mid N\), \(F\bmod p\) is a nonzero rank-one form. Consequently \(F(1,t)\equiv0\bmod p\) excludes at most one residue of \(t\). Independent CRT coordinates give probability at least \(\prod_{p\mid N}(1-1/p)\ge1/(1+\omega(N))\) of an admissible \(b=F(1,t)\). The first column \((1,t)\) completes to a unimodular matrix, giving an integral invertible ideal with that leading norm in the chosen class convention. If \(b\) is a nonunit, retry \(t\) for the **same** \(c\). This keeps the class law exactly uniform. The bound on \(t\) and the reduced coefficients give \(O(\log N)\) bits for this representative. Computing the gcd requires no factorization.

Return the integral ideal and the corresponding root
\[
                        I'=I J^2,\qquad z'=z b\bmod N .
\]
Return the integral ideal directly if a subsequent canonical reduction would terminate at a factor. The class of \(I'\), conditional even on the original public record of \(I\), is exactly uniform on \(G^2\). This follows since squaring a uniform element of a finite abelian group is uniform on its subgroup of squares, and multiplication by \(g\in G^2\) permutes that subgroup. This assertion averages over the new public draw \(c\). Conditional on the enlarged public transcript, including \(J\), the root \(z'\) is exactly uniform among the native roots of \(mb^2\), since multiplication by \(b\) is bijective on these root sets. Independent outputs for the collision procedure start with fresh protected inputs. Reusing one saved root while varying the public square preserves the individual marginal laws and correlates the private roots. The new representative can have a larger norm than either original parent. Its output contract is the ideal class with its protected root.

For at least one of the two fixed helpers the class-number lower bound in the shrinking-parent proof pays both the original protected input and the independent ordinary class draw with polynomial overhead outside the stated smaller-input factorization calls. The other helper's identity need never be determined. Even for a helper with low acceptance, any completed output produced by these exact draws has the stated uniform class law. A common finite block cap can be applied to the number of independent equal-weight proposals, keeping within-class representative selection untruncated. Interleaving the two streams until a verified split is also valid. Conditioning a sampler on a cutoff for data-dependent processing inside a single accepted class would require a separate analysis.

This gives the exact principal-genus law using the charged smaller-input recursion and known analytic estimates. It strengthens the distribution of the input to the two-collision procedure. For an odd exponent \(F\), the collision keys then have exact uniform law on \(G_{\rm odd}^F\). A proof that the residual odd image can be searched at the required cost for every \(N\), or a different construction of the requisite odd relations, is still needed for an all-input \(L_N[1/4,O(1)]\) algorithm. [Two collisions in the odd part](two-odd-image-collisions-in-orders-of-discriminant-minus-four-u-n.md)
