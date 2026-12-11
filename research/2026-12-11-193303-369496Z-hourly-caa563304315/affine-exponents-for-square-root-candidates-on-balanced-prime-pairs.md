# Affine exponents for square-root candidates on balanced prime pairs

Local research discussion, December 11, 2026. The [one-power theorem](rational-square-root-candidates-from-one-binary-power.md) reduces the performance of an interval-root candidate to the occurrence of a high-density subgroup modulo at least one prime. Here one can count the inputs on which a natural family of very large exponents gives that subgroup. There is also an example where the candidate genuinely works.

Let the two distinct primes \(p,q\) lie in \([X,2X]\), and put \(N=pq\). Suppose \(J,W,D,1/\eta=X^{o(1)}\) uniformly across the band. The exponent of each candidate can be chosen from any exact integer relation
\[
                             mE=A N+B
\]
in a common predeclared list of \(X^{o(1)}\) triples, with \(m\ne0\), \(0<|A|\le X^{o(1)}\). The integers \(m,B\) may be large. For an implemented algorithm their binary descriptions are charged. The input may determine which relations are integral and which ones to use. The rational postprocessing coefficients may depend on \(N\) and the stride. The choice of bank is independent of the random start, as in the one-power theorem. This includes \(E=(N+1)/4\) on its integral inputs. Powers such as \((1+\operatorname{oddpart}(N-1))/2\) fit by listing the possible 2-adic valuations in the band.

At most \(X^{1+o(1)}\) ordered prime pairs can give even one local hit with probability at least \(\eta\). This counts the candidate-root event described above. A factor already found while generating coefficients, testing denominators, or deriving an exponent may have an independent explanation.

Indeed, the one-power bound and the lower bound \(p,q\ge X\) imply that at one prime, say \(p\), there are signed integers \(a,c\) of magnitude at most \(2D+1\), with \(c\ne0\) even and \(a\) odd, such that
\[
                   g=\gcd(|a+cE|,p-1)\ge X^{1-o(1)} .
\]
The condition \(c\ne0\) comes from the nonvertical component. All choices of \((a,c)\) together use \(X^{o(1)}\) possibilities. Since \(g\mid p-1\) and \(g\mid m(a+cE)\), reducing the exact exponent relation gives
\[
                         g\mid cAq+ma+cB .
\]
For a particular \(g\), the first congruence allows at most \(1+2X/g\) integer values of \(p\). The second allows at most \(1+2X|cA|/g\) integer values of \(q\), since the modulus of its solution class, when nonempty, is \(g/\gcd(g,cA)\). Write the lower cutoff for \(g\) as \(X/R\) with \(R=X^{o(1)}\), and put \(K=|cA|\). The sum of the products of these bounds for \(X/R\le g\le2X\) is
\[
               O\bigl(X+X(1+K)\log(2R)+XKR\bigr)=X^{1+o(1)}.
\]
Summing over the list and over \(a,c\), and allowing either prime as the witness, preserves the exponent. The prime number theorem gives order \(X^2/\log^2 X\) ordered distinct prime pairs in the band, so the fraction is at most \(X^{-1+o(1)}\). The proof counts integer solutions to the two congruences and uses no equidistribution of prime pairs in large residue classes. [Shoup, section 5.5](https://www.shoup.net/ntb/ntb-v2_1.pdf)

For a positive test, suppose \(p\equiv3\pmod4\) and \(q=2p-1\) are both prime. Set \(E=(N+1)/4\) and \(h=2E-1=(p-1)(2p+1)/2\). The subgroup densities of \(u^h=1\) are exactly \(1/2\) at \(p\) and \(1/4\) at \(q\). Thus \(\gcd(u^h-1,N)\) splits with probability exactly \(1/2\) for a uniform unit, by independence. Examples include \(N=91,703,1891\). These examples require no conjecture about primes of the form \(2p-1\). The count above identifies the limitation of using this family of exponents across all balanced semiprimes.
