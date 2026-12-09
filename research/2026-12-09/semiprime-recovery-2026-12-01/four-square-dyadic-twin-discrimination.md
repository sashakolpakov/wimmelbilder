# Dyadic labels for four-square partners

Let \(N=pq\) be odd and squarefree, \(p,q\) distinct primes. Write \(S_L\) for the signed, ordered integral quaternions of norm \(L\), and \(\bar x\) for quaternion conjugation. A twin of \(x\) has the same norm and is perpendicular to \(x\) over the integers. We use the [exact shell sampler, twin classification and mixed-line gcd test](uniform-four-square-and-orthogonal-twins.md), including the uniform distribution on \(S_N\). For squarefree odd \(L\) the same ideal argument gives \(|S_L|=8\prod_{\ell\mid L}(\ell+1)\). For a fixed ordered split \(L=D E\), multiplication of uniform independent \(\gamma\in S_D,\delta\in S_E\) is uniform on \(S_L\), since each product has eight such ordered factorizations. The [known-cofactor extension](four-square-known-cofactor-automorphisms.md) supplies the expected polynomial bit cost for the enlarged shells used below. Hidden prime factors are used in the counting proofs.

## A perfectly discriminating set of six labels on Blum inputs

Use the Lipschitz integer quaternion ring modulo four. Its unit group has size 128: precisely the reductions of odd norm are units. Norm modulo eight is well-defined on this group, multiplicative, and onto the four odd residue classes. For any \(\ell\equiv3\bmod4\), a vector of norm \(\ell\) has exactly three odd coordinates. Its unique even coordinate is \(0\bmod4\) when \(\ell\equiv3\bmod8\) and \(2\bmod4\) when \(\ell\equiv7\bmod8\). The position of that coordinate and the three odd residues give \(4\cdot 2^3=32\) possibilities, all equally frequent by signed coordinate permutations. These constitute the whole norm coset. Consequently, whenever \(L\) is odd squarefree and has at least one prime factor \(3\bmod4\), a uniform element of \(S_L\) is exactly uniform modulo four on the 32 residues of norm \(L\bmod8\): a uniform coset element times an independent element of fixed norm coset has uniform product on the product coset.

For \(L\equiv1\bmod4\), fix \(\alpha\in S_L\). Give a twin \(\beta\) its public label \(u=\beta\alpha^{-1}\bmod4\). Let
\[
 \mathcal B=\{(\pm1,2,2),(2,\pm1,2),(2,2,\pm1)\}
\]
in the three pure coordinates, with scalar part zero. These six labels have norm one modulo eight. In a twin factorization \(\alpha=\gamma\delta,\ \beta=\gamma\epsilon\delta\), with \(\epsilon\in\{\pm i,\pm j,\pm k\}\), the label is \(\gamma\epsilon\bar\gamma/\|\gamma\|^2\). The scalar part vanishes. For \(\epsilon=i\) and \(\gamma=(a,b,c,d)\), the three numerators are \(a^2+b^2-c^2-d^2,\ 2(bc+ad),\ 2(bd-ac)\). If the norm is \(3\bmod4\), both sums in parentheses are odd and the first coordinate is odd. Varying \(\epsilon\) hits each of the six labels once. If the norm is \(1\bmod4\), there is one odd coordinate, both parentheses are even, and the six labels instead are the six signed coordinate units. This calculation only uses odd norm and remains valid for composite factor norms.

For Blum \(N\), take \(L=N\). The splits with \(D=1,N\) give the obvious left and right twins and their labels are signed coordinate units. At each hidden prime every pure coordinate unit has no eigenline since \(-1\) is nonsquare. All six twins from \(D=p\) are strict mixed twins and all six from \(D=q\) are strict mixed twins with the opposite local pattern. They are pairwise distinct across those splits. Each label in \(\mathcal B\) therefore contains exactly two twins, one from each hidden factor ordering; every twin with such a label yields a proper factor of \(N\).

This is an executable sampling statement. Even for fixed \(\alpha\), rejection from an independent uniform \(\beta\in S_N\) hits any one prescribed class \(u\alpha,\ u\in\mathcal B\), in exactly 32 expected proposals. The union of the six classes costs \(16/3\) expected proposals. The sampled point is uniform in the requested set. In either case the probability that it is an integral twin and reveals a factor is exactly \(64/|S_N|=8/((p+1)(q+1))\). The six local labels distinguish successful partners from failed ones once perpendicularity holds. They leave two true partners to find in each requested class.

## Constant-size public cofactors for all odd semiprimes

Trial-divide \(2,3,7\). For the remaining inputs set \(H=21\) when \(N\equiv1\bmod4\) and \(H=3\) when \(N\equiv3\bmod4\). Write \(L=NH\). Then \(L\) is squarefree, \(L\equiv1\bmod4\), and \(3\mid L\). Given uniform \(\alpha\in S_L\), sample an independent shell point conditioned on its label belonging to \(\mathcal B\) as above. Test orthogonality and test both quaternion-coordinate gcds against \(N\).

For the counting proof take \(D=p\) if \(p\equiv3\bmod4\), and \(D=3p\) otherwise. Then both \(D,L/D\) are \(3\bmod4\) and they put \(p,q\) on opposite sides. Each ordering gives six distinct twins in the six target classes. For fixed ordering, all six share the required local line at each prime. The complementary line is also shared only if the relevant coordinate unit preserves a certain line over the residue field. Each of \(p,q\) can exclude at most one of the three axes, because distinct axes anticommute. Thus at least one axis, with both signs, is strict at both primes. The two orderings supply at least four distinct successful twins per \(\alpha\), with opposite strict mixed patterns. Other retained twins are checked by computing the gcds. Only on Blum \(N\) with \(L=N\) do we assert the preceding exact classification.

The total number of twins per \(\alpha\) is at most \(6\cdot2^{\omega(L)}\le96\), by the twin classification and uniqueness of a norm-\(D\) divisor up to units. Therefore the probability of passing orthogonality and returning a proper factor, after sampling in the union of the six classes, is between \(4\cdot32/(6|S_L|)\) and \(96\cdot32/(6|S_L|)\), uniformly in \(\alpha\). This gives an actual \(\Theta(1/N)\) conditional admission on every such input with constant expected rejection overhead. Any optional early gcd exits in the shell sampler are outside these probabilities; using the exact rejection-only reference law suffices.

## How much fine dyadic conditioning can buy

Here \(m=2^a\), \(a\ge2\), is the local precision and \(L\) is the shell norm. Norm modulo \(2m\) is well-defined and multiplicative on the unit group of the quaternion ring modulo \(m\). This group has \(m^4/2\) elements because half the parity patterns give odd norm. The norm map is onto the order-\(m\) group of odd classes modulo \(2m\), since every odd positive integer is a sum of four integer squares. There are therefore exactly \(m^3/2\) possible residues of the required norm locally. Some of their integral shell cells \(S_c=\{\beta\in S_L:\beta\equiv c\bmod m\}\) can be empty.

Let \(T\) bound the number of relevant partners of each \(\alpha\) and, symmetrically, the number of original \(\alpha\) for any retained \(\beta\). Use \(T=12\) for successful twins on Blum \(L=N\) and \(T=96\) for the helper construction. For a uniform original \(\alpha\), allow the cell \(c\) to be selected using any information about \(\alpha\). Grant for free an exact uniform draw from \(S_c\), with an empty request a failure. Ignoring the probability of selecting the right cell bounds the overall success by
\[
 \frac1{|S_L|}\sum_{\beta\in S_L}
 \frac{\#\{\alpha:\ \beta\text{ is a relevant twin of }\alpha\}}
 {|S_{[\beta]}|}
 \le \frac{T m^3}{2|S_L|}.
\]
The same argument covers an arbitrary mixture of cells. Coarser dyadic cells are mixtures of the finest nonempty ones under uniform sampling. For modulus at most \(N^{o(1)}\), each such proposal therefore has success at most \(N^{-1+o(1)}\). Larger moduli still have short binary descriptions.

Consider a specific proposal that works at unrestricted precision. Lift the six labels uniformly to the set of pure \(u\bmod m\) with norm one modulo \(2m\). One dyadic step gives each current label four lifts: for one of the three coordinates the entry is odd, hence the next norm bit is a nonconstant linear function of the three new bits. Thus the number of lifts is
\[
 K_m=6\cdot4^{a-2}=3m^2/8,
\]
and uniform local sampling takes \(O(a)\) random bits and polynomial bit operations. Next request one uniform shell draw in class \(u\alpha\bmod m\), granting it free and treating an empty cell as failure. Multiplication by \(\alpha\) is invertible modulo \(m\). For fixed \(\alpha\), at most \(T\) distinct requests can contain a true twin. Moreover, in the preceding double count every eligible pair now has cell-choice probability at most \(1/K_m\). Consequently
\[
 \Pr(\text{relevant twin})
 \le \min\!\left\{\frac{8T}{3m^2},
                   \frac{4Tm}{3|S_L|}\right\}
 \ll |S_L|^{-2/3}=O(N^{-2/3})
\]
at every precision. The bound also holds, with a changed constant, when the precision is chosen from \(\alpha\): above \(m=|S_L|^{1/3}\) use the first, pointwise bound. Below the cutoff, apply the unconditional double-count upper to each dyadic precision and sum the geometric series. Repeating requests with the original uniform \(\alpha\) and counting all proposals admits the corresponding union bound; at each precision the proof still bounds the joint success of a fresh uniform-label proposal on any subset of the original histories. Conditioning labels on occupancy without charging rejected attempts changes this policy.

This last result is confined to uniform local lifts and uniform selection within each proposed nonempty cell. It allows arbitrary precision and even waives the cost of the second step. A choice of high-precision labels tied to additional arithmetic information about the current input, or a different within-cell law, would require a new acquisition and success proof. Sardari's [strong-approximation algorithm](https://arxiv.org/abs/1703.02709) assumes integer factoring and an additional conjecture for its restricted four-square congruence problem, so it supplies no unconditional high-precision sampler here.
