# Random intervals of positive binomial divisibility with a certified first site

Let \(n\ge2,\ L=\lceil\log_2(n+1)\rceil,\ M=2^{300L}\), and write \(B_n(x)=[n\mid\binom{2x}{x}]\). Choose \(U\) uniformly in \([2^{603L},2^{603L+1})\) and put \(P=nU-1\). Then \(B_n(P)=1\) deterministically, and
\[
 \Pr[\,B_n(P+i)=1\ \text{for all integers }0\le i<M\,]\ge1-4e^{-59}.
 \tag{1}
\]
The proposed interval costs polynomial bit work and uses linear-bit addresses. Its first site is certified because \(\binom{2P}{P}/(P+1)\) is a Catalan integer.

For \(p^a\parallel n\) put \(b=\log_p n,\ e=\lceil\log_p M\rceil,\ k=\lceil300b\rceil\). Here \(e\ge a\) and \(p^{e+k}\le p^2 M n^{300}\le2^{602L}\). The density of \(U\bmod p^{e+k-a}\) is at most twice uniform. Multiplication by the unit \(n/p^a\) preserves this bound. Thus \(P\bmod p^{e+k}\) has at most twice the uniform density on its fiber \(-1\bmod p^a\). Each possible value of the high block \(v=\lfloor P/p^e\rfloor\bmod p^k\) has exactly \(p^{e-a}\) lifts in that fiber. Both \(v\) and \(v+1\bmod p^k\) have density at most twice uniform on the full high-block grid.

Under uniform residues the number of base-\(p\) digits strictly above \((p-1)/2\) is binomial with success probability at least \(1/3\). Since \(a/k\le1/300\), the probability that either high block has fewer than \(a\) such digits is at most \(4e^{-k/5}\) by Hoeffding's inequality. Throughout the entire interval the high block is one of those two values, since \(M\le p^e\). Each strictly high digit forces an outgoing carry in doubling. The factorial valuation formula counts those carries including any additional ones. Hence passing both block tests gives divisibility by \(p^a\) simultaneously for all \(i\) in (1). Sum over primes using \(e^{-k/5}\le e^{-60b}\le e^{-59}/b\) and \(\sum_{p\mid n}1/b\le1\). This includes \(p=2\). Given the factors, the block tests give an efficiently checkable sufficient certificate.

## A reduction using two intervals of equal length

A sufficient local operation for factorization is to sample a uniform positive address from two disjoint ordinary intervals of equal length, drawn as specified below. One interval starts at the certified address \(P\). All endpoints have \(O(L)\) bits. Each attempt uses a fresh \(P\) and shares it throughout that attempt. The operation may be offered only on the random windows used here, allowing repeated independent draws at each such window.

Draw the public \(s,r,z\) in the unsigned-distance construction. Put \(W=2^s,\ H=2^r,\ 0\le z<W\) and \(I=\{(z+u)\bmod W:0\le u<H\}\). Each endpoint in \(I\) has the same number of offset representatives. Split \(I\) into at most two disjoint ordinary intervals \(C\) at the cyclic seam, using \([0,W)\) alone when \(H\ge W\). For each of two slots, independently select one piece with probability \(|C|/|I|\). Query a local sampler for a uniform positive address in
\[
                               C\ \cup\ [P,P+|C|).
\]
Every query is nonempty, whether or not (1) holds at the chosen \(P\). The required mean cost is over the public anchor, window, piece selection and sampler randomness.

On the event in (1), for a piece with positive fraction \(f_C\) the local result lands in \(C\) with probability \(\rho_C=f_C/(1+f_C)\le1/2\). In that event lift the uniform positive residue to a uniform representative offset \(u\) with \((z+u)\bmod W\) equal to the residue. The multiplicities are one for \(H<W\) and \(H/W\) for \(H\ge W\).

For one slot draw \(k\) uniformly from \(1,\ldots,J\). Require \(k\) successive local results in \(C\), keeping the first offset. Its success probability conditional on the piece is
\[
                 J^{-1}\sum_{k=1}^J\rho_C^k=f_C(1-\rho_C^J)/J .
\]
Given the original window the subprobability assigned to each positive offset is therefore \((1-\rho_C^J)/(JH)\), using the piece containing its endpoint. Use two independent slots and report the unsigned master-grid distance if both succeed. Apart from the common factor \(J^{-2}\), each positive ordered pair's original weight is multiplied by a number in \([(1-2^{-J})^2,1]\). Normalizing changes total variation by \(O(2^{-J})\), including after folding the lag. Choose \(J=O(\log(L+2))\) with a sufficiently large absolute multiplier for the receiver's tolerance. [Unsigned distance law and factor recovery](factoring-from-unsigned-lags-of-binomial-divisibility-pairs.md)

Use a fixed polynomial number of public windows per attempt. At a good anchor the per-window probability of a usable pair is at least \((1-2^{-J})^2/(2S J^2)\), where \(S=300L+1\), since the proposal probability of two positive endpoint bits is at least \(1/(2S)\). A polynomial-size batch supplies the required bank size with probability at least \(15/16\) by the binomial tail bound. Conditional on the count the accepted distances have the independent normalized output law. Feed the required number to the capped tree search. Use the same caps at every anchor, and accept only verified factors.

Each window uses at most \(2J\) local draws. Preassigning the windows and their two piece choices bounds the unconditional expected work per pass by \(\operatorname{poly}(L)(1+\mu_n)\) with \(\mu_n\) the mean cost of a fresh local draw on the stated distribution. This uses linearity and independent fresh calls, allowing anchor quality and cost to be correlated. Good anchors give constant success probability. Fresh attempts and recursion give complete factorization with the stated polynomial overhead per split. Sharing the anchor permits the constant failure probability in (1) while retaining inverse-polynomial accuracy for the bank on good anchors. Constructing the local positive-address sampler on these random pairs of intervals at quarter-exponent cost remains open.
