# Factoring when the two signed residues have few changes between agreement and disagreement

There is a deterministic quarter-exponent algorithm on a promised class of semiprimes. Its input is just \(N\). The promise concerns where two strings of factor bits agree with each other; a single stretch of disagreement can be arbitrarily long. The algorithm does not need those locations as input. This provides a comparison for attempts to learn a useful joint bit pattern from a Fourier measurement. Prior work treats, among other cases, equal least-significant suffixes and recovery given an XOR pattern by binary lifting. [Steinfeld and Zheng](https://users.monash.edu.au/~rste/LSBSRSA.pdf) · [Earlier XOR lifting discussion](https://math.stackexchange.com/questions/2087588/integer-factorization-with-additional-knowledge-of-p-oplus-q)

## Normalize once from the input

For an odd integer \(x\), put \(\sigma(x)=(-1)^{(x-1)/2}\). Write \(N=pq\) for distinct odd primes, \(P=\sigma(p)p\), \(Q=\sigma(q)q\), \(S=\sigma(N)N\). Then \(PQ=S\) and \(P,Q\) are both \(1\bmod4\). Let \(a=1\) when \(S=5\bmod8\) and \(a=5\) otherwise. Write \(X=aP,\ Y=Q,\ T=aS\). The public \(T\) is \(5\bmod8\), and
\[
           XY=T,\qquad v_2(X+Y)=1,\qquad v_2(Y-X)=2.
\]
The two possible starts modulo 8 are \((1,5)\) and \((5,1)\). Take \(k\) so \(2^k>2\sqrt N\), using the smallest such integer, and handle \(k<4\) by trial division. All bit strings of signed integers refer to their standard residues in \([0,2^k)\).

## Which product bit checks a proposed factor bit?

Fix a length-\(k\) XOR pattern \(M\). Discard it unless its low three bits are \(100\) in most-significant-first notation. For either start modulo 8, let \(x\) be the putative residue of \(X\), \(y=x\mathbin{\rm XOR}M\), and test \(xy=T\bmod2^k\).

When bit \(i\ge3\) of \(x\) flips, its integer change is \(d=\pm2^i\). The change of \(y\) is \(\delta_i d\) for \(\delta_i=(-1)^{M_i}\), so
\[
           \Delta(xy)=d(y+\delta_i x+\delta_i d).
\]
The mod-8 start makes the first changed product bit **exactly** \(L_i=i+1\) at an equal bit \(M_i=0\), and \(L_i=i+2\) at a complementary bit \(M_i=1\). This holds for every assignment of the other bits. It permits processing the product bits in increasing order and checking them against the public \(T\).

More explicitly, at product bit \(j<k\), set all as-yet-unassigned \(x\)-bits to zero for a baseline evaluation. Those with \(L_i>j\) cannot change the result at \(j\). Each bit with \(L_i=j\) toggles that result for every setting of the others. Their sole constraint at this step is therefore one parity equation. With no such bit, reject an inconsistent baseline. With one, its value is determined. With two, branch on one bit and determine the other. Two coincide only at a transition \(M_i=1,\ M_{i+1}=0\), reading from low bits to high bits. At most two input bits have \(L_i\ge k\) and can be enumerated at the end. A final product congruence checks the output. This gives at most \(4\cdot2^{t_{10}}\) leaves per mod-8 start, where \(t_{10}\) counts these transitions among the bits at positions \(3,\ldots,k-1\). There are at most \(O(k)\) times as many visited nodes as this bound, since rejected branches never create descendants.

Undo \(a\) modulo \(2^k\) in the \(x\)-coordinate. Test both signs for the residues of \(P\) and \(Q\), restricting to integers in \([2,\sqrt N]\), by gcd with \(N\). The true smaller prime appears there if the mask matches either permissible ordering of the actual factors. This uses no lattice small-root theorem.

## An actual factoring guarantee and its coverage

Enumerate the masks with at most \(r\) changes among their high \(k-3\) bits. There are at most \(2\sum_{j=0}^r\binom{k}{j}\) masks. Together with the decoder this costs
\[
 \operatorname{poly}(\log N)\exp\!\big(O((r+1)\log(ek/(r+1)))\big)
\]
for \(0\le r\le k-3\). Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Whenever for one ordering the number of changes satisfies \((r+1)\log(ek/(r+1))=O(Q_N)\), increasing the run budget until finding a verified divisor factors this input in \(L_N[1/4,O(1)]\). Both starts are included. For instance at \(N=6887\), the public normalization takes \(a=5,k=8\). Trying a constant high-bit pattern already succeeds. The recovered residues include \(157,97\), corresponding to \(5(-71),97\bmod256\).

There is a useful pointwise check on attempts to randomize this promise. Fix any of the factor inputs and multiply both \(X,Y\) by the same uniform \(c\equiv1\bmod4\) modulo \(2^k\). The public product becomes \(c^2T\). Now \(x=cX\) is uniform on \(2^{k-2}\) residues and \(y=Rx\) for the fixed \(R=Y/X=5\bmod8\) in this ring. For a prescribed XOR word \(M\), count the solutions of \(Rx-(x\mathbin{\rm XOR}M)=0\bmod2^k\) by the same bit argument. Flipping bit \(i\) now changes the expression by \((R-\delta_i)d\). Its first changed bit is \(i+2\) when \(M_i=0\) and \(i+1\) when \(M_i=1\). Thus collisions occur only at \(0\to1\) transitions. With the two starting residues and two tail bits,
\[
       \Pr_c[(cX)\mathbin{\rm XOR}(cY)=M]
           \le \min(1,2^{-k+t_{01}+5}).
\]
In particular even an arbitrary word has probability at most \(2^{-k/2+O(1)}\), and a few-run word has a stronger bound. A fixed pre-draw library of \(L_N[1/4,O(1)]\) words and as many uniform dilation attempts still has negligible success on this matching event. Purposefully choosing a dilation from arithmetic information about \(N\) is a different possibility.

The guaranteed input class is also sparse among balanced pairs for the stated multiplier \(a\in\{1,5\}\). For fixed prime \(p\in[U,2U)\), either choice of \(a\), and a fixed word, \(aP\) determines \(Q\bmod 2^k\). Each such residue gives only constantly many possible \(q\in[U,2U)\), since \(2^k\asymp U\). Allowing both orderings changes only a constant in the count, by invertibility of \(a\), and \(k\) has only constantly many values on this interval of inputs. For a budget covering \(\exp(O(Q_N))\) words, the proportion among distinct prime pairs in this range is at most \(U^{-1+o(1)}\), by the prime number theorem. This is a coverage bound for the promised mask match. It makes no assertion about additional factors a search might discover from other candidates.

One can allow the search library itself to depend on the product residue. For each \(S\bmod2^k\), permit up to \(2^b\) advice values. Each value selects a library of normalized odd multipliers and XOR words, with \(a=1\bmod4,\ aS=5\bmod8\) and total \(\sum_{(a,M)}2^{t_{10}(M)}\le W\) per library. The multiplier's numerical size is unrestricted here. For fixed \(S\bmod2^k\), advice and library entry, the bit argument gives at most \(8\cdot2^{t_{10}(M)}\) possible ordered residue pairs. Inverting \(a\) and testing the signs gives \(O(1)\) actual prime pairs per residue pair in \([U,2U)^2\). Summing over \(O(U)\) possible product residues and constantly many \(k\) bounds coverage by
\[
            O\!\left(\min\{1,\ 2^b W(\log U)^2/U\}\right)
\]
as a fraction of all ordered distinct prime pairs in this interval. In particular \(b=O(Q_N)\) and \(W=\exp(O(Q_N))\) still give \(U^{-1+o(1)}\). This bound permits using those advice bits to choose a multiplier after seeing the input. A selection rule depending freely on the rest of \(N\) can exceed the advice budget.

Exact enumeration checked the decoder against all residues for 21,844 combinations of bit depth, word, and normalized product modulo \(2^k\) at \(4\le k\le10\). It also checked the common-dilation upper bound for 9,352 nonempty fixed-ratio mask counts and recovered both factors of the example from \(N\).
