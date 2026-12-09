# How often the quotient blocks and weighted Fermat search find the same pair

Fix a dyadic scale \(R\) and choose three numerical budgets \(H,h,E\) for that entire band. The budgets can vary between bands. Assume \(H\ge128,\ h\ge8,\ E\ge1\) and \(H,h,E=R^{o(1)}\). Among distinct prime pairs \(p,q\in[R,2R)\), define two events.

- \(A\) means that at least one factor belongs to the blocks computed from \(N=pq\) by the rational-slope rule of height \(H\). Their block length is \(T=\lfloor\sqrt R\rfloor\).
- \(B\) means that some true weighted sum \(up+bq\) occurs among the first \(E\) Fermat lifts at some dyadic scale and some coprime odd \(1\le u,b\le h\). Allow either orientation.

Then the proportion of \(B\) that also belongs to \(A\) tends to zero. Consequently the fraction covered by their union is \(\Pr(A)+(1-o(1))\Pr(B)\). This is directional: the two terms can have different orders of magnitude. The setting and proofs of the individual estimates are given in the [quotient-block census](factor-coverage-of-the-rational-slope-blocks.md) and the [weighted Fermat census](prime-pair-coverage-of-weighted-fermat-levels.md).

Write \(P_R\asymp R/\log R\) for the number of primes in the band and \(S\) for the first power of two at least \(2\sqrt{hR/E}\). Thus \(S=R^{1/2+o(1)}\). Put \(\mu=P_R^2 h^2/S\). The weighted Fermat census gives \(\Theta(\mu\log R)\) ordered distinct pairs in \(B\). Each level \(s<S\) individually accounts for \(O(\mu)\), and all successful levels \(s\ge S\) are covered by level \(S\).

Fix one prime \(p\). If the block containing \(p\) is marked then \(|b'q-u'p|\ll HT\) for some \(1\le b'<H\), \(0\le u'\le5b'\). For each \(b',u'\) the interval of possible \(q\)'s has length \(O(HT/b')\). If instead \(q\)'s block is marked then \(|b'p-u'q|\ll HT\). In every nonempty case here \(u'\asymp b'\), since \(p,q\in[R,2R)\) and \(HT=o(R)\). Again the interval has length \(O(HT/b')\). Taking unions, the \(q\)'s for which either block is marked lie in \(O(H^2)\) intervals of total length \(O(H^2T)\). Their dependence on \(p\) is allowed.

At a fixed weighted slope \(u,b\) and level \(s\), a designated hit requires \(s\mid up-bq\). Since \(b\) is odd, all \(q\)'s are in a single residue class modulo \(s\). In the preceding intervals there are at most \(O(H^2(1+T/s))\) such integers, even before imposing primality or the real Fermat gap. Summing over slopes and \(p\), the intersection count at this level, divided by \(\mu\), is bounded by

\[
   O\!\left(\frac{H^2S}{P_R}+
            \frac{H^2\sqrt{h/E}\log R}{s}\right).
\]

Let \(s_0=(H+h+E+\log R)^6\). Then \(s_0=R^{o(1)}\), the first term tends to zero, and the second tends to zero uniformly for \(s\ge s_0\). All dyadics from \(s_0\) through \(S\) contribute \(o(\mu\log R)\) in total. At smaller scales the unrestricted bound \(O(\mu)\) per scale costs only \(O(\mu\log s_0)=o(\mu\log R)\). Dividing by the lower bound for \(B\) proves the claim. The argument counts ordered pairs symmetrically and therefore gives the same statement for distinct semiprimes.

For each candidate level \(k\) at weight \(u,b\), the public integer \(u+bN-k\) is a constant polynomial in the input to the quotient-interval theorem. When \(k=up+bq\) it equals \((p-1)(bq-u)>0\). On that input it is a valid local order multiple at *every* address, including intervals far from either factor. Acquiring all such constants costs the literal number of levels and their bit work. The batched Fermat algorithm has a separate, smaller verification invoice. For subpower slopes and allowances, most of these genuine geometric successes occur on inputs where neither operand lies in a marked address block. This supplies examples using independently acquired Fermat coefficients. A general source using the quotient itself to obtain frequent local hits remains open.
