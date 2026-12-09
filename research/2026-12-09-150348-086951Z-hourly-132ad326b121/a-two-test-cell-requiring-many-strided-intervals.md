# A two-test cell requiring many single strided intervals

Let \([x]_n\) be the least nonnegative residue. A single strided interval is a set \(J=\{z\bmod n:[az+c]_n\in I\}\), where \(I\) is a cyclic interval. Both the stride \(a\) and the offset \(c\) may be chosen separately for each member of a cover, with no unit assumption. Its uniform mass is \(|J|/n\), which accounts for the reachable residue classes when the stride is a nonunit.

For every sufficiently large \(n\) there is a cell \(E\) defined by two public interval tests, with uniform mass \(b=3\ell^2/n\) and \(\ell=\lfloor\lfloor\sqrt n\rfloor^{1/4}\rfloor\), for which the following holds. Covering even a fraction \(\gamma\) of its sites with single strided intervals of total mass at most \(b\operatorname{poly}(\log n)\) requires at least \(\gamma\ell\) intervals, for each fixed polynomial and sufficiently large \(n\). Conversely, \(\ell\) ordinary intervals cover it exactly and have total mass \(b\). This counts geometry at the uniform leaf proposal used in [joint interval decisions on one squared replica lag](fixed-depth-joint-interval-decisions-of-a-squared-replica-lag.md). The construction and sumset argument arose in discussion with ROOT.

## An exact row description

Put \(K=\lfloor\sqrt n\rfloor\) and \(\delta=n-K^2\in[0,2K]\). More generally let \(\ell\ge1\) be any integer with \(10\ell\le K\), and use the cell
\[
     E=\{0\le z<K\ell:\ 3K\ell\le[Kz]_n<6K\ell\}.
\]
Write \(z=i+Kr\) with \(0\le i<K\), \(0\le r<\ell\). Then \(Kz\equiv Ki-\delta r\bmod n\). The unwrapped value is less than \(n\), and a negative value wraps to at least \(n-2K\ell>6K\ell\). Thus row \(r\) contains precisely the \(3\ell\) consecutive integers \(i\) starting at \(3\ell+\lceil\delta r/K\rceil\). All are in \([3\ell,8\ell)\subset[0,K)\). This gives the cardinality and the explicit disjoint cover by \(\ell\) ordinary intervals. Both tests and all endpoints use only the written modulus.

## What one interval can contain

For \(t\ge1\) let \(tJ\) denote the set of sums of \(t\) members of \(J\) modulo \(n\). Every such interval satisfies \(|tJ|\le t|J|\). Indeed, put \(g=(a,n)\). The map \(z\mapsto az\) has fibers of size \(g\) and cyclic image of order \(n/g\). Intersecting \(I-c\) with that image selects consecutive sites in its cyclic order, say \(u=|J|/g\) of them. If \(u>0\) their \(t\)-fold sums occupy at most \(t(u-1)+1\) image sites, even when the arc wraps. Multiplying by \(g\) proves the bound. It also holds for the empty set and for stride zero.

Set \(t=\lfloor K/(10\ell)\rfloor\). If \(J\cap E\) contains three noncollinear points in the integer \((i,r)\) coordinates, their sums with three nonnegative multiplicities adding to \(t\) give \(\binom{t+2}{2}\) distinct integer pairs, by affine independence. All remain distinct after applying \((i,r)\mapsto i+Kr\bmod n\). Indeed differences \((v,w)\) of these sums satisfy \(|v|<5t\ell<K\), \(|w|<t\ell\), and \(|v+Kw|<(K+5)t\ell<n\). Congruence to zero therefore implies \(v+Kw=0\), then \(v=w=0\). As a result,
\[
                 |J|\ \ge\ \binom{t+2}{2}/t\ >\ t/2
\]
whenever those three points exist. Every \(J\) of size at most \(t/2\) meets \(E\) on at most one line. A horizontal line contains \(3\ell\) sites of \(E\), and any other line contains at most one per row, hence at most \(\ell\).

If \(k\) intervals have total uniform mass at most \(t/(2n)\), their union consequently meets at most \(3k\ell\) sites of \(E\). Reaching a fraction \(\gamma\) of the \(3\ell^2\) sites forces \(k\ge\gamma\ell\). At \(\ell=\lfloor K^{1/4}\rfloor\asymp n^{1/8}\), the ratio of the allowed mass \(t/(2n)\) to \(b\) is \(t/(6\ell^2)\asymp n^{1/8}\), proving the stated result. Thus the obstruction persists under polylogarithmic enlargement of the cover mass and under omission of a fixed fraction of sites.

The same example has unit tested strides for every prime \(n\). It also has unit tested strides on odd moduli with arbitrarily many distinct prime factors. Take \(n=K^2+1\) with even \(K\). Both \(K\) and \(K-1\) are coprime to \(n\). To obtain at least \(h\) prime bases, choose \(h\) distinct odd primes at which \(-1\) has a square root and prescribe those roots for \(K\) by CRT along with even parity. Infinitely many such primes exist because a prime dividing \(1+(2\prod p)^2\) supplies another outside any finite list. The lower bound concerns total uniform cover mass and the number of single-test pieces. A different sampler can exploit the defining two-test geometry directly, and probabilities under an arithmetic target law depend on that law's density inside the cell.
