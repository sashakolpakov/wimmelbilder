# Exact timestamp residues from sums of clipped waiting times

Let \(n=pq\) for distinct odd primes \(p<q\), let \(s=\lceil\sqrt n\rceil\), and fix \(k\ge2\) and \(J=ks\). A uniform divisor of \(n\) selects one of four grid sizes \(B=1,p-1,q-1,(p-1)(q-1)\). Each subsequent independent draw gives zero with probability \(1/B\). Write \(T_k\) for the time of the \(k\)-th zero. We sample one miss symbol if \(T_k>J\) and the full residue \(T_k\bmod M\) on a hit. A returned residue can be retained for any later functions of that same residue. [Menon grids and the central hitting time](a-fixed-binary-digit-of-a-central-menon-hitting-time.md)

Suppose the input includes a valid integer lower bound \(2\le P\le p\). It always permits \(P=2\). For an integer \(r\ge4\) define \(u=\max(1,\lfloor k/r\rfloor)\). For any written \(M\ge1\) satisfying
\[
                   32 M\le(P-1)\sqrt u ,
\]
the expected bit cost is
\[
 \operatorname{poly}(r,\log(2n),\log(2k),\log(2M))
 \left(1+\frac{\sqrt n}{k}+2^{-r}\sqrt n\right).
\]
Taking \(r=\lceil\log_2(2n)\rceil+4\) gives polynomial expected work for \(k\ge\sqrt n\). In particular, under a fixed balance bound \(q\le R p\), one can use \(P=\max(2,\lfloor\sqrt{n/R}\rfloor)\). For \(k\) of order \(n\) this allows all periods through a sufficiently small constant times \(n/\sqrt{\log n}\), with the constant depending on \(R\). The comparison with a larger-period target concerns the period \(M\) itself. A collection of divisors of a common \(M\) can be read from the same record.

## Resolving grid sizes close to the central threshold

If \(k\le 4r^2\) or \(s\le32\), ordinary trial division already satisfies the bound. Otherwise put \(g=\lceil128 r s/\lfloor\sqrt k\rfloor\rceil+8\). If \(g>s/2\), either \(s\) is bounded or \(k=O(r^2)\), so the same direct method applies. With known factors every role is sampled by a binary-sized binomial count followed, on a hit, by hypergeometric splits to locate the success. [Count and position sampling](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

For \(g\le s/2\), let \(D=s-g\). Check every integer \(v\) from \(\lceil2\sqrt n\rceil\) to \(\lfloor D+n/D\rfloor\) for a square discriminant \(v^2-4n\) and integral factors. There are at most \(2+(\sqrt n-D)^2/D=O(1+r^2s/k)\) tests. If \(p\ge D\), decreasing monotonicity of \(x+n/x\) on \([D,\sqrt n]\) puts \(p+q\) inside the range. Upon an unsuccessful scan,
\[
    p<D,\qquad q>(s-1)^2/(s-g)\ge s+g-2 .
\]
The small-prime grid therefore has \(B\le s-g\). The other two nondeterministic grids have \(B\ge s+g/2\). Choose the role with fair bits. The size-one grid always returns \(k\bmod M\).

## Finding a uniform residue inside one waiting time

For the smaller-prime role write \(k=c_1+\cdots+c_r\) with summands equal to \(\lfloor k/r\rfloor\) or \(\lceil k/r\rceil\). The independent waits \(T^{(i)}\) for these successive groups of successes sum to the original \(T_k\). Each \(c_i\ge k/(2r)\). For a single group with \(c=c_i\), its probability of going beyond \(cs\) is a lower tail of \(\operatorname{Bin}(cs,1/B)\). The multiplicative Chernoff inequality gives
\[
   \Pr(T^{(i)}>cs)\le \exp[-c(s-B)^2/(2Bs)]
       \le \exp[-kg^2/(4rs^2)]\le2^{-4r}.
\]
For a role with \(B\ge s+g/2\), the full hit has probability at most
\[
 \exp[-k(\log(B/s)-1+s/B)]\le
 \exp[-k(1-s/B)^2/2]\le2^{-4r}.
\]
Here \(1-s/B\ge g/(3s)\), and \(g\ge128rs/\sqrt k\).

Let \(f(t)\) be the probability mass of \(T^{(i)}=t\), cropped to the integer interval \([c,cs]\) by setting it to zero outside. Partition the integers into aligned blocks of length \(M\). When the actual time is in the crop and its block minimum is \(a\), set a flag with probability \(a/f(t)\). Take the flag to be zero outside the crop. Conditional on a flag, each contributing block supplies the same mass to all its \(M\) residues. The cropped mass left unflagged is bounded by \(M\) times the total variation of the mass sequence, meaning the sum of its absolute successive differences. Indeed the residual at each site is at most the sum of absolute differences within its block. The cropped negative-binomial mass is unimodal and has total variation at most twice its peak. Fourier inversion for the sum of \(c\) geometric variables gives peak at most \(2/(B\sqrt c)\) for \(c\ge2\). [Point-mass bound](periodic-residues-of-a-central-menon-hitting-time.md#sampling-the-hit-and-bounding-a-point-mass)

Thus the probability of a flag is at least \(1-2^{-4r}-4M/(B\sqrt c)\ge1/2\). Use independent flags for all groups. Let \(G\) be the event that every time is in its crop and some group is flagged. Its failure probability is at most \(r2^{-4r}+2^{-r}\). On \(G\) the total time is at most \(ks\). Conditional on the full list of crop and flag indicators, the groups are independent. The first flagged group has uniform residue and gives the sum a uniform residue modulo \(M\). This proves the statement after conditioning on \(G\) alone, even though times and flags within each group are dependent.

## Implementing the rare correction

For the smaller-prime role use a uniform residue as the ordinary output law and define an exception by \(G^c\). For either larger grid use the miss symbol as the ordinary output and define an exception by a hit. In each case the actual law is the ordinary law with weight \(1-e\) and the physical output conditional on an exception with weight \(e\), where \(e\le 2^{1-r}\). The generation of the ordinary output requires only the chosen role.

Open an independent gate of probability \(\eta=2^{2-r}\). On its closure use the ordinary output. On opening, factor \(n\) by trial division. With the factors available we can sample a fresh true record and its exception indicator in polynomial expected bit work. For the small-prime role sample every group time through \(J\), using a common symbol above \(J\) for each group, so that a failed individual crop can still give a hit for the full sum. The resulting times and group flags give both the label and the exception. The minimum of the cropped mass on a block touching a zero is zero. Otherwise its minimum is the smaller endpoint mass. Compute the two endpoint-to-site ratios with clipped exponentials of differences of log-factorials and log-probabilities, taking their minimum with one. Comparing to an independent uniform tape pays polynomial expected precision in the binary lengths of the inputs. In particular an extremely small point probability does not require its reciprocal to be represented in fixed point. [Binary-size mass evaluation](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

On the open gate use fresh exception coins in the fixed-gap linear Bernoulli factory with multiplier \(1/\eta\), giving success probability \(e/\eta\le1/2\). Its expected number of exception simulations is \(O(1/\eta)\), and the auxiliary bit work has the same bound times a polynomial in the written lengths and \(r\). On a factory failure use the ordinary law. On success simulate fresh physical records until an exception and return its true label. This last loop is entered with unconditional probability exactly \(e\), which pays its \(1/e\) expected trials whenever \(e>0\). At \(e=0\) the loop is never entered. The factorization is required only on the gate and costs \(O(\sqrt n)\) trials there. This proves the claimed cost and distribution. [Linear factory with bit-work implementation](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)
