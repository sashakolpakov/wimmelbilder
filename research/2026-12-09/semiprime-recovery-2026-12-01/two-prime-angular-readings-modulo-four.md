# A modulo-four angular reading with both prime rows present

Let \(N=pq\) be a product of distinct odd primes. At the half-input carrier \(c=(N-1)/2\), enlarge the spatial window to \(2\le h\le H=N-1\) and take \(B=16H+1\) phases. The observable is the residue \(k\bmod4\) of the angular frequency drawn from normalized power over that window.

* If \(N\equiv3,5\pmod8\), this observable has an exact classical sampler of expected bit cost polynomial in \(\log N\). There are also separate exact readings for the two publicly specified sets of rows \((2/h)=+1\) and \((2/h)=-1\), using only odd rows in each set.
* If \(N\equiv1,7\pmod8\), knowing whether \(2\) is a square modulo \(N\) gives an exact sampler at the same cost. Conversely, independent draws of \(k\bmod4\), each within total variation \(1/100\) of the unfiltered law, decide that question with constant advantage. The decision here is for the fixed base \(2\).

The window contains both proper prime divisors whatever their ratio. At height \(\lfloor\sqrt N\rfloor\) only the smaller one is present. On the first branch its class modulo eight up to sign specifies which of the two row sets contains it. The exact equal-weight prime-row proposal has a small bias whose sign identifies that ordering. For \(5\le p<q\) the bias magnitude lies between \((q-p)/(6N)\) and \((q-p)/N\). Extracting the ordering within the target work remains open. [Exact expectation and cost for independent sign readings](exact-ordering-signal-in-the-two-prime-reading.md)

## Normalizing the enlarged window

Use the earlier bank with row power multiplier \(h/(h-1)\). In the original notation \(Q_h(v)=B^{-1}\sum_{b=1}^{B}c_h(bN-v)\), with \(c_h\) the Ramanujan sum. The unnormalized mass of row \(h\) and angular residue \(v\bmod h\) is \(\lvert Q_h(v-c)\rvert^2/(h(h-1))\). Every prime divisor row has total mass one. The total mass \(S\) of retained rows \(h\nmid N\) is at most \(2\zeta(2)H^2/(3B^2)<\zeta(2)/384\), by the geometric-series bound, including rows that share one prime factor with \(N\). A public row restriction only decreases this upper bound. [Row powers and geometric-series estimate](an-angular-factor-label-for-all-factor-ratios.md)

Let \(t\) be the known number of retained divisor rows. It is two in the full window and one in each restricted window above. Use the existing rejection sampler with envelope \(E=2(1+\lceil\log_2(2H)\rceil)^2\). Choose the divisor proposal with probability \(t/(t+E)\), returning a draw from the equally weighted mixture of the \(t\) prime-row laws. Otherwise draw a uniform factored \(h\in[2,H]\) and uniform \(v\bmod h\), rejecting excluded rows and rows dividing \(N\). Accept with probability
\[
        \frac{(H-1)|Q_h(v-c)|^2}{E(h-1)}.
\]
On acceptance draw the usual squared-sinc lift of \(v\) and apply the observable. On rejection restart. Each allowed background pair receives exactly its unnormalized mass divided by \(t+E\), and the overall acceptance probability is \((t+S)/(t+E)\). The previous bound on the coin, the finite divisor formula for \(BQ_h\), and the expected bit cost of the factored row and its lift apply with this \(H\). This construction accounts for the different normalizing constants of different masks. [Full background proposal and its cost](exact-coarse-angular-readings-at-the-half-input-shift.md)

## Drawing the prime-row contribution

At a divisor row \(r\in\{p,q\}\), the central angular residue has probability \(1-1/r\). On it \(2k+1=Jr\), with signed odd \(J\) of law \(w_r(j)=4\cos^2(\pi/(2r))/(\pi^2(j-1/r)^2)\). The symmetric reference law is \(w_0(j)=4/(\pi^2j^2)\). If an odd representative \(a\equiv\pm r\pmod8\) is available, \((Ja-1)/2\bmod4\) under \(w_0\) has exactly the reference distribution for the prime row. [Half-input correction sampler](exact-coarse-angular-readings-at-the-half-input-shift.md)

Here one can use an **unordered multiset** of the \(t\) sign classes. Probe each dyadic shell in \([2,H]\) at up to four distinct uniform integers, exactly as in the one-row correction. A hit is any retained divisor. When there is no hit, choose one of the supplied \(t\) classes uniformly with multiplicity and use its reference distribution. When there is a hit, the two prime factors are known from division. Compute the hit probability \(\beta\) as one minus the product of the probabilities of missing every retained divisor in each shell. For a shell of length \(L\) holding \(u\) retained divisors and \(v=\min(4,L)\) probes, that miss probability is \(\binom{L-u}{v}/\binom L v\), with zero numerator when \(L-u<v\). All shells use independent coins.

For each retained \(r\), its shell length is at most \(r\). Hence \(\beta=1\) or \(\beta\ge 4/r\). On a hit choose \(r\) uniformly among the retained divisor rows. Apply the previous one-row correction for that \(r\) with this common \(\beta\). In particular its complementary-residue branch has conditional probability \(1/(r\beta)\). The remaining central reference weights to add are
\[
              (1-1/r)w_r(j)-(1-\beta)w_0(j).
\]
The earlier pointwise bounds, nonnegativity and constant mean acceptance apply for every such \(\beta\). Adding the no-hit and hit distributions, then summing over \(r\) with weight \(1/t\), gives precisely the required mixture. The no-hit branch needs no association between an individual prime and a supplied class. There are \(O(\log N)\) probes and the precision bounds on the correction use \(O(\log N)\) overhead bits.

For \(N\equiv3,5\pmod8\), the Jacobi symbol \((2/N)=-1\). One divisor lies in \(\{\pm1\}\bmod8\) and one lies in \(\{\pm3\}\bmod8\). This gives the multiset and also the representative for each of the separately specified row sets. For \(N\equiv1,7\pmod8\), both divisors have the same sign. By the Chinese remainder theorem that sign is \(+1\) precisely if \(2\) is a square modulo \(N\). The decision therefore gives the multiset on this branch as well.

Conversely, \((2/(2k+1))\) is determined by \(k\bmod4\), with the usual even character modulo eight evaluated on signed odd integers. In either prime row, \(J=1,-1\) in the central residue have combined conditional probability at least \(8/\pi^2\). When the two primes have a common sign, the full probability that the reported sign equals it is at least
\[
          \frac{2}{2+S}\,\frac23\,\frac{8}{\pi^2}>0.53 .
\]
A total variation error of \(1/100\) leaves success greater than \(0.52\). Independent repetitions recover the sign with error \(\delta\) in \(O(\log(2/\delta))\) draws. This conclusion gives neither a residuosity decision procedure from \(N\) alone nor a running-time lower bound.

## A second character at a prime specified by the first

More generally, take a positive unit \(d\bmod N\) of Jacobi symbol \(-1\). Among the odd rows keep those with \((d/h)=\sigma\), where \(\sigma\) is \(+1\) or \(-1\). There is exactly one divisor row \(r\). For any positive unit \(x\bmod N\), consider the even character reading \((x/(2k+1))\), using the Kronecker convention at negative odd denominators. Given the sign \((x/r)\), its reference output is \((x/r)(x/J)\). This gives exact sampling by the same correction with \(t=1\). Conversely the true sign is reported with probability greater than \(0.53\), since \(|2k+1|=r\) with at least that probability on this bank. This test permits zero character values on other readings.

There is a precise arithmetic description of the required sign. Set \(e=0\) if \((x/N)=1\) and \(e=1\) otherwise, and let \(y=xd^e\bmod N\). Then \(y\) has Jacobi symbol \(+1\), and
\[
 (x/r)=\sigma^e
 \begin{cases}
 +1 &\text{if }y\text{ is a square modulo }N,\\
 -1 &\text{otherwise}.
 \end{cases}
\]
Indeed the two local symbols of \(y\) agree, and their common value decides its squarehood by CRT. This is the usual quadratic residuosity decision on the indicated input. [Menezes, van Oorschot and Vanstone, §3.4](https://cacr.uwaterloo.ca/hac/about/chap3.pdf)

One can obtain any number of these readings **jointly on a single angular label** for publicly prepared \(x_i\equiv d^{e_i}z_i^2\bmod N\) with unit \(z_i\) and \(e_i\in\{0,1\}\). Their local signs are \(\sigma^{e_i}\). The no-hit branch uses the same \(J\) in every coordinate, and the other branches use a common \(k\). Work is polynomial in the total written input size. An independently prescribed \(x\) still requires its own local sign or another way to acquire the reading. This accounts for exactly which second-character queries the preparation supplies.
