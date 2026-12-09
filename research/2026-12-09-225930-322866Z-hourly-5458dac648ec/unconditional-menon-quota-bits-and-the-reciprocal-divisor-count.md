# Unconditional Menon quota bits and the reciprocal divisor count

Let \(n>1\) be odd and let \(1\le k\le J\) be binary integers. Choose a uniform divisor \(m\mid n\). Each of \(J\) independent words conditional on this grid has the form \((n/m)u\), where \(u\) is uniform modulo \(m\) subject to \(\gcd((n/m)u-1,n)=1\). Let \(K\) count the zero words. The output is the unconditional bit \(1_{K\ge k}\). On a head the sampler can also return the factored grid divisor, the actual count and an implicit trajectory supporting consistent prefix queries. On a tail the output is just the bit.

Write \(T=J/k\), \(t=\lceil T\rceil\), \(L=\lceil\log_2(2n)\rceil\), and
\[
 {\cal E}(s)=\exp\!\left(c(1+\log(2s))^{2/3}(1+\log\log(3s))^{1/3}\right)
\]
with sufficiently large absolute \(c\). With the integer \(\tau(n)\) supplied, the expected initial bit work is \({\cal E}(t+2)\operatorname{poly}(L,\log(J+1))\). This bound also holds for the uniform prior on \(1<m<n\) whenever it is nonempty. For the unrestricted prior, independent original-modulus coins of mean \(1/\tau(n)\) instead give expected auxiliary bit work \(t{\cal E}(t+2)\operatorname{poly}(L,\log(J+1))\) and \(O(tL)\) expected coin calls. Conversely, an unconditional quota bit for the unrestricted prior supplies a reciprocal-count coin, using one independent posterior draw. All these operations are at the same input modulus.

## A numerical divisor count

The grid size is \(B_m=m\prod_{p\mid m,\,p\nmid n/m}(1-1/p)\), and \(K\mid m\sim\operatorname{Bin}(J,1/B_m)\). Let \(D\) be the number of divisors in the chosen prior, either \(\tau(n)\) or \(\tau(n)-2\). Use the [verified small-prime search and complementary-divisor proposal](zero-count-trajectories-from-a-supplied-divisor-count.md#choosing-a-divisor-only-when-the-path-can-move) at integer parameter \(t\), stopping at its divisor-selection step. It returns each factored grid \(m\) with probability \(\beta'_m/D\), where \(\beta'_m=\min(1,t/B_m)\), and a default on the leftover mass. Its expected cost, including the [proper-prior implementation](zero-count-trajectories-from-a-supplied-divisor-count.md#expected-work-and-the-proper-divisor-version), is \({\cal E}(t+2)\operatorname{poly}(L,\log(t+1))\).

On a default return zero. On a proposal retain \(m\) with probability \(H_m/\beta'_m\), where \(H_m=\min(1,T/B_m)\); otherwise return zero. The ratio is a written rational in \([0,1]\). This leaves mass \(H_m/D\) for each grid. Consider two cases.

* If \(B_m\le T\), draw an ordinary binomial count with parameters \(J,1/B_m\), and return a head precisely when that count reaches \(k\).
* If \(B_m>T\), draw \(v=1+\operatorname{Bin}(J-1,1/B_m)\). If \(v\ge k\), return a head with probability \(k/v\), and otherwise return zero. On a head retain \(v\) as the count.

Writing \(f_m(v)\) for the ordinary binomial mass and \(\mu=J/B_m\), the second proposal has mass \(vf_m(v)/\mu\). In that branch \(H_m=\mu/k\). Thus in either case the joint head mass at each grid and count \(v\ge k\) is exactly \(f_m(v)/D\). All other outcomes produce the tail. These draws, and subsequent hypergeometric splits of the uniform success positions given the count on a head, have polynomial expected bit cost in the written sizes and number of queries. [Binary quota marks and trajectory completion](factored-menon-grids-conditioned-on-a-binary-zero-quota.md)

## Anonymous coins at the original modulus

For the unrestricted prior set \(P_m=\Pr(K\ge k\mid m)\), \(Z=\sum_{m\mid n}P_m\), and \(x=1/\tau(n)\). The desired head probability is \(w=Z/\tau(n)\). Draw a factored grid from the [exact quota posterior](factored-menon-grids-conditioned-on-a-binary-zero-quota.md) using \(n,J,k\). The indicator that it equals 1 has mean \(y=1/Z\), since \(B_1=1\) and the quota holds there with certainty. This yields independent \(y\)-coins with expected cost \({\cal E}(t+2)\operatorname{poly}(L,\log(J+1))\) per call. In particular \(w=x/y\).

Markov's inequality gives \(P_m\le\min(1,T/B_m)\). The local grid weights satisfy \(\sum_{j=1}^e 1/B_{p^j}=1/(p-1)\) for \(p^e\parallel n\), with each \(B_{p^j}\) computed relative to \(n\). Consequently
\[
        Z\le T\sum_{m\mid n} B_m^{-1}
           =T\frac{n}{\varphi(n)}\le tL .
\]
The last bound follows by ordering the distinct prime bases. In particular \(m/B_m\le n/\varphi(n)\le L\) for every divisor.

When \(2tL\ge\sqrt n\), factor \(n\) by repeating verified small-prime searches through \(\lceil\sqrt n\rceil+1\) until the factorization is complete, then draw the grid, count and bit directly. Each run discovers all necessary primes with probability at least \(1/2\), and its cost is \({\cal E}(O(tL+1))\operatorname{poly}(L)\le {\cal E}(t+2)\operatorname{poly}(L)\) after an absolute increase of the exponent constant. To see the last estimate, separate \(t\ge L\) and \(t<L\), using \({\cal E}(O(L^2+1))\ll L+1\). This branch requires no reciprocal-count calls. [Small-prime search guarantee](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1)

Suppose now \(2tL<\sqrt n\). At least half the divisors satisfy \(m\ge\sqrt n\), by pairing \(m\) with \(n/m\), including the square-root divisor when present. Each such grid satisfies \(P_m\le tL/\sqrt n<1/2\). Averaging, \(w\le3/4\). Race a fair choice between a fresh supplied \(x\)-coin and an independently generated \(y\)-coin, repeating until that choice succeeds. The first type wins with probability \(z=x/(x+y)\); each race takes at most \(2/y=2Z\le2tL\) mean rounds. The odds of \(z\) are \(w\), with a fixed margin below one.

For explicit constants in the [bounded odds walk](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin), set \(d_0=1\), \(d_{j+1}=d_j(1+2^{-j-5})\), and use upper barriers \(u_j=512\cdot2^j\). Begin at exponent 1. In stage \(j\) a fresh \(z\)-head steps down and a tail steps up with probability \(1/d_j\), retrying the step otherwise. Output one on reaching zero. From the upper barrier continue at the same exponent in the next stage with probability \((d_j/d_{j+1})^{u_j}\), else output zero. This preserves the mean of \((d_jw)^i\) at exponent \(i\). Since \(d_jw\le3e^{1/16}/4<0.8\), the upward drift exceeds \(1/10\). Each reached stage therefore uses at most \(10u_j\) mean steps. Its probability of continuing is at most \(e^{-512/33}\). The rational scales have polynomial bit length in \(j+1\), and \(u_j\) rational coins suffice at a barrier. The bounded walk terminates, yields mean \(w\), and uses a constant expected number of races with constant expected auxiliary arithmetic beyond those races.

Count each fresh race call at its conditional expected cost when requested. This gives the stated \(O(tL)\) expected original-modulus calls and the factor \(t\) in the auxiliary-work bound. On a head take an **independent** quota-posterior draw to supply \(m,K\) and the trajectory. It has the correct conditional law and fits the same bound.

For the converse, intersect one unconditional quota bit with the indicator \(m=1\) from an independent quota-posterior draw. The resulting bit has mean \(wy=1/\tau(n)\) and uses \({\cal E}(t+2)\operatorname{poly}(L,\log(J+1))\) expected auxiliary work. For \(J/k\) polynomial in \(\log n\), the unconditional quota bit and the reciprocal-count coin thus simulate each other with polynomial expected work in the written inputs. This converse uses the unrestricted prior, which contains the sure-quota grid \(m=1\).
