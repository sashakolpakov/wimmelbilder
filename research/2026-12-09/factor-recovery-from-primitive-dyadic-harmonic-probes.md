# Primitive dyadic harmonic probes for a quarter-size modulus

Let \(b\ge25\) be composite and coprime to six, \(L=\lceil\log_2(2b)\rceil\), \(k=\lceil(\log_2 b)/2\rceil\), and \(s=k+1/2\). Write \(e_q(n)=\exp(2\pi i n/q)\) and \(w(x)=(x,b)^k x^{-s}\) for \(x\ge1,\ 3\nmid x\), with \(w=0\) otherwise. The scalar reading is
\[
 Z_q(\nu)=\sum_{x\ge1}w(x)|1-e_q(\nu(x-1))|^2 .
\]
One trial chooses a single power of two \(q\) between \(8b^{1/4}\) and \(2^{19}b^{1/4}\). Polynomially many **odd** frequencies at that conductor suffice for a constant-probability verified split. Repetition with fresh choices gives a Las Vegas reduction. The hypothesis on a reading is a deterministic value \(z(\nu)\) such that
\[
 |z(\nu)-\lambda Z_q(\nu)|\le\epsilon\lambda Z_q(\nu),
 \qquad \epsilon\le(4096L)^{-1},
\]
with one positive scale \(\lambda\) for the trial. Ordinary readings have \(\lambda=1\). With arbitrary common scale, use dyadic mantissas and binary exponents and charge their written lengths. The reduction prices the queries and arithmetic after them. It uses the physical law and divisor-progression listing established in the companion work. [The harmonic operand law](single-harmonic-factor-selection-for-a-gcd-weighted-operand.md) · [Listing all divisors in a supplied progression](sharp-divisor-heat-sums-in-supplied-operand-residues.md)

## Mass that can cancel a prime

Test primality and trial-divide through \(\min(b-1,4096L^4)\), returning any factor found. On a surviving composite let \(p\) be its least prime factor and put \(\omega=w(p)=p^{-1/2}\). Write \(x=dv\) with latent masses \(B(d)v^{-s}\), where \(d\mid b,\ 3\nmid v\), and
\[
 B(d)=J_k(d)d^{-s}=d^{-1/2}\prod_{r\mid d,\ r\ {\rm prime}}(1-r^{-k}).
\]
Their sum at each \(x\) is \(w(x)\), by the Jordan divisor identity. Let \(A=\sum_{r\mid b,\ r\ {\rm prime}}r^{-1/2}\le L/\sqrt p\le1/4\). For each \(j\), the sum of \(B(d)\) over \(\Omega(d)=j\), counting prime factors with multiplicity, is at most \(A^j\) by the ordered product expansion. Consequently \(\sum B(d)\le4/3\) and \(\sum_{\Omega(d)\ge2}B(d)\le(4/3)L^2/p\le\omega/48\). The total over all \(v\ge2\) is at most
\[
 \tfrac43\,2^{-s}(1+2/(s-1))\le2b^{-1/2}.
\]
Since \(p\le\sqrt b\) and \(\sqrt p>64L^2\), the combined mass of \(v\ge2\) or \(v=1,\Omega(d)\ge2\) is less than \(\omega/32\). The other atoms with \(x>1\) are precisely \(v=1,d=r\) for the prime divisors \(r\) of \(b\). We also have
\[
 W=\sum_{x>1}w(x)\le \tfrac43 A+2b^{-1/2}\le4L\omega .
\]
The removed atom \(x=1\) has identically zero harmonic response.

Take \(q_0\) to be the smallest power of two at least \(8b^{1/4}\), found by integer fourth-power comparisons. Choose \(q=2^i q_0\) uniformly for \(0\le i<16\) and put \(e=\log_2 q\). On residues \(a\bmod q\) fold the two signs with their multiplicities:
\[
 \alpha_a=\sum_{x>1}w(x)\bigl({\bf1}_{x-1\equiv a\bmod q}
                       +{\bf1}_{1-x\equiv a\bmod q}\bigr).
\]
At \(a=p-1\bmod q\), \(\alpha_a\ge\omega\). For a prime divisor \(r\) to contribute at \(a+q/2\), one of \(r-p,\ r+p-2\) must equal \(q/2\bmod q\). A zero integer is impossible in this congruence. Each nonzero integer forbids at most one exponent \(e\), determined by its two-adic valuation plus one. Moreover such an \(r\) is at least \(q_0/4>b^{1/4}\), since \(r\ge p\) and the nonzero congruence requires \(r-p\ge q/2\) or \(r+p-2\ge q/2\). At most three distinct prime divisors have this size. Thus at most six of the sixteen exponents are forbidden, also counting \(r=p\) in the second congruence. For every other choice the opposite bin receives at most twice the residual mass \(\omega/32\). It follows that
\[
                 \alpha_a-\alpha_{a+q/2}\ \ge\ 15\omega/16.                 \tag{1}
\]

## Squared scores from primitive points

At \(J_\star=q/2\), first list all divisors of \(b\) equal to one modulo \(J_\star\) and return a proper factor if present. If this test fails, \(J_\star\nmid p-1\). Put \(W_v=\sum_{x>1,\ q\nmid x-1}w(x)\). Then \(\omega\le W_v\le4L\omega\), \(0\le Z_q(\nu)\le4W_v\), and the average over all odd \(u\bmod q\) is
\[
 {\bf E}Z_q(u)=2W_v+2\sum_{x-1\equiv q/2\bmod q}w(x)\ \in [2W_v,4W_v].
\]
Indeed the mean of \(e_q(un)\) on the odd residues is \(1,-1,0\) according as \(n\) is zero, \(q/2\), or elsewhere modulo \(q\).

For a power of two \(J\mid J_\star\), nonzero \(t\bmod J\), and odd \(u\bmod q\), put
\[
 A_t(u)=-{\bf E}_{\ell\bmod J} Z_q(u+(q/J)\ell)e_J(-\ell t)
        =\sum_{a\equiv t\bmod J}\alpha_a e_q(ua).
\]
The mean kills the constant term and selects one residue of the folded sum. Every queried frequency is odd, since \(q/J\) is even. In particular its reduced denominator is always \(q\). Pairing \(a,a+q/2\) and averaging the squared magnitude over the odd \(u\) gives the exact identity
\[
 g_t^2:={\bf E}_{u}|A_t(u)|^2
       =\sum_{\substack{0\le a<q/2\\a\equiv t\bmod J}}
                  |\alpha_a-\alpha_{a+q/2}|^2 .                              \tag{2}
\]
Here the characters at distinct representatives \(0\le a<q/2\) are orthogonal on the odd residues, and the two terms in each pair have opposite signs. Thus for a good exponent every nonzero prefix \(t=p-1\bmod J\) has \(g_t\ge15\omega/16\), independently of the carrier phase. At each depth \(\sum_{t\ne0}g_t^2\le4W_v^2\), by the total folded mass in nonzero prefixes and positivity. Retain prefix zero explicitly at every depth.

Let \(\widetilde A_t\) use the reported values \(z\) and define \(\tilde g_t=\|\widetilde A_t\|_{L^2(u)}\). The oracle perturbation satisfies
\[
 |\widetilde A_t(u)-\lambda A_t(u)|\le4\epsilon\lambda W_v,\qquad
 |\tilde g_t-\lambda g_t|\le4\epsilon\lambda W_v .                           \tag{3}
\]
This controls the error in the square root of the score. The pointwise errors may have arbitrary signs.

## Thresholds, work and completion

Fix \(0<\rho<1/4\). Write \(H=\lambda W_v\) for analysis. A pilot mean \(P\) from \(O(\log(2/\rho))\) fresh uniform odd readings lies in \([H,5H]\) except with probability \(\rho/2\), by the mean above, the relative error bound and Hoeffding's inequality. For each surviving parent's children at depth \(J\), estimate \(\tilde g_t^2/P^2\) for the nonzero children. For each observation sample a fresh uniform odd \(u\) and two independent uniform \(\ell,\ell'\bmod J\), including possible equality, and use the real value
\[
 \frac{z(u+(q/J)\ell)\,z(u+(q/J)\ell')}{P^2}
                       \cos(2\pi(\ell-\ell')t/J).
\]
Conditionally on \(P,u\), independence gives the squared modulus of the perturbed Fourier coefficient at \(u\), divided by \(P^2\), as the mean of this signed observation. Each pair of readings can be reused across all current \(t\). Clip each scaled reading to \([0,5]\) to bound work on a bad pilot. The clipping is inactive on a good pilot. Arguments of trigonometric functions are reduced modulo \(J\).

Keep a nonzero child when its estimated square exceeds \((64L)^{-2}\). Finite arithmetic and sampling attain total additive error \(1/(16384L^2)\) on every candidate, given a good pilot, except with probability \(\rho/2\). Indeed each clipped product is bounded by \(25\). Round each scaled reading and cosine to absolute error at most \(2^{-24}/L^2\), and the final product to the same precision. Their total pointwise error is at most \(2^{-18}/L^2\). Fixed-point summation can be exact before division by the sample count. With \(C L^4\log(2q/\rho)\) independent observations per depth for a sufficiently large absolute \(C\), Hoeffding's inequality and a union bound over fewer than \(2q\) possible bins give the stated error. Fresh observations at each depth suffice despite adaptive pruning.

On these events any nonzero true prefix at a good exponent has \(\tilde g_t/P\ge(15/16-16\epsilon L)/(20L)>1/(24L)\) by (1)–(3). It is kept. Every retained nonzero child has \(\tilde g_t/P\ge\sqrt3/(128L)>1/(80L)\), so \(g_t\ge W_v/(100L)\) by (3). There are at most \(40000 L^2\) such children by (2). Abort a trial if its retained list exceeds \(1+40000L^2\); the extra slot is for zero. On a good trial the cap is respected. A prefix that stays zero through several levels can still enter its first nonzero child.

At the last depth list all divisors \(x\mid b\) in each retained class \(x\equiv t+1\bmod J_\star\) and verify by division. The cited progression theorem costs \((1+b^{1/4}/J_\star)\operatorname{poly}(L,\log J_\star)\) for the complete list in a unit class, using dyadic length bands and integer roots of its short lattice polynomials. A nonunit class contains no divisor since \(b\) is odd. Here \(J_\star\ge4b^{1/4}\), including for the initial test. Verification prevents incorrect factors on all trials. Conditional on a good choice of exponent the trial succeeds with probability at least \(1-\rho\). The unconditional probability is at least \((10/16)(1-\rho)\), including the possibility of early success at the initial test.

There are \(O(L)\) levels and polynomially many arithmetic operations per observed pair after the list cap. In the ordinary raw scale every queried point has the lower bound \(2^{-s}4\sin^2(\pi/q)\gg b^{-1/2}q^{-2}\) from \(x=2\) and odd \(\nu\), and the upper bound \(4W_v\). Thus \(O(L+\log(1/\epsilon))\) ordinary fractional bits suffice for the relative readings. On a scaled interface the arithmetic can use ratios to the pilot. Every individual reading is positive and its ratio to any other lies between \(2^{-O(L)}\) and \(2^{O(L)}\), even on a bad pilot, so additions and comparisons need only polynomial mantissa lengths beyond the supplied exponent descriptions. One trial uses \(O(L^5\log(2q/\rho))\) primitive queries. Taking a fixed \(\rho\), independent trials and recursive splits of verified composites give complete factorization at polynomial overhead in the maximum per-reading cost over recursive inputs. The sixteen-conductor menu permits a fresh conductor on restart. All readings within a trial have the same one.
