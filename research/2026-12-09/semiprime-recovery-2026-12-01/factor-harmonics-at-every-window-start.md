# A factor harmonic at every window start

For each semiprime \(N=pq\), \(p<q\) distinct odd primes, two spatial dilations give a labeled Fourier intensity with a detectable harmonic at one of \(p,2p,\ldots,7p\). This holds separately for every window start, for all ratios \(q/p\). Only the smaller prime's bandwidth matters. The last section shows that one fixed intensity threshold suffices, even with a fixed-width band of uncertain readings. Their efficient classical acquisition remains open.

## The two aligned measurements

Remove prime divisors through 64 by trial division. Let \(R(x)\) count all square roots of \(x\bmod N\), \(J(x)=(x/N)\), and put
\[
       F(x)=R(x)-1-J(x)=\chi_p(x)+\chi_q(x).
\]
The local characters are zero on multiples of their primes. The identity follows by multiplying the two local root counts. As a signed distribution, \(F\) is accessible in polynomial work: against a bounded test function \(w\), draw uniform independent \(s,x\) and return \(w(s^2)-(1+J(x))w(x)\). This realizes the spatial average of \(F w\). Choose a public unit \(d\) of Jacobi symbol \(-1\) by rejection, retaining any proper gcd. There are \(\varphi(N)/2\) acceptable residues. The identity and the bounded fixed-displacement source were established previously. [Paired conic measurements](paired-conic-measurements-and-factor-frequencies.md)

Choose a start \(r\), for example zero. For \(c=1,d\) the mathematical intensity at the requested residue \(k\) is
\[
 Y_c(k)=A^{-1}\left|\sum_{i=0}^{A-1} F(c(r+i))e^{2\pi i ki/N}\right|^2 .
\]
The two spatial progressions have the same index \(i\) and the same Fourier phase. Choose \(A\) with \(16p\le A<32p\), \(A<N/2\). For \(q<2p\), the public choice \(A=16\lceil\sqrt N\rceil\) works after the small-factor removal. On other semiprimes the dyadic list contains a suitable \(A\), and all trial bandwidths can be bounded in time. Use the public clipping threshold \(B=(65+\lceil\log_2N\rceil)^2\). Define
\[
 H(k)=\tfrac12\big(\min(B,Y_1(k))+\min(B,Y_d(k))\big).
\]
Then, with \(\widehat H(h)=\mathbb E_k H(k)e^{-2\pi i kh/N}\) over uniform \(k\),
\[
                   \max_{1\le j\le7}\operatorname{Re}\widehat H(jp)\ge 2/7.
\]

To prove the inequality let \(P_\ell(k)\) be the normalized power obtained using just \(\chi_\ell(r+i)\) for \(\ell=p,q\). The local signs of \(d\) are opposite, so \((Y_1+Y_d)/2=P_p+P_q\). At every frequency \(P_p\le B/2\). In detail, expand \(\chi_p\) on its \(p\) additive frequencies. All its Fourier coefficients have modulus at most \(1/\sqrt p\) by the quadratic Gauss sum. On that frequency grid the geometric sums of length \(A\) have absolute values at most \(\min(A,1/(2\|\theta\|))\). The two nearest points cost at most \(2A\). Ordering the other points on the two sides gives total at most \(p(1+\log p)\). Thus \(P_p\le p(2A/p+1+\log p)^2/A\le B/16\). This calculation is uniform in the start, the Fourier label and the larger prime. If either channel clips, \(H\ge B/2\); otherwise \(H=P_p+P_q\). In particular \(H\ge P_p\) at each frequency. Parseval also gives \(\mathbb E H\le \mathbb E(P_p+P_q)\le2\).

Use the nonnegative test \(K(k)=|\sum_{j=0}^7 e^{2\pi i jpk/N}|^2/8\). Its Fourier weights at \(jp\), \(|j|<8\), are \(1-|j|/8\), and its mean is one. For \(|j|\le7\),
\[
 \widehat P_p(jp)=A^{-1}\#\{i:\ 0\le i<A-|j|p,\ r+i\not\equiv0\bmod p\}
 \ \ge\ (9/16)(1-1/p)-1/A\ \ge\ 1/2 .
\]
At negative lags use the same count by symmetry. These counts use \(A<N/2\) to avoid a second wrapped difference. Hence \(\mathbb E HK\ge\mathbb E P_pK\ge4\). Subtract the constant Fourier term, at most two. The remaining positive weights sum to seven and the opposite lags have conjugate coefficients. At least one positive lag has real coefficient at least \(2/7\). Its gcd with \(N\) is \(p\).

## A binary reading would suffice

At each query draw \(c\) fairly from \(\{1,d\}\) and a uniform real threshold \(t\in[0,B]\). The bit \(\mathbf1\{Y_c(k)>t\}\) has mean \(H(k)/B\). A dyadic threshold with a uniform grid of \(O(B)\) points approximates \(H\) to any prescribed constant in this normalization by choosing a sufficiently large constant multiplier on the grid size. An implementation may make mistakes on some labels. For example, an average absolute error at most \(1/(16B)\) in the bit probability, over uniform \(k\), changes every Fourier coefficient of \(B\) times that probability by at most \(1/16\). This still leaves a coefficient greater than \(1/5\).

Given fresh bit readings at requested labels, the interval-energy decoder uses \(\operatorname{poly}(\log N)\) calls since its output bound \(B\) is polynomial in \(\log N\). The two labels in an energy query are correlated, and each oracle evaluation uses fresh coins. The favorable bandwidth therefore gives a divisor with constant probability, verified by a gcd. Cost caps on every tried bandwidth allow the same conclusion with logarithmically many guesses. The complete decoder proof and previous random-start formulation give the precision and cap arguments. [Labeled Fejér readings and decoder](labeled-fejer-readings-for-semiprimes.md)

This proof allows a deterministic start, including a start selected for ease of computation. A spatial signed sample has an unconditional linear expectation. To obtain the binary reading above, one would have to determine the power threshold with the stated accuracy while retaining the requested frequency label. The [continued-fraction partial reading](fourier-readings-on-small-squarefree-lifts.md) pays for a specific set of terms in a square-root count at the origin. Its retained intensity has small factor harmonics. A quarter-cost threshold reading for a full window, or another access law with a sufficiently strong harmonic, is the remaining computational step.

## A single intensity threshold

Threshold 8 works at a second public bandwidth. Remove prime divisors through 2048 and choose \(32p\le A<64p\), with \(A<N/2\). For \(q<2p\), take \(A=32\lceil\sqrt N\rceil\). Otherwise use the public dyadic list. For each requested label choose \(c\) fairly from \(1,d\). The required measurement is the bit \(\mathbf1\{Y_c(k)>8\}\). Even the following less precise device suffices: it returns zero for \(Y_c(k)\le7\), one for \(Y_c(k)\ge9\), and an arbitrary bit in between. Define \(H_*(k)\) to be the mean response, averaging the channel and the device's independent randomness. Then for \(K=1024\),
\[
             \max_{1\le h<K}\operatorname{Re}\widehat H_*(hp)>1/(32K).
\]
For the exact threshold the lower bound improves to \(1/(16K)\).

Write a frequency uniquely as \(k=jq+a\bmod N\), with \(a\) centered modulo \(q\), \(0\le j<p\), and \(L=\lfloor A/p\rfloor\). Suppose \(|a|\le q/256\). Use \(G_r(j)=\sum_{i<p,\ i\ge0}\chi_p(r+i)e^{2\pi i ji/p}\), and \(D_L(t)=\sum_{b=0}^{L-1}e^{2\pi i bt}\). The small prime contributes an amplitude
\[
 \sum_{i=0}^{A-1}\chi_p(r+i)e^{2\pi i ki/N}
    = D_L(a/q)G_r(j)+E(j,a),\qquad
       \big(\mathbb E_j |E(j,a)|^2\big)^{1/2}
        \le(1+2\pi L |a|/q)\sqrt p .
\]
Indeed, on each full period pull out its block phase. Relative to \(G_r(j)\) the within-block phase perturbation is \(e^{2\pi i ai/N}-1\), of absolute value at most \(2\pi|a|/q\). Parseval on the \(p\) Fourier labels bounds its root mean square by \(2\pi|a|\sqrt p/q\). The remaining partial block has root mean square at most \(\sqrt p\), since its length is less than \(p\). These bounds hold at every start.

On the specified band \(L|a|/q\le1/4\). Thus \(|D_L(a/q)|\ge[\sin(\pi/4)/(\pi/4)]L>0.9L\). The Gauss sum has modulus \(\sqrt p\) except at \(j=0\). Markov's inequality on \(|E|^2\) shows that for at least 90% of \(j\) its magnitude is at most \(L\sqrt p/3\) and \(j\ne0\): the excluded fraction is at most \(1/p+[3(1+\pi/2)/L]^2<0.1\). At each of these labels,
\[
          P_p(k)\ge (0.9-1/3)^2 L^2/(L+1)>9 .
\]
At least one of \(Y_1,Y_d\) exceeds nine, since their mean is \(P_p+P_q\). Thus \(H_*(k)\ge1/2\) there, independently of the response in the uncertain band. Over all labels \(\mathbb E H_*\le2/7\) by the same mean-power identity and Markov's inequality.

Finally use \(\mathcal K(k)=|D_K(pk/N)|^2/K\), of mean one. This weight depends only on \(a\). Its mass outside \(|a|\le q/256\) is at most \(q/(2K\lfloor q/256\rfloor)\le1/4\), by \(\mathcal K\le q^2/(4K a^2)\) there and summing both tails. Thus
\[
     \mathbb E H_*(\mathcal K-1)
         \ge (3/4)(9/10)(1/2)-2/7 >1/32 .
\]
For the exact threshold use \(\mathbb E H_*\le2/8\), giving excess at least \(7/80>1/16\). The total nonconstant triangular weight is \(K-1\). Each candidate \(hp\), \(1\le h<K<q\), gives a proper gcd. The interval-energy decoder now uses bounded binary outputs directly. A further averaged bit-probability error of \(1/(64K)\), uniform over query labels in mean absolute value, still leaves a coefficient exceeding \(1/(64K)\). The proof also survives averaging over any start law fixed independently of the Fourier label: the same nonnegative test and its excess hold for each start.

The unknown prime appears only in the analysis of the band. Finding the unit \(d\), choosing the bandwidths and running the frequency decoder are public operations. Generating the indicated bit from the signed arithmetic records within quarter-exponent work is the outstanding requirement.

As a finite check, direct enumeration of all square roots and two full numerical transforms on each of 12 windows gave a largest proper-lag coefficient of at least 0.02277 in every case. The prime pairs were \( (67,127),(101,181),(67,2053),(73,2081) \) and the starts were \(0,19,N-103\). The checks applied the formulas directly to the small inputs. On \( (2053,2063),(2063,4201) \) a separate block computation checked both starts \(0,N-131\) and all 205,960 central-band frequency labels. In each residue class at least 99.95% of its labels had one channel above nine. These direct checks used small inputs, and the second used known local character tables. The algorithmic acquisition cost is still open.
