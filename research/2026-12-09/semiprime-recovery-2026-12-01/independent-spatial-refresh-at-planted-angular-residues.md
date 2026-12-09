# Independent spatial refresh at planted angular residues

Let \(N=pq\) with \(p<q<2p\) prime, \(H=\lceil\sqrt N\rceil\), and fix a prime \(N^3\le P\le 2N^3\). A draw from the public joint law gives a factored row \(h\ge1\) and an angular label \(k\in\mathbb Z\). Its unnormalized mass and normalization are
\[
 w_{h,k}=H^{-2}W(h/H)^2 c_h(N-k)^2\operatorname{sinc}^2(k/h),
 \qquad \mathcal T=\sum_{h,k}w_{h,k}\asymp H ,
\]
where \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\), \(c_h\) is the Ramanujan sum, and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. The sampler costs expected polynomial bit work in \(\log N\). [Joint power and sampler](joint-angular-and-spatial-fourier-power-sampling.md)

A public test on the draw recognizes a nonzero central label \(k_0\) with a factored \(N-k_0\) with probability \(\gg(1+\log H)^{-3}\) for each sufficiently large input. Fix a width \(1\le s\le P\), let \(I=\{0,\ldots,s-1\}\), draw \(A\) uniformly in \(\mathbb F_P^*\) and \(J\) uniformly in \(I\), independently of the certified record, and set \(C=Ak_0-J\bmod P\). For its key \((A,C)\) the procedure below gives independent pairs from the original joint law conditional on
\[
                     [Ak-C]_P\in I .
\]
It returns the factorization of each new \(h\). For every certified record the expected bit work per refresh, averaged over the independent key randomness and the sampler, is
\[
              \operatorname{poly}(\log(2N))\left(1+\frac{(s-1)H^2}{P}\right).
 \tag{1}
\]
In particular for a singleton residue the cost is polynomial for every realized key. The conditioning includes all integer lifts of every admitted residue.

## Finding the certificate in an actual joint draw

Write \(d=h\). Test \(H\le d\le3H\), \(\ell=\operatorname{round}(N/d)\) prime in \([H/2,3H/4]\), \(d=\operatorname{round}(N/\ell)\), and \(k=N-d\ell\ne0\). Use the same deterministic rounding convention throughout. The known factorization of \(d\) and primality test on \(\ell\) give the full factorization of \(N-k\), including any repeated prime. All tests cost polynomial work in the record length.

For every prime \(\ell\) in that interval which does not divide \(N\), the integer \(d=\operatorname{round}(N/\ell)\) lies in the required range and has \(\operatorname{round}(N/d)=\ell\), since \(\ell<d\) and \(\left|N/d-\ell\right|\le\ell/(2d)<1/2\). Hence the prime number theorem gives \(\gg H/\log H\) **distinct rows** passing the arithmetic tests. Each supplies \(|k_0|\le\ell/2\le3H/8\). This uses the earlier nearby-product count; the draw here is from the joint Fourier law. [Nearest-neighbor count](nearby-factored-products-for-the-primitive-angular-spectrum.md)

At the specific output \((d,k_0)\) we have \(c_d(N-k_0)=\varphi(d)\), \(\operatorname{sinc}^2(k_0/d)\ge4/\pi^2\), and \(W(d/H)\) bounded below on \([1,3]\). Thus
\[
       w_{d,k_0}\gg (\varphi(d)/d)^2\gg(1+\log H)^{-2}.
\]
Indeed, the \(i\)-th distinct prime factor of \(d\) is at least \(i+1\), so the totient product is at least \(1/(1+\omega(d))\), and \(\omega(d)\le\log_2 d\). Sum over distinct rows and divide by \(\mathcal T\) to obtain the claimed certification probability. Independent retries therefore produce a certified record in expected polynomial bit work, including all failed draws. For each accepted label its principal mass \(Z_0'=\sum_h w_{h,k_0}\) is at least \(w_{d,k_0}\).

## A single rejection law for the principal label and the other labels

Use the known factorization of \(N-k_0\) in the central-offset sampler. Its dynamic program computes a rational envelope total \(T_0\ll(1+\log(2N))^2 Z_0'\). A **single proposal** followed by its thinning accepts each factored row \(h\) with unconditional probability \(w_{h,k_0}/T_0\). This one-trial form lets us combine it with two additional rational envelopes before any acceptance. [Positive branches, group weights and thinning](spatial-fourier-sampling-from-a-factored-angular-offset.md)

Write \(k=r+Pt\) with \(-P/2<r<P/2\), \(t\in\mathbb Z\), and let \(b\ge0\) be the integer with \(bH<h\le(b+1)H\). For an absolute integer \(D\), the elementary bounds \(|c_h|\le h\) and \(|\operatorname{sinc}(k/h)|\le\min(1,h/(\pi|k|))\) give
\[
        w_{h,k}\le D\,2^{-b}\min(1,H^2/k^2)
 \tag{2}
\]
with the minimum equal to one at zero. In fact \(2^b x^2W(x)^2\) and \(2^b x^4W(x)^2\) are bounded by 4 at \(x=h/H\). For \(x\le1\) use \(b=0\); for \(x\ge1\) use \(2^b\le e^x\) and \(W(x)^2\le4xe^{-6x}\). One can take \(D=4\).

For \(t=0\) omit \(r=k_0\), which belongs to the principal proposal. For all remaining allowed \(r\), set \(g(r)=1\) when \(|r|\le H\), and \(g(r)=2^{-2i}\) when \(2^iH<|r|\le 2^{i+1}H\), \(i\ge0\). Use the rational envelope \(D2^{-b}g(r)\). Its total is
\[
      T_1=2DH\!\!\sum_{\substack{r\ {\rm centered},\ [Ar-C]_P<s\\r\ne k_0}}g(r).
\]
There are \(O(\log P)\) shells. Each signed shell intersected with the modular mask admits polynomial-bit exact counts for every integer prefix. For example, sum \(\lfloor(Ar-C)/P\rfloor-\lfloor(Ar-C-s)/P\rfloor\) over the prefix by Euclidean floor sums, subtracting the excluded point when present. Choose a shell proportionally to its count times its weight and invert prefix counts at a uniform integer rank. This also handles \(r=0\). [Fixed-dimensional modular prefix counts](fixed-rank-labeled-mask-prefixes.md)

For \(t\ne0\) include every allowed \(r\), including \(k_0\). Since \(|r+Pt|\ge P|t|/2\), on \(2^j\le |t|<2^{j+1}\) an envelope is \(4DH^2P^{-2}2^{-b-2j}\). Its total is exactly \(T_2=32D s H^3/P^2\), summing \(H\) rows per block and both signs of \(t\). Choose \(r\) uniformly by inverting \(A\) at a uniform slot of \(C+I\); choose \(j\) geometric with probability \(2^{-j-1}\), a fair sign, and uniform \(|t|\) in the indicated shell. In both auxiliary branches draw \(b\) with probabilities \(2^{-b-1}\), then draw uniform factored \(h\) in its block as in the public joint sampler.

Choose among the three branches proportionally to \(T_0,T_1,T_2\), skipping zero totals. In the auxiliary branches accept with probability \(w_{h,k}\) divided by the corresponding pointwise envelope. The known factors of \(h\) give \(c_h(N-k)\) exactly, even for the aliases with unfactored \(N-k\) or with \(N-k=0\). Conditional on each proposal, compare certified approximations of the acceptance ratio to an independent uniform binary real. At absolute precision \(v\) the ambiguity has probability \(O(2^{-v})\). Exact reductions of sine arguments and polynomial guard bits in \(\log(2N),b,j,v\) suffice by (2) and the written rational envelope; a small exponential can be bounded directly at the needed precision. The geometric indices have polynomial moments of each fixed order. Thus each trial, including the uniform factored block draw with mean \(b+1\) calls, has expected polynomial bit work uniformly in the key.

Writing \(Z_E=\sum_{[Ak-C]_P<s}w_{h,k}\) with both indices summed, the success probability is \(Z_E/(T_0+T_1+T_2)\), and each accepted pair has precisely the required probability \(w_{h,k}/Z_E\) on the mask. Independent retries terminate for every key because \(Z_E\ge Z_0'>0\). Fresh randomness gives independent draws for that key: whichever original witness constructed its principal proposal, the normalized output distribution is the same.

## Averaging the work and identifying the center distribution

Fix the certified record and \(J\). Each slot \(j'\ne J\) of the mask has centered representative congruent to \(k_0+(j'-J)A^{-1}\); it is uniform off \(k_0\bmod P\) as \(A\) varies. The slots can be dependent. Since \(\sum_{r\ {\rm centered}}g(r)=O(H)\) by summing the shell lengths, \(\mathbb E_A T_1=O((s-1)H^2/P)\). Also \(T_2=O(sH^3/P^2)\), which is \(O(1+(s-1)H^2/P)\) here. Dividing by the witness lower bound on \(Z_0'\) and using the bound on \(T_0/Z_0'\) proves (1). This averages the retry cost, including expensive keys.

Before certificate selection, a raw plant has the exact size-biased center law \(\Pr(C=c\mid A)=D_c/s\), where \(D_c=\Pr([Ak-c]_P<s)\) under the original joint law. Keeping only certified plants changes this law to \(\Pr(\mathrm{cert},[Ak-c]_P<s)/(s\Pr(\mathrm{cert}))\). The refresh samples the **unrestricted** joint posterior for each of those realized keys. For a singleton the certified center is nonzero since \(0<|k_0|<P\); centering there gives no draw at the zero residue. An affordable change to the zero-centered posterior used for spatial factor recovery remains open. [Zero-centered staged masks](staged-angular-masks-and-spatial-factor-recovery.md)
