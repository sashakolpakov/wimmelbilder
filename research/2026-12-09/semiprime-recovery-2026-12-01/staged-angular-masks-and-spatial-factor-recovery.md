# Staged angular masks and the spatial distribution needed for factoring

Fix a composite \(N\), choose a prime \(P\in[N^3,2N^3]\), and draw \(A\) uniformly from \(1,\ldots,P-1\). This is polynomial expected bit work by prime rejection and certified primality testing. At positive integer height \(H\) use the public joint Fourier law on \((h,k)\). Keep \(A\) fixed. Increasingly narrow masks can all be specified by one interval end \(U\):
\[
       E_A(U)=\{[Ak]_P\le U\},\qquad 1\le U\le P-1.
\]
The target for each \(A\) is the distribution of \((h,k)\) given its own event. Independently choosing \(A\) and sampling its conditional distribution is essential to the expectation bounds below. [Public joint law](joint-angular-and-spatial-fourier-power-sampling.md)

## Factor success at the narrow mask

Let \(p\) be the smallest prime divisor and take the power of two \(H\le p<2H\). Write \(z=\Pr(k=0)\) and \(g=\Pr(k=0,\,1<(h,N)<N)\) in the unconditioned experiment. The single atom \((p,0)\) gives \(g\gg1/H\). In the zero slice, coprime rows have unnormalized total power \(O(1/H)\), since \(|c_h(N)|\le1\) on them. Multiples of \(N\) have unnormalized total power \(O(e^{-cN/H})\), by grouping \(h=Nj\) and using \(|c_h(N)|\le N\) and exponential decay. Divide by the total joint power \(\asymp H\). With \(N/H\ge H\), we have \(0\le z-g\ll H^{-2}\) and \(g\gg z\) uniformly, including for prime powers.

For every integer \(k\) not divisible by \(P\), its residue after multiplication by \(A\) is uniform in the nonzero residues. Nonzero multiples of \(P\) in the original joint law have mass \(O(H/P)\), by the proved tail \(\Pr(|k|\ge P)\ll H/P\). Thus \(t_A=\Pr(k\ne0,E_A(U))\) satisfies
\[
       \mathbb E_A t_A\le U/(P-1)+O(H/P).
\]
For a chosen \(\Gamma\ge1\), put \(U=\min(P-1,\lceil(P-1)\Gamma/H\rceil)\). Every zero label passes. Jensen's inequality gives
\[
 \mathbb E_A\Pr\big(1<(h,N)<N\ \big|\ E_A(U),A\big)
       \ \ge\ \mathbb E_A\frac{g}{z+t_A}
       \ \ge\ \frac{g}{z+\mathbb E_A t_A}
       \ \gg\ \frac1{1+\Gamma}.
\tag{1}
\]
This calculation averages individually normalized posteriors. It holds for each input without assumptions on the distribution of its factors. Choosing \(\Gamma=1\) gives a constant lower bound.

One sufficient acquisition for classical \(L_N[1/4,O(1)]\) factoring is a fresh spatial-row sampler for this last mask, with expected work \(L_N[1/4,O(1)]\) at the matched height and average total variation error less than half the lower bound in (1). It suffices to take \(\Gamma\le L_N[1/4,O(1)]\). Another sufficient law, at the same accuracy and with the appropriate smaller constant, is the one proportional to \(\Pr(h)Q_h(A)\), where the [interval-mask row calculation](angular-interval-masks-in-a-factored-row.md) gives a public rational
\[
       \Pr(E_A(U)\mid h)\ \le Q_h(A)\le256\Pr(E_A(U)\mid h)
\]
for every supplied factored \(h\). The probability of any spatial event under this surrogate is at least \(1/256\) of its posterior probability. Pointwise access to the weight does not construct either global draw.

For the reduction, try all dyadic heights up to \(\sqrt N\) and verify each proposed gcd. Per-height work can be capped at a sufficiently large multiple of the certified matched-height mean times \(1+\Gamma\). Markov's inequality bounds the unconditional probability lost on the matched trial by less than half its success guarantee, including correlations between cost and success. The cap also prices every other height. For each new pass on the current subproblem, draw a fresh prime, multiplier, and independent sampler randomness. Keep the multiplier fixed within each conditional draw. The expected number of passes is \(O(1+\Gamma)\). Handle \(1\) and primes directly, and recurse after each verified proper split. There are \(O(\log(2N))\) splits and all subproblems have size at most \(N\). Thus the reduction preserves the asserted subexponential scale with inverse-quarter success as well as with constant success.

## What the public source can already generate

For every early width with \(B=(P-1)/U\le L_N[1/4,O(1)]\), the actual full conditional sampler by fixed-\(A\) rejection costs \(\operatorname{poly}(B,\log N)\) expected work at the matched height. This uses a prime-row lower bound and a character-sum variance estimate over \(A\), since an estimate of the average passing probability alone does not give an upper bound on average restart cost. Each prescribed width with small \(B\) is paid, even with one shared public \(A\) and fresh samples. [Early-stage theorem](early-angular-mask-stages-at-a-matched-height.md)

For balanced \(N=pq,\ p<q<2p\), the zero mass \(z=O(1/H)\) at the matched height by the four divisor classes \(1,p,q,N\). Ordinary rejection at the last width uses at least
\[
       \mathbb E_A\,\frac1{z+t_A}\ \ge\ \frac1{z+\mathbb E_A t_A}
            \ \gg\ H/(1+\Gamma)
\]
original joint draws on average. For a nested sequence and fixed \(A\), constructing fresh conditional draws at each step solely by rejecting independent draws from the preceding step multiplies all consecutive inverse pass ratios. The product is the inverse final pass probability.

## Testing an alternating update

Both directions admit actual conditional operations. The given factored \(h\) allows an exact \(k\mid h,E_A\) at fixed mask count, including exceptionally small positive event masses. If \(|N-k|>0\) has a supplied factorization, the \(h'\mid k\) sampler costs polynomial expected bit time in the input lengths and \(1+|k|/H\), and returns a factored \(h'\). The mask depends only on \(k\), so it leaves this second conditional unchanged. [Angular conditional](angular-interval-masks-in-a-factored-row.md) · [Spatial conditional](spatial-frequency-updates-beyond-the-central-angular-band.md)

For example, one can implement a reversible row update using a deterministic certificate \(C(h,k)\). Bound \(1+|k|/H\) by a public \(R_0\), require \(m=|N-k|>0\), put \(d=(h,m)\), and require \(m/d\) to be 1 or prime. These tests recover all factors of \(m\) from those of \(h\) and the certified cofactor. From \(h\) draw \(k\mid h,E_A\). If certified, draw \(h'\mid k\) and adopt \(h'\) only if \(C(h',k)\) also holds. Otherwise stay. On the support of the masked spatial law the two-row stationary flow through each \(k\), off the diagonal, is proportional to
\[
       \Pr(k\mid E_A)\Pr(h\mid k)\Pr(h'\mid k)
                       \mathbf1_{C(h,k)}\mathbf1_{C(h',k)} .
\]
This is symmetric. The public row \(h=1\) has positive stationary mass. Its only angular label is \(k=0\), since \(\operatorname{sinc}(k)=0\) for every nonzero integer \(k\). At this row the certificate tests the composite cofactor \(N\), so the update stays at \(h=1\) forever. The factor row \(h=p\) also has positive stationary mass. Thus convergence from every positive-support start is impossible. A useful initialization and its cost remain to be established. The angular-update invoice depends polynomially on \(\tau(h)\); its original-row average does not automatically hold for a retained row.

There is a direct test of what the reverse step can gain on balanced inputs. At their matched dyadic \(H\), for any nonzero \(k\) coprime to \(N\) with \(1+|k|/H\le H/(10^7)\), one fresh \(h'\mid k\) gives a proper gcd with probability \(O(1/H)\), uniformly in the choice of this label. Write \(r_0=|k|/H\). For \(s=p,q\), \(|c_{sj}(N-k)|\le j\), and \(s/H\) stays in a fixed compact subset of \((0,\infty)\). Summing over \(j\) using the exponential weight and \(\operatorname{sinc}^2(k/(sj))\le\min(1,(sj/k)^2)\) bounds the unnormalized proper-gcd mass by \(O(H^{-2}/(1+r_0)^2)\). The positive \(a=1\) branch of the [spatial sampler](spatial-frequency-updates-beyond-the-central-angular-band.md) gives total mass \(\gg 1/(H(1+r_0)^2)\): take even squarefree \(j\in[H,2H]\) away from the sine zeros for \(r_0>1/2\), or the central proof's fixed-ratio wider interval for \(r_0\le1/2\). Here \(\rho_1(j)=1\), and \(H\) satisfies the required count threshold. Dividing proves the bound. The same bound holds conditionally on any history used to choose such a \(k\) before a fresh reverse draw.

At \(k=0\) a coprime current row gives \(m/d=N\), so the displayed certificate fails on a composite input. A proper shared gcd already gives a factor. This leaves the global spatial acquisition in (1) unresolved; angular-label factor exits and other ways to combine several readings are outside the reverse-step bound.
