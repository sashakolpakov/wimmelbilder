# Joint half-period observations at independent periodic lags

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with \(R\) a fixed known balance bound. Write \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), and take an even period \(M\) between fixed positive multiples of \(n^{3/4}\). A uniform divisor chooses one of the four grid sizes \(1,p-1,q-1,(p-1)(q-1)\). Conditional on the grid size \(B\), let \(T_j\) be the position of the \(j\)-th success in one sequence of independent Bernoulli trials of mean \(1/B\). Set
\[
             X_j=\mathbf 1_{\{T_j\le js,\; [T_j]_M<M/2\}} .
\]
The residue representative is in \([0,M)\). [Grid law and physical observations](joint-half-period-bits-at-two-central-menon-hitting-times.md)

For \(k\ge2\), draw independent quota gaps \(D_i\), \(1\le i<k\), each uniform on its written progression \(a_i+g_i j\), \(0\le j<c_i\), with \(a_i,g_i,c_i\ge1\) and last term at most \(H\). Put
\[
       K=5^{4k}(16nM(kH+1))^8,\qquad J_1=K,\qquad J_{i+1}=J_i+D_i.
\]
There is an exact sampler of the physical word \((X_{J_1},\dots,X_{J_k})\), averaging over the unfixed part of each gap. Its expected bit work is at most
\[
    (C_R\log(2M))^{O(k)}\operatorname{poly}\bigl(k,\log(2n),\log(2H)\bigr)
       \max_{i<k}\left(1+\frac{g_i}{G}+\frac{G}{c_i}
                                          +\frac{G^2}{g_i c_i}\right).       \tag{1}
\]
A singleton progression uses stride one; if a redundant stride is included, add its input decoding cost. Constants can depend on the two period bounds. Direct simulation after factorization gives a separate \(G\operatorname{poly}(k,\log(2n),\log(2H))\) cap. In particular, for \(H\asymp\sqrt n\), any prescribed list of \(k-1\) remainder conditions \(D_i\bmod g_i\), \(g_i=O(G)\), on independent initially uniform gaps in \([1,H]\) costs polynomial expected work for fixed \(k\). For growing \(k\) the displayed dimension cost is \(\exp(O_R(k\log\log(3n)))\). For full residue classes at these scales, the last section improves (1) to polynomial work in both the list length and the input bit length. The sampler draws all observations from the same trajectory law and returns the bits.

## A lower bound for every word after two divisor searches per gap

Test \(s,s+1\) for divisibility first. On the smaller stochastic grid \(B=p-1\), start temporarily from a uniform residue \(U\). Between adjacent observations add independent displacements \(S_i\), each the sum of \(D_i\) positive geometric waits with mean \(B\). With \(e_M(t)=\exp(2\pi i t/M)\), the increment characteristic at a nonzero centered harmonic \(r\) is
\[
       F_{i,r}=\mathbb E\, e_M(r S_i)
         =\phi_r^{a_i}\frac{1-\phi_r^{g_i c_i}}{c_i(1-\phi_r^{g_i})},
       \qquad \phi_r=\frac{e_M(r)}{B-(B-1)e_M(r)}.
\]
Set \(F_{i,0}=1\). For conjugate harmonics the magnitudes agree.

For each gap apply the complete inverse-window search to \(r=1,2\) at threshold \(1/16\). This procedure either supplies a verified factor or certifies \(|F_{i,r}|<1/16\). Its bound uses the geometric characteristic at any nonzero integer frequency. In the low-angle branch put \(A=g_i |r|s/M\). If \(A\) is bounded below, there are \(O(1+A)\) inverse intervals and \(O(1+A+G/c_i)\) complete larger-divisor windows at this fixed threshold. In the small-\(A\) branch direct factorization is needed only if \(M/(c_i g_i |r|s)\) exceeds a positive fixed constant up to the balance factor. Its cost is then covered by \(O_R(G^2/(g_i c_i))\). Frequencies 1 and 2 above the low-angle cutoff imply bounded \(n\). These deterministic preliminary tests cost at most a bit polynomial times the sum of the \(k-1\) terms in (1). Whenever a test finds the factors, direct simulation completes the experiment. [Inverse-window search and bit guards](searching-resonance-windows-for-exact-periodic-lag-labels.md#from-a-threshold-to-complete-divisor-searches)

After all tests miss, center the angle \(\theta=2\pi(z-z_0)/M\) at the midpoint \(z_0\) of either requested half of the residue grid, between its first and last sites. The function \(\cos\theta(1+\cos\theta)/2\) is at most the indicator of that half, pointwise. Its constant term is \(1/4\) and its first two cosine coefficients are \(1/2,1/4\). For any incoming residue the probability of the next requested bit is therefore at least \(1/4-3/64=13/64>1/5\). Independence of the successive increments gives the ideal probability bound
\[
                         \nu_b\ge \tfrac12\,5^{1-k}                  \tag{2}
\]
for every word \(b\). This uses a pointwise bound even when earlier observations have changed the conditional law of the current residue.

## One bounded sign with the required mean

Let \(f_j\) indicate the half corresponding to \(b_j\), and use the convention \(f_j(z)=\sum_h \widehat f_j(h)e_M(hz)\). The coefficient at zero is \(1/2\). Nonzero even coefficients vanish, and at odd centered \(h\) the magnitude is \(1/(M|\sin(\pi h/M)|)\le1/(2|h|)\). Average the product of these expansions over \(U,S_1,\dots,S_{k-1}\). Then
\[
       \nu_b=\sum_{\sum h_j=0\bmod M}
                 \left(\prod_{j=1}^k\widehat f_j(h_j)\right)
                 \prod_{i=1}^{k-1} F_{i,r_i},\qquad
                    r_i=\sum_{j>i}h_j\bmod M.                        \tag{3}
\]
This formula retains the same displacement wherever it occurs in the word. For four observations the product can involve an even, nonzero inner frequency.

Use one centered representative per residue. Set \(m_h=2^{-\lfloor\log_2(\max(1,|h|))\rfloor}\), \(Z=\sum_h m_h=O(\log(2M))\), \(q_h=m_h/Z\), and \(A_0=Z^{k-1}\). The normalizer is an exactly computed dyadic sum over \(O(\log M)\) shells with known sizes; these shells also sample \(q\). Choose \(h_1,\ldots,h_{k-1}\) independently from \(q\), solve for \(h_k\), and open a gate with probability
\[
              \frac{\prod_j|\widehat f_j(h_j)|}{A_0\prod_{j<k}q_{h_j}} .
\]
This lies in \([0,1]\) since \(|\widehat f_j(h)|\le m_h\le1\). A closed gate emits a fair sign. On an open gate let \(\xi=(\prod_j\widehat f_j(h_j))/|\prod_j\widehat f_j(h_j)|\). Emit a sign with conditional mean \(\operatorname{Re}(\xi\prod_i F_{i,r_i})\). Equation (3) gives unconditional mean \(\nu_b/A_0\). Exact zero coefficients are detected by integer arithmetic. Each nonzero coefficient has magnitude at least \(1/M\); products and phase factors have polynomial precision overhead in \(k\log M\). Gates and comparisons use lazy uniform tapes.

Here is the cost of the open gate. If all \(r_i=0\), all \(h_j=0\) and the sign is positive. Otherwise take the first nonzero \(r_i\), and use a single threshold \(V\) uniform on \((-1,1)\). A band \(\lambda\le |V|<2\lambda\) with dyadic lower endpoint \(\lambda\) allows the zero comparison whenever a miss certifies \(|F_{i,r_i}|<\lambda\). A factor discovery permits evaluation of the full complex product at the original \(V\). One search suffices since every other factor has modulus at most one. Search and rounding use only the band; the expected extra comparison precision within it is bounded. The estimates for the inverse-window search imply, for each fixed nonzero centered \(r\), mean cost bounded up to bit-polynomial factors by
\[
       O_R\left(1+|r|+g_i|r|/G+G/c_i+G^2/(g_i c_i)\right).
\]
Indeed the inverse-interval count sums \(1/\lambda\) against the band masses down to \(1/G\), for a logarithmic loss. Thresholds below \(1/G\) pay for direct factoring by their probability. Frequencies beyond \(M/(64s)\) pay for direct factoring through the \(|r|\) term. [Threshold search for a single harmonic](searching-resonance-windows-for-exact-periodic-lag-labels.md#an-exact-coin-for-the-ideal-pair)

The frequencies must be charged after the magnitude gate. The probability of an open tuple is \(\prod_j|\widehat f_j(h_j)|/A_0\). For any \(j\), summing \(|h_j|\prod_l|\widehat f_l(h_l)|\) over the constrained tuples gives at most \(Z^{k-1}\). Solve for \(h_j\), use \(|h_j|\,|\widehat f_j(h_j)|\le1\), and sum the remaining \(k-1\) magnitudes freely. A centered \(|r_i|\) is at most \(\sum_j|h_j|\) even if the index \(i\) is chosen from the tuple. Thus the mean of the frequency charge including its open gate is at most \(k\). This proves the cost of one sign without enumerating a frequency list of numerical length \(M\).

## Exact physical word sampling

Couple the ideal and physical words using the established cropped-anchor flag at \(T_K\). On that flag, \(T_K\le K(s-1)\) and its residue is uniform. On flag failure use a fresh uniform ideal residue. All later increments are shared. The two words agree outside the event \(E\) that the flag fails or \(\sum_i S_i>K\). Its probability is at most
\[
                  b_0=(n+kHs)/K+4M/\sqrt K .
\]
The second term in the first numerator uses Markov's inequality and the independence of the quota gaps from the waiting sequence. The choice of \(K\) gives \(b_0\le 5^{1-k}/8\) and \(G b_0=O(1)\). With factors known an ordinary coupled trial takes polynomial expected bit work. Draw the written progression indices and generate the anchor and each independent sum of waits using binary binomial counts and hypergeometric bisection. Doubling a horizon handles an unbounded wait. [Cropped-anchor coupling and known-factor trials](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

For a proposed word \(b\), write \(P_b\) for its physical probability on this grid. Generate a sign of mean \(P_b-\nu_b\) as follows. Open an independent gate with probability \(\gamma=4b_0\); otherwise emit a fair sign. On opening factor and use a fixed-gap linear Bernoulli factory on coupled trials to generate the probability \(\Pr(E)/\gamma\le1/4\). On failure emit a fair sign. On success draw one fresh coupled trial conditional on \(E\) by rejection and take the difference between the physical and ideal word indicators at \(b\), replacing a zero by a fair sign. The conditioning is reached with probability \(\Pr(E)\), which pays its reciprocal mean trial count. If \(\Pr(E)=0\) it is never reached. The outer gate pays for the linear factory and the factorization, giving polynomial mean work. A mixture with probabilities \(A_0/(A_0+1)\) for the ideal sign and \(1/(A_0+1)\) for the difference sign now has mean \(t=P_b/(A_0+1)\). By (2) it satisfies the known bound \(t\ge t_0=5^{1-k}/(4(A_0+1))\). [Linear Bernoulli factory, Theorem 1](https://arxiv.org/pdf/1308.1562#page=4)

For clarity, a coin of probability \(t\) can be made using only fixed-gap factories. Average \(N=\lceil16/t_0^2\rceil\) independent signs of mean \(t\). Their average \(Y\in[-1,1]\) satisfies \(\mathbb E|Y-t|\le1/\sqrt N\). Coins for \(Q=\mathbb E\max(Y,0)\) and \(e=\mathbb E\max(-Y,0)\) follow from fresh batches and a uniform threshold. Here \(Q-e=t\), \(Q\ge t_0\) and \(e/Q\le1/4\). Take a \(Q\)-coin and on a head reject with probability \(e/Q\). To get this ratio, race fresh \(e\)- and \(Q\)-coins on equiprobable sides until one succeeds. The first side wins with probability \(z=e/(e+Q)\le1/5\). Choose \(j\ge1\) with probability \(2^{-j}\) and require all \(j\) independent \(2z\)-coins to succeed. The acceptance probability is \(\sum_{j\ge1}z^j=e/Q\). Each doubling uses a fixed-gap linear factory. The initial \(Q\)-head pays for the race cost \(O(1/Q)\). This converts the sign to a positive coin with \(O(N)\) mean sign calls.

Propose \(b\) uniformly on the \(2^k\) words and accept with this \(P_b/(A_0+1)\) coin. The mean number of attempts is \(2^k(A_0+1)\), giving exactly the physical law and bound (1). For grid size one the timestamps are deterministic once the gaps are drawn. For either larger grid Chebyshev bounds the probability of any hit by \(k(s+1)^2/K\), conditional on every gap list. Use the all-zero word as baseline, open a gate at twice this bound, and factor on opening. Scale the any-hit coin and sample its conditional word on success exactly as for \(E\) above. This prices all four roles. [Grid separation and larger-grid bound](joint-half-period-bits-at-two-central-menon-hitting-times.md#the-first-time-and-the-two-larger-grids)

## What changes at four observations

Translating a uniform ideal anchor by \(M/2\) reverses every sign \(2X-1\). Thus the three ideal signs are determined by their three pair correlations, including the correlation across the sum of the two independent gaps. Four ideal signs also have a fourth moment. For example take a period divisible by four, with first and last displacements \(M/4\). Choose the middle displacement uniformly from \(\{0,M/2\}\) or from \(\{M/4,3M/4\}\). All six pair correlations vanish in both examples. The four-sign product is identically \(-1\) in the first and \(+1\) in the second. This calculation describes the information retained by (3); choosing useful progression parameters for an unknown factor is a separate problem.

## Polynomial work for a growing list of full residue classes

Suppose now that \(H\asymp G^2\), each gap is uniform on its **entire** prescribed residue class in \([1,H]\), and every \(g_i\le C G\) for a fixed \(C\). With the same \(K\), the exact expected work for the whole physical word is **polynomial in \(k\) and \(\log(2n)\)**. The proof uses the fact that the longer quota gaps spread the elapsed time across the residue grid. The following tests certify a pointwise lower bound on that distribution, which permits independent pieces of the ideal path to be sampled separately.

Write \(L=\lceil\log_2(2n)\rceil\) and choose a small public rational \(\eta\) with reciprocal a sufficiently large fixed power of \(C_*L\). The fixed constant and exponent are specified by the block cost below. Write \(P_i(z)=\Pr([S_i]_M=z)\) and \(U_M(z)=1/M\). We first either factor \(n\) or certify simultaneously that
\[
                       P_i(z)\ge(1-\eta/2)U_M(z)\quad\hbox{for every }i,z.       \tag{4}
\]
The deterministic work is polynomial in \(k,L,1/\eta\), with constants depending on the fixed scale and balance bounds.

To prove (4), discard temporarily the quotas below \(\eta H/100\). Since \(c_i g_i\ge H/2\), the deleted fraction is at most \(\eta/50+1/c_i\). If some \(c_i<100/\eta\), then \(G=O(1/\eta)\) and direct factorization suffices. Otherwise the remaining fraction is at least \(1-3\eta/100\) and the retained list is still a single progression. Denote its characteristic by \(F'_{i,r}\). For a retained \(d\), the geometric characteristic bound gives
\[
 |\phi_r|^d=(1+4B(B-1)\sin^2(\pi r/M))^{-d/2}
         \le \exp[-c_*\eta\min(|r|^2,G^2)]
\]
at every centered frequency. Here \(B\asymp_R G^2\). The bound follows from \(\sin(\pi |r|/M)\ge 2|r|/M\) and \(\log(1+x)\ge\min(x,1)/2\). A smaller effective positive \(c_*\) is obtained directly from the fixed scale inequalities. Choose an integer \(T\) at least \(\sqrt{\log(100M/\eta)/(c_*\eta)}\) and within two of this threshold. If \(T\) exceeds \(G\) or \(M/(64s)\), then \(G=O_R(T+1)\) and direct factorization costs polynomial work in the stated parameters. Otherwise \(\sum_{|r|>T}|F'_{i,r}|\le\eta/100\).

Test every \(1\le r\le T\) on each retained progression at threshold \(\delta=\eta/(100T)\). At a fixed frequency the large-phase search costs \(O_R(1+r+1/\delta)\) complete windows since \(g_i=O(G)\) and the retained list has size \(\gg G\). In the small-phase case the direct factor branch is needed only if \(G=O_R(1/(r\delta))\) since the retained size times \(g_i\) is comparable to \(G^2\). Thus these tests have the claimed deterministic bound. On misses, the nonconstant Fourier mass of the retained time is bounded by \(2T\delta+\eta/100\). Finite Fourier inversion bounds its point probabilities below by \((1-3\eta/100)/M\). Restoring the temporarily deleted quotas proves (4).

### Sampling between uniform displacements

After misses, write \(P_i=(1-\eta)U_M+\eta R_i\). Then \(R_i\ge U_M/2\). Draw independent flags with probability \(\eta\) for the residual increments. A uniform displacement makes the next residue uniform independently of the entire preceding path. Conditional on all flags, the ideal word therefore breaks into independent blocks, each starting uniformly, with residual increments between its observations. No residual displacement has to be returned as a grid element.

In a block of \(b\) observations the ideal mass of each prescribed pattern is at least \(4^{-b}\) since each next half has conditional probability at least \(1/4\) from any incoming site. Use (3) with \(R_i\) in place of \(P_i\). Its nonconstant characteristics are \(F_{i,r}/\eta\) and its constant characteristic is one. All have modulus at most one by positivity. On an open Fourier tuple the same **single** nonzero cumulative frequency suffices: a search miss at threshold \(\eta\lambda\) certifies the entire product is below \(\lambda\) in magnitude. The price of shrinking the one threshold in the previous search bound is at most a factor \(O(1/\eta)\) up to bit polynomials. In particular bands with \(\eta\lambda\le1/G\) pay for direct factorization by their combined probability \(O(1/(G\eta))\). On finding the factors evaluate the full product, dividing each appropriate original characteristic by \(\eta\). The precision overhead is polynomial in the written sizes and \(b\log(1/\eta)\). The modulus-one bound on every residual characteristic is essential here.

Use the positive-coin conversion above with \(A_0=Z^{b-1}\), ideal sign mean \(\nu_x/A_0\) for the particular block pattern \(x\in\{0,1\}^b\), and \(t_0=4^{-b}/A_0\). The batch size is \(O(16^b A_0^2)\) and uniform pattern proposals cost \(2^b A_0\) in mean. The post-gate frequency charge is at most \(b\). In particular the block costs at most
\[
       \operatorname{poly}(k,L,1/\eta)\,D_0^{\,b},\qquad D_0=32\max(1,Z)^3 ,
\]
enlarging the polynomial by a fixed factor if necessary. All lazy comparisons, rational bookkeeping and fixed-gap factories have polynomial overhead in the written sizes, including the bit length of the batch size. Take for example \(\eta=1/\lceil 4D_0\rceil^2\); \(D_0\) is computable before any tests, and \(1/\eta\) is polynomial in \(L\). Any specified starting position begins a block of length \(b\) with probability at most \(\eta^{b-1}\). Summing over the \(k\) possible starts and over lengths uses a convergent geometric series since \(\eta D_0\le1/2\). This proves polynomial mean work for the whole ideal word.

### Restoring the hit conditions with polynomial dependence on the word length

Here the large public anchor makes a different physical correction affordable. At size \(B=p-1\), the residue of \(T_K\) has nonzero characteristics \(\phi_r^K\). Since \(B\ge2\), the geometric modulus identity gives \(|\phi_r|^K\le\exp(-cK/M^2)\) uniformly for nonzero \(r\) and some absolute \(c>0\). Fourier inversion gives distance at most \(M\exp(-cK/M^2)\) from uniform. Also
\[
 \Pr(T_K>K(s-1))\le e^{-cK/n},\qquad
 \Pr\left(\sum_i S_i>K\right)\le e^{-cK/n}.
\]
For the first bound count successes in \(K(s-1)\) slots and use \(B\le s-2\); the difference between its mean and \(K\) is at least \(K/B\). For the second, \(kH\le K/(2B)\); fewer than \(kH\) successes in \(K\) slots has the stated binomial tail. On the complementary event every timestamp meets its own horizon. These estimates bound the total variation distance from the physical word to the ideal word by
\[
                       e_*=M e^{-cK/M^2}+2e^{-cK/n}.
\]
At either larger grid the chance of any hit is at most \(k e^{-cK/n}\). For a quota \(j\ge K\) use the binomial upper tail in \(js\) slots at the worst value \(B=s+1\), conditional on the gaps. The all-zero word is the baseline there.

Set \(\gamma=K^{-100}\). The chosen \(K\) ensures \(e_*4^k\le\gamma\) and \(k e^{-cK/n}\le\gamma\), increasing the fixed small-input cutoff if necessary. Indeed \(4^k\le K\), \(n,M^2\le\sqrt K\), and the binomial estimates allow absolute effective constants. On an independent gate of probability \(\gamma\), factor and draw the word from the rational weights
\[
                       \nu_x+\frac{P_x-\nu_x}{\gamma}\quad(x\in\{0,1\}^k),
\]
where \(\nu\) is the corresponding baseline word law and \(P\) is the physical one. The weights are nonnegative by the floor \(4^{-k}\) for the smaller ideal word, or by the any-hit bound for the all-zero baseline. They sum to one. On closing the gate sample the baseline by the polynomial-mean procedure. Mixing restores \(P\).

An explicit table suffices on this small gate. For the physical law the last relevant slot is \(T_*=(K+kH)s\le 2K^2\). Process one observation at a time, retaining the current quota, elapsed time or an absorbing overflow symbol, and the bit prefix. At the first quota use the negative-binomial mass through \(T_*\) and its complementary tail. At each next transition enumerate the at most \(H\) written gap values and all resulting nonoverflow times, putting the omitted mass at overflow. A path that has passed \(T_*\) has zero at every remaining observation. Positive-geometric sum masses with \(d\) waits and time \(v\) have numerator \(\binom{v-1}{d-1}(B-1)^{v-d}\) over \(B^v\), for \(v\ge d\). At every layer there is a common denominator dividing \(B^{kT_*}\prod_i c_i\), also for tail entries. For the ideal law the modular wait probabilities at representatives \(j=1,\ldots,M\) are \(B^{M-j}(B-1)^{j-1}/(B^M-(B-1)^M)\). Tabulate the first \(H\) convolution powers, average within each progression, and transfer along the \(M\) residues while retaining the word prefix. A common denominator divides \(M(B^M-(B-1)^M)^{kH}\prod_i c_i\). This computes the original ideal law directly on the factored grid.

Both denominators have \(O(K^4)\) bits. Tables have at most \(k(2K+1)(T_*+2)2^k\) entries in the physical calculation, with at most \(H(T_*+2)\) terms per transition. The modular calculation needs at most \(O(HM^2+k2^k M^2+kHM)\) arithmetic operations after choosing common denominators. Binomial coefficients and integer powers can likewise be tabulated within these polynomial scales or recomputed by binary powering and products of at most \(T_*\) integers. Since \(2^k,k,n,M,H\le K\), even schoolbook arithmetic, forming the final common denominators and drawing from the integer cumulative weights costs \(O(K^{30})\) expected bit operations, well below \(1/\gamma\). Thus the ordinary runtime has polynomial dependence on \(k,L\) even for the exact physical word.

Finally, the same tests quantify what can be learned on a miss. For a written tolerance \(0<\epsilon\le1\), decrease \(\eta\) further to at most \(\epsilon/(2k)\). They cost \(\operatorname{poly}(k,L,1/\epsilon)\). On the smaller role the probability of even one residual flag is at most \((k-1)\eta\); otherwise the ideal bits are independent and fair. Consequently the certified physical word is within \((k-1)\eta+e_*\) of independent fair bits on that role. The larger roles and the size-one role have the public baselines described above. A factor found during the preliminary tests is verified by division. This alternative distinguishes the useful factor discoveries from the exact sampling of the written observations.
