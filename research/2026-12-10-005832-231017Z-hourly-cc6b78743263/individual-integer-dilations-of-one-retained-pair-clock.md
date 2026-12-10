# Individual integer dilations of one retained pair-count clock

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with fixed known \(R\). Write \(G=\lceil n^{1/4}\rceil,\ s=\lceil\sqrt n\rceil\). Take an even \(M\asymp G^3\) with fixed known scale bounds and put \(P=4M,\ N=M^2\). A session retains one independent uniform integer \(T\in[N,2N)\) and one grid size \(B\) chosen uniformly among \(1,p-1,q-1,(p-1)(q-1)\). Choose a positive integer base scale \(m\) when opening the session. Each record requests a scale \(r=\ell m\), for a positive integer \(\ell\). At this scale draw a fresh gap \(D=1+\operatorname{Bin}(r^2T,B^{-2})\). On a fresh independent success path of rate \(1/B\), with success times \(T_j\), return the four bits
\[
 X_i=\mathbf1_{\{T_{K_r+iD}\le (K_r+iD)s,\ [T_{K_r+iD}]_{rP}<rP/2\}},\quad 0\le i\le3,
 \qquad H_r=2r^2M^2+1,\quad K_r=5^{16}(16nrP(4H_r+1))^8.
\]
Here the brackets denote the least nonnegative residue. The same \(D\) specifies all three gaps within a record. Pilot counts and waiting paths are drawn afresh between records conditional on the session values. In particular the agreement of \(X_0,X_1\) agrees with the observation in the dilation receiver. [Receiver with one retained pilot across its entire scale menu](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md)

**Theorem.** Fix \(0<\delta<1\) and put \(Q=P/\gcd(m,P)\). There is an exact unconditional online sampler for every adaptive sequence of requests in this session satisfying \(1\le\ell\le QG^{-\delta}\). With \(S\) the number of records at a stopping time of finite mean, the expected work is \((1+\mathbb E S)\operatorname{poly}(\log(2n),\log(2m))\), in addition to the caller's work. For \(M=2\cdot3^e\asymp G^3\), every individual scale in the receiver's logarithmic menu can be the base of such a session, including its largest scales. This permits any number of records at the chosen address with the very same hidden integer pilot.

## Assigning exact lattice phases inside full blocks

Test \(s,s+1\) for a proper divisor, using known-factor simulation on a hit and on a fixed initial range. Consider the smaller stochastic grid \(B=p-1\). It satisfies \(B\asymp_R G^2\) and \(B\le s-2\). The mathematical coupling uses the integers
\[
       q_0=PB,\qquad g=\gcd(m,q_0),\qquad q'=q_0/g.
\]
In particular \(Q\mid q'\), since \(\operatorname{lcm}(m,P)\mid\operatorname{lcm}(m,q_0)\) and both can be divided by \(m\). Draw independent \(v'\) uniform on \([1,2)\) and \(A,E\) uniform on \([0,1)\), and keep all three. Partition \([N,2N)\) into blocks using integer multiples of \(q_0\) as cuts. Select the block containing \(Nv'\).

For a complete block with left endpoint \(u\), put \(k=\lfloor q'A\rfloor\) and take \(x_0\) to be the least residue of \((m/g)^{-1}k\bmod q'\). Define
\[
                         T=u+x_0+q'\lfloor gE\rfloor .                        \tag{1}
\]
If \(q'=1\), use \(x_0=0\). The first index is uniform among \(q'\) residues, whose permutation by the modular inverse preserves uniformity. Independently the second index ranges uniformly from zero to \(g-1\). Thus all \(q_0\) integers in this block have the same mass. On a clipped block \([l,h)\) use \(T=l+\lfloor(h-l)E\rfloor\). The block selection probabilities are their lengths divided by \(N\), so \(T\) is exactly uniform on the required integers on this role. In every complete block
\[
       mT/q_0\equiv k/q'\pmod1,\qquad
       \|rT/q_0-\ell A\|\le \ell/q'\le G^{-\delta},\qquad
       |T/N-v'|\le q_0/N=O_R(G^{-1}),                                       \tag{2}
\]
where \(\|\cdot\|\) is circle distance to zero. The reference below uses \(\ell A\) rather than the rounded phase. All rounding in (1) uses the single base \(m\) chosen for the session.

If \(v'\) is within \(Ps/N\) of 1 or 2, factor and draw the whole session directly at the pilot just defined, including the clipped-block rule. This preparatory factor gate costs \(O_R(G^{-1})\) times the expected factorization cost. Otherwise the selected block is complete for every possible smaller grid, so (2) holds without computing \(q_0\) on the ordinary branch.

## Conditional simulation at the requested multiple

Conditional on the retained variables in the interior, each reference record draws a fresh uniform circle anchor and independent standard normals \(Z_0,Z_1,Z_2,Z_3\). Use successive circle displacements
\[
                  \ell A+\tau'Z_0+\tau' Z_i,\qquad i=1,2,3,
                  \qquad \tau'=(M/P)\sqrt{v'} .                             \tag{3}
\]
The normal \(Z_0\) is shared within this record. The shift, variance and all reference samples are public given the retained variables. Every half-word has a constant positive probability lower bound \(\rho\) uniform over the retained values and the request. Indeed \(1/4\le\tau'\le\sqrt2/4\), and the density of a wrapped normal of any such standard deviation has a positive lower bound by the nearest integer lift. The independent uniform anchor pays the precision of deciding the bits. Computing \(\ell A\) costs an additional \(O(\log(2+\ell))\) initial guard bits.

With factors given, simulate a joint reference and physical record at the actual \(T\) from (1). Write \(b=B/(rP)\) and \(\tau=\sqrt T/P\), so \(b=O_R(1/(rG))\) and \(\tau\in[1/4,\sqrt2/4]\). Apply the exact local couplings to the binomial pilot count and, conditionally on \(D\), the three negative-binomial waiting times \(W_i\) at the gaps. Their standardized normal marginals are independent at these fixed retained values. The binomial variance is \(\gg_R r^2G^2\), and \(D\gg_R r^2G^2\) outside an exponentially small binomial lower tail. Hence a failure among the local comparisons has probability \(O_R((rG)^{-2/5})\). On matches integer rounding gives
\[
   bD=rT/(PB)+\tau\sqrt{1-B^{-2}}Z_0+O(b),\qquad
   |b\sqrt D-\tau|=O_R(b|Z_0|+b^2).
\]
The second estimate follows by multiplying the first by \(b\) and dividing the difference of squares by \(b\sqrt D+\tau\). Each \(W_i/(rP)\) lies within \(1/(2rP)\) of \(bD+b\sqrt{D(1-1/B)}Z_i\). Since \(|\tau-\tau'|=O_R(q_0/N)\), these expressions and (2) bound the expected coordinate errors in circle distance on the matches by \(O_R(\ell/q'+q_0/N+b+1/B)\). This uses bounded moments of the independent normals, dropping exceptional indicators when bounding nonnegative errors. [Computable binomial and waiting-time couplings](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

Couple the anchor as usual by its cropped uniform residue and jitter it by a uniform fraction of a grid step on the circle. Crop failure and deadline failures cost \(O((n+H_rs)/K_r+rP/\sqrt{K_r})\), uniformly in the pilot and scale. A half-bit changes with probability at most twice the displacement error from the independent circle anchor. Summing across the fixed number of sites gives conditional word mismatch at most \(O_R(G^{-2/5}+G^{-1}+G^{-\delta})\) for every admissible request. The coupling uses the original integer horizon \(r^2T\). [Anchor and physical deadline correction](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md#the-same-frequency-and-amplitude-across-all-scales)

Choose a fixed rational \(0<\eta<\min(\delta,2/5)\). Until factor discovery use an independent \(\gamma=2^{-\lfloor\eta\lfloor\log_2G\rfloor\rfloor}\) gate for each requested record. On closure return the reference word. On the first opening factor, compute the session's \(T\) by (1), and emit the residual distribution \(\nu+(P_{\rm phys}-\nu)/\gamma\) at these same retained values. Here \(\nu,P_{\rm phys}\) are the conditional reference and physical word laws at this request. For large \(n\) their known-factor coupled mismatch is below \(\rho\gamma/16\). Fresh trials of the two oriented mismatch events and the fixed-gap linear and odds factories draw the residual in \(O(1/\gamma)\) expected trials. Its mixture with the closed branch is exactly \(P_{\rm phys}\). Cache the factors and \(T\), and use direct conditional physical draws from then on. Thus, conditional on the retained values and every earlier internal history, the next visible kernel is the physical one at the same \(B,T\). This proves the required adaptive joint law. At size one draw a uniform \(T\) once and use the deterministic records given \(T\). Each larger role also retains one uniform \(T\) and uses the zero word with the rare any-hit correction, bounded above by \(4(s+1)^2/K_r\) conditional on its pilot and request. Cache the factors after the first opening there as well. [Exact first-opening residual and adaptive caching](persistent-pilot-records-on-one-pair-count-grid.md#correcting-and-retaining-the-physical-pilot)

Each known-factor trial costs polynomial expected bit work in the written sizes, using binary binomial draws, waiting-time bisection and the local density comparisons. Computing (1) takes modular arithmetic on \(O(\log n+\log(2m))\)-bit integers and three lazy-real locations. The block selection has \(O(1+N/q_0)\) boundaries for \(v'\), and the two index floors have at most \(q'+g+2=O(Ps)\) boundaries for \(A,E\). All three uniforms have bounded density on intervals of length one. The unconditional extra precision above \(O(\log n)\) initial bits has a geometric tail. This one-time computation may be charged in full even if the first opening depends on earlier observations. Subsequent comparisons use fresh independent anchors and uniform thresholds with precision costs bounded uniformly at the retained values. Verified factorization has expected cost \(n^{o(1)}\), paid by the two inverse-power gates. Summing over the rounds actually requested proves the work bound since \(\ell\le Q\le P\). The internal flags and factor discoveries remain private.

## Applying the sampler to the dyadic address list

Choose \(M=2\cdot3^e\) with \(e\ge0\) so that \(M\asymp G^3\), for example the least such value at least \(G^3\). Then \(P=8\cdot3^e\). The receiver uses the scales 1, 2 and \(2^j,2^j-1,2^j+1\) through \(j=\lceil\log_2(16(Ps)^2)\rceil=O(\log(2n))\). For a pure power of two the gcd with \(P\) is at most 8. The neighboring integers at \(j\ge1\) are odd and divide \(4^j-1\). Since \(v_3(4^j-1)=1+v_3(j)\), each such neighbor has gcd with \(P\) at most \(3j\). Indeed, for \(3\nmid k\), the factor \((4^k-1)/(4-1)\) is \(k\bmod3\). On cubing a value congruent to 1 modulo 3, the extra factor \(x^2+x+1\) has valuation exactly one. This proves the identity by removing the powers of 3 in \(j\).

Hence \(Q\gg G^3/(1+\log(2n))\) at every address in the menu, and \(\ell=1\) is admissible at each for large inputs. The sampler supplies the physical agreement bit at every individual address, even for a session held at that address for an adaptive number of records. It also supplies multiple addresses in a single session when they satisfy the stated common-base bound. The full factor receiver uses one integer pilot across the entire menu, including scales of order \((Ps)^2\). Successive base sessions draw independent pilots and grids. The phase lifting in the receiver uses the same rational angle at every address.
