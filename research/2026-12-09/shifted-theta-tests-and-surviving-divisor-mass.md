# Shifted theta tests and the mass of surviving divisor pairs

Let \(U\le N\le2U,\ 3\nmid N\), let \(M=H^2\) be the smallest power of nine above \(2U\), and put \(q=2M,\ m=\lceil\log_2 q\rceil\). Thus \(N<M\le18U\). At a physical index \(j\) the integer whose divisor sum is read is \(l=N+jH>0\). Write \(a_D(l)\) for the part of \(\sigma_1(l)\) contributed by unordered factor pairs with both members greater than \(D\), for an integer \(D\ge1\). The unmodified divisor weight obeys the same lower bounds below. [Physical half-rows and the exact small-divisor subtraction](physical-divisor-subtraction-and-squared-cusp-readings.md)

## The phase and height hypothesis

Take an integer \(S=H^{o(1)}\) at least \(m+D+10\). For \(j\ge0\) consider finite linear combinations \(F(j)\), normalized by \(F(0)=1\), of functions
\[
 {\boldsymbol 1}_{j\equiv r\ (k)}\ e(j\theta)e^{-vj}
                  \prod_{\nu=1}^{h} g_{W_\nu}(j),\qquad
 g_W(j)=\frac{\sum_{s\ {\rm odd}} e^{-s^2/(2W^2)}e(js/(2H))}
                 {\sum_{s\ {\rm odd}}e^{-s^2/(2W^2)}} ,
 \quad e(x)=e^{2\pi i x}.
\]
Use \(1\le k\le S,\ 0\le h\le2,\ 1\le W_\nu\le S,\ 1/(HS)\le v\le S/H\), and assume \(\|\theta-a/c\|_{\mathbb R/\mathbb Z}\le S/H\) for some \(1\le c\le S\). The sum of the absolute values of the coefficients is at most \(e^S\). Each term can use its own data; the same term is used at every \(j\). This includes physical half-rows at small rational phases near the stated heights, and a separately supplied product at the same index if its combined parameters satisfy these bounds. The hypotheses allow any choice depending on \(N\). They do not charge or supply a same-index product of two readings.

## Two classes in the pentagonal index

Choose a prime \(S^3<p<2S^3\) coprime to \(3N\). Such a choice exists for large \(H\) by the prime number theorem, since at most \(\log_2(3N)=O(m)\) primes are excluded. In particular \(p>D\). For any positive integer \(L\) coprime to \(p\), let \(1\le b_L<p\) solve \(HLb_L\equiv-N\pmod p\). Set \(P(t)=t(3t-1)/2\) and define
\[
 h^{(L)}_{Lb_LP(t)}
     ={\boldsymbol 1}_{t\equiv0\ (p)}
       -{\boldsymbol 1}_{t\equiv1\ (p)},\qquad t\in\mathbb Z,
\]
with value zero at other indices. The integer \(P(t)\) is nonnegative, and equality \(P(t)=P(t')\) implies \((t-t')(3(t+t')-1)=0\). Hence these definitions give values in \(\{-1,0,1\}\), with \(h^{(L)}_0=1\). At every negative-coefficient index \(j\), \(P(t)\equiv1\pmod p\) and \(p\mid N+jH\). The cofactor is at least \(N/p>p>D\), so
\[
              a_D(N+jH)\ge N/p\quad\text{when }h_j^{(L)}=-1 .             \tag{1}
\]
The two classes are chosen to ensure this divisibility on every required site, without needing a small divisor of \(N\).

Here is the analytic estimate used twice below. After expanding the progression indicator into \(k\) additive characters, the rational part of a tested phase has a reduced denominator \(c'\le S^2\). The absolute coefficient sum in this expansion is one. At fixed Gaussian offsets the phase equals \(a'/c'+\delta\) modulo one. Parameterize the \(j\)-sum by \(t\) as above. Its periodic multiplier
\[
 f(t)=({\boldsymbol 1}_{t=0\ (p)}-{\boldsymbol 1}_{t=1\ (p)})
                 e(a'Lb_LP(t)/c')
\]
has period \(B=2c'p\) and zero mean. Indeed \(P(t)\bmod c'\) depends only on \(t\bmod 2c'\), and both selected classes cover each such residue once by CRT. Put \(z=Lb_L(v-2\pi i\delta)\). The remaining factor is
\(\exp[-zP(t)]=e^{z/24}\exp[-(3z/2)(t-1/6)^2]\).
Expand \(f\) on its finite period, whose normalized Fourier coefficients have modulus at most one, and apply Gaussian Poisson summation. The zero frequency vanishes. All absolute values together are at most
\[
 C e^{\Re z/24}|z|^{-1/2}
       \sum_{n\ne0}\exp\!\left[-\frac{2\pi^2}{3B^2}
                              \Re(1/z)n^2\right].                       \tag{2}
\]
Each integer frequency \(n/B\) belongs to exactly one finite Fourier residue; the spatial shift contributes a phase of modulus one. The Gaussian formula is valid for \(\Re z>0\) by analytic continuation from positive reals. For Gaussian offset tails one may instead bound the entire \(t\)-sum by \(C(1+(Lb_Lv)^{-1/2})\), directly from \(P(t)\gg t^2\) at \(t\ne0\).

With \(L=1\), retain Gaussian offsets \(|s|\le H^{1/4}\). Their complement has probability \(O(\exp[-\Omega(H^{1/2}/S^2)])\) for each Gaussian. On the retained offsets \(|\delta|\le S/H+H^{-3/4}\), \(B\le 4S^5\), and
\[
 \frac{\Re(1/z)}{B^2}
      =\frac{v}{Lb_L B^2(v^2+4\pi^2\delta^2)}
      \ge H^{1/2-o(1)} .
\]
As \(\log\) of the prefactors in (2) is \(O(m+S)\), even after combining all tested terms one obtains
\[
                    \left|\sum_{j\ge0}h^{(1)}_j F(j)\right|
                        \le \exp[-H^{1/2-o(1)}].                        \tag{3}
\]
Consequently the actual nonnegative integer array \(a_D(N+jH)\) admits another nonnegative integer array giving this small discrepancy up to a factor \(\Delta\), but changing the central value by \(\Delta\). Add \(\Delta h^{(1)}\) at \(j\ge0\) and leave negative physical indices unchanged. Equation (1) permits any integer \(1\le\Delta\le N/(2p)\). The proof gives a competitor among histograms of polynomial growth. It makes no claim that the second array itself is a divisor sequence. A finite competitor cut off after \(j=J\) incurs additional error at most \(C\Delta e^S HS e^{-J/(HS)}\), using the absolute real-axis bound on the tested functions.

## Many disjoint dilations and the target fraction

Assume now that \(F(j)\) is real and nonnegative for \(0\le j\le J=\lfloor HR_0\rfloor\), where \(R_0=S^{30}\). For each prime \(L\in[H/R_0,2H/R_0]\), one has
\[
               \left|\sum_{0\le j\le J}h^{(L)}_j F(j)\right|=o(1)       \tag{4}
\]
uniformly. Indeed \(L>p\) for large \(H\). Retain offsets through \(S^3\), at total discarded Gaussian probability \(O(e^{-\Omega(S^4)})\). Even before accounting for their small probability, the absolute \(t\)-sum costs \(O(1+\sqrt{R_0 S})\). In the core \(|\delta|\le 2S^3/H\), \(B\le4S^5\), and (2) has \(\Re(1/z)/B^2\gg R_0/S^{20}\). Also \(\Re z=O(S^4/R_0)\). These exponential savings dominate \(e^S\) and all prefactors. Cutting the resulting sum at \(J\) costs \(O(e^S HS e^{-R_0/S})\).

The positive part of each detector includes \(j=0\). By (4), \(\sum_{0<j\le J:\ h^{(L)}_j=-1}F(j)\ge1-o(1)\). Every nonzero index for this detector is divisible by \(L\). Distinct primes in the indicated interval have product larger than \(J\), since \(R_0^3=o(H)\), so their nonzero supports in the tested range are disjoint. There are \(\gg H/(R_0\log H)\) such primes. Using (1) and \(p,R_0=H^{o(1)}\) gives
\[
          \sum_{1\le j\le J} a_D(N+jH)F(j)
             \gg \frac{NH}{pR_0\log H}=N H^{1-o(1)}.                   \tag{5}
\]
As \(a_D(N)\le\sigma_1(N)\le N(1+\log N)\), its fraction of the nonnegative mass on \(0\le j\le J\) is at most \(H^{-1+o(1)}\). The same conclusion holds on the full physical progression when the other contributions are nonnegative, and for \(|F|\) in the denominator under the stated local positivity assumption. This is a statement about a diagonal coefficient function. Nonnegative intensities such as \(|F_0(j)|^2\) fit when the resulting differences of phases, summed heights, any joint progression guards and the coefficient budget meet the hypothesis. For literal linear combinations of odd-grid half-rows, signs at remote multiples of \(H\) matter. [Signed response and the odd-grid sign](physical-cusp-phase-filters-and-off-target-divisor-pairs.md#absolute-leakage-and-positivity)

## Signed absolute mass at arbitrary phases

A complementary assertion needs no near-rational phase condition or positivity. Use the arbitrary-phase one-Gaussian model of the [finite-rank test](physical-cusp-phase-filters-and-off-target-divisor-pairs.md#a-fixed-filter-must-respond-at-another-integer). Keep its notation \(P,R,k,S_0\), where \(S_0=\lceil16(D+m+k+2)^3\rceil\), \(k=\lceil\log_2(4R)\rceil\), and assume \(k\log S_0=o(\log H)\). Let \(C_*=S_0^{2k}\) and \(B_*=1+\max_i(V_i+W_i)\). Take \(R_1=\lceil256(C_*+1) B_*\rceil=H^{o(1)}\). For each prime \(L\in[H/R_1,2H/R_1]\), repeat the bit-indexed CRT construction of that proof with \(HL\) in place of \(H\). Its \(2^k\) positions \(t_a<C_*\) are distinct; the small forcing primes are coprime to \(L\). At every nonzero ordered difference \(j=L(t_a-t_b)\), \(N+jH\) has a divisor in \((S_0/2,S_0]\). Here \(|j|\le H/128\), so \(N+jH\ge U-18U/128>U/2\), making the cofactor larger than \(S_0\).

For the matrix test use variable \(z\) in \(F(Lz)\). On \(|z|\le2(C_*+1)\), the Gaussian and height factors in each \(E_{V_i,W_i}(Lz)\) remain bounded by absolute constants since \(L(C_*+1)B_*/H\le1/128\). The degree-\(P\) Taylor approximation, rank at most \(R\), and trace proof go through unchanged; the phases now are \(L\theta_i\). Thus some nonzero such index has \(a_D(N+jH)|F(j)|\ge U/(6S_0\sqrt R)\). No nonzero signed index in this range is divisible by two of the dilating primes. Adding one contribution per prime gives
\[
        \sum_{\substack{0<|j|\le H/128\\N+jH>0}} a_D(N+jH)|F(j)|
            \gg \frac{UH}{S_0\sqrt R\,R_1\log H}
            = U H^{1-o(1)} .                                           \tag{6}
\]
This controls absolute mass even for signed filters; the signed sum may use cancellation. The log-product condition includes the quarter-scale budgets specified in the finite-rank note. The subpower-width and height assumptions remain in force. The broad single-row construction there illustrates what happens when the width reaches the numerical scale of \(H\).
