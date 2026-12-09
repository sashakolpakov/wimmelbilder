# Reading one contiguous block inside a labeled prime

In the prescribed-digit prime experiment, observing one additional contiguous block of binary digits improves the best absolute correlation with any one nonconstant tag by at most \(O(\exp(-cS^{3/2}))\) over the four masks of the lowest three bits. Here \(S\) is the combined bit parameter of the prime sampler. The block can have up to \(K S\) digits for any fixed \(K\). Its position can depend on the selected prefix and suffix. The error is smaller than \(\exp(-A Q_N)\) for every fixed \(A>0\) as \(N\) grows, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## Experiment and comparison

Let \(N=pq\) be a product of distinct odd primes and condition on the good two-tag table. Set \(H\ge N\), \(M=2^b\) with \(b\ge3\), \(S=\lceil\log_2(2NMH)\rceil+g\), \(L=C S^3\) and \(X_0=2^L\), with the fixed large \(C\) of the prime sampler. Select the \(g\)-bit prefix index \(j\) and odd suffix \(a\bmod M\) with any joint law before drawing the fresh row. Run the sampler to acceptance at that cell. The resulting \(W\) is uniform over the primes in an interval \(\mathcal I_j=[X_j,X_j+Y_j)\subset [X_0,2X_0)\) with \(W\equiv a\bmod M\), where \(Y_j\asymp X_0 2^{-g}\). The original tags are \(\chi_s(W)=(W/s)\) for the three nontrivial character words, of conductors \(s=p,q,N\). All statements can be conditioned on a prior history independent of the fresh row. [Prime sampler, interval trimming and conditional law](labeled-primes-with-prescribed-binary-digits.md)

In each cell choose a block \(Z=\lfloor W/2^\ell\rfloor\bmod 2^k\), \(0\le k\le KS\), from the \(L+1\) binary positions. Allow \(\ell,k\) and any real score \(f(j,a,Z)\in[-1,1]\) to depend on the cell. Randomized choices made before the fresh row are covered by conditioning. Write \(\mathcal D\) for the four real characters on odd residues modulo 8, including the principal one. Uniformly over cell laws and nontrivial \(s\), for a constant \(c>0\),
\[
0\ \le\ \sup_{\ell,k,f}\left|\mathbb E[\chi_s(W)f(j,a,Z)]\right|
      -\max_{\eta\in\mathcal D}\left|\mathbb E[\chi_s(W)\eta(a)]\right|
 \ \ll_K\ \exp(-c\sqrt{\log X_0}).
\tag{1}
\]
The left inequality holds because a score can ignore the block. In particular, if the original end-mask theorem bounds the correlations for a regular word at modulus \(NM\) by its analytic error, (1) bounds the correlation with the added block on the same scale \(\exp(-\Omega(S^{3/2}))\). [Four-mask comparison and meaning of a regular word](four-masks-for-the-ends-of-a-prime-reading.md)

## One common modulus and the number of accepted primes

Put \(T=\sqrt{\log X_0}\) and \(E=\exp(\rho T)\) for a sufficiently small fixed \(\rho>0\). Let \(M_0=2^{\lfloor\log_2 E\rfloor}\). In the estimates below \(S\) is sufficiently large that \(M\mid M_0\). Indeed \(b,g,\log N,k=O_K(S)=o(T)\). Finitely many smaller parameters can be absorbed into the constant in (1). Use the **same** enlarged modulus \(Q'=NM_0\) throughout the prime-count comparisons.

For any subinterval \(\mathcal J\subset [X_0,2X_0)\) and reduced residue \(u\bmod Q'\), the prime count is
\[
 \frac{I(\mathcal J)-\chi_*(u) I_\beta(\mathcal J)}{\varphi(Q')}
       +O(X_0 e^{-c_0 T}),\qquad
 I(\mathcal J)=\int_{\mathcal J}\frac{dt}{\log t},\qquad
 I_\beta(\mathcal J)=\int_{\mathcal J}\frac{t^{\beta-1}\,dt}{\log t}.
\tag{2}
\]
Omit the second term if \(Q'\) has no exceptional character. Subtract the prime-count formulas at the two endpoints, absorbing at most two endpoint primes in the error. This absolute estimate also applies to a short or clipped interval. Choose \(0<\rho<c_0/8\). A real exceptional character, if present, decomposes as \(\chi_{s_*}\psi\) on the odd and dyadic parts. The odd part is nonprincipal because the real dyadic characters have no exceptional real zero. On \(U_N\) every nonprincipal real character is one of the three words. The dyadic part \(\psi\) depends only on the residue modulo 8. [Montgomery and Vaughan, Corollary 11.20](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=400) · [Dyadic zero argument](labeled-primes-with-prescribed-binary-digits.md)

Let \(P_{ja}\) be the actual number of accepted primes in the cell. Sum (2) over \(u=(z,r)\), \(z\in U_N\), \(r\equiv a\bmod M\) modulo \(M_0\). All these \(r\)'s are odd, and their number is \(\varphi(M_0)/\varphi(M)\). Primes in the interval exceed \(N\). In the unsigned sum, the exceptional term cancels by orthogonality on \(U_N\). In the sum weighted by \(\chi_s(z)\), the ordinary term cancels and the exceptional term survives precisely for \(s=s_*\). Since \(I(\mathcal I_j)\asymp X_0 2^{-g}/\log X_0\), define
\[
 \epsilon_0= N M_0\,2^g(\log X_0)e^{-c_0 T}.
\]
Then
\[
 P_{ja}=\frac{I(\mathcal I_j)}{\varphi(M)}(1+O(\epsilon_0)),\qquad
 \mathbb E[\chi_s(W)\mid j,a]=
 -{\bf1}_{s=s_*}\psi(a)\theta_j+O(\epsilon_0),\quad
 \theta_j=\frac{I_\beta(\mathcal I_j)}{I(\mathcal I_j)}.
\tag{3}
\]
In the absence of an exception the indicated main term is zero. The same convention applies below. The normalizer in every conditional expectation is \(P_{ja}\); the prescribed experiment retains its chosen cell distribution. Using \(Q'\) for (3) avoids any need to identify exceptional zeros across different moduli.

## Blocks near either end

Fix a cell and write \(B=2^{\ell+k}\) for the period. When \(B\le E\), it divides \(M_0\), so the score is constant on each dyadic residue \(r\bmod M_0\). In the preceding calculation insert this bounded weight in the sum over \(r\). If the exceptional term survives, it is multiplied by the arithmetic mean of the score over the compatible \(r\)'s. The normalized error is still \(O(\epsilon_0)\). Consequently the absolute signed expectation in the cell is at most \({\bf1}_{s=s_*}\theta_j+O(\epsilon_0)\). This includes overlap with the original suffix.

When \(B\ge X_0/E\), partition \(\mathcal I_j\) at multiples of \(B/2^k\). There are at most \(2+2^k Y_j/B=O(1+2^k E)\) nonempty pieces, and the score is constant on each. Use (2) at \(Q'\) on each piece and sum as in (3), dividing only once by \(P_{ja}\). The surviving signed density is proportional to \(-\psi(a)t^{\beta-1}/\log t\), which has constant sign throughout the cell. Hence the absolute contribution from the weighted main terms is at most \({\bf1}_{s=s_*}\theta_j(1+O(\epsilon_0))\). The accumulated normalized error is \(O((1+2^k E)\epsilon_0)=\exp(-\Omega(T))\). This estimate accounts for endpoints clipped by the original prefix. It bounds the best absolute correlation even if the magnitude of the exceptional density changes across a cell.

## Interior blocks and the exact denominators

Take \(E<B<X_0/E\) and \(k\ge1\). As a \(B\)-periodic function of the integer argument, the score \(F\) is constant on \(2^k\) consecutive intervals of length \(m=B/2^k\) in each period. For \(e_d(t)=\exp(2\pi i t/d)\), its normalized Fourier coefficients factor as
\[
 \widehat F(h)=\frac1B
 \left(\sum_{r=0}^{2^k-1}f(j,a,r)e_{2^k}(-hr)\right)
 \left(\sum_{u=0}^{m-1}e_B(-hu)\right),\qquad 0\le h<B.
\tag{4}
\]
If \(h\ne0\) and \(2^k\mid h\), the second factor is zero since \(e_B(-hm)=1\) and \(e_B(-h)\ne1\). Thus every nonconstant surviving mode has reduced dyadic denominator
\[
                  d=B/\gcd(h,B)\ \ge\ B/2^{k-1}.
\tag{5}
\]
For \(k=1\), only odd nonzero harmonics can survive. The normalized Fourier coefficients of one interval have absolute sum \(O(1+\log B)\): at \(h\ne0\) the geometric sum divided by \(B\) is bounded by \(1/(2\min(h,B-h))\). The triangle inequality over \(2^k\) intervals gives \(\|\widehat F\|_1\ll 2^k(1+\log B)\). Its constant coefficient has magnitude at most one.

For a nonconstant mode expand \(1_{W\equiv a\bmod M}\) in additive characters \(e_M(vW)\), with coefficient absolute sum one. Expand the primitive character \(\chi_s(W)\) in additive characters \(e_s(uW)\) at \(u\in U_s\), with coefficient magnitudes \(1/\sqrt s\) and absolute sum at most \(\sqrt s\). The latter identity follows from the quadratic Gauss sum at each prime dividing \(s\) and CRT; the zero frequency vanishes at every such prime. Thus each resulting prime sum has phase frequency
\[
                         h/B+v/M+u/s.
\]
For large \(S\), (5) implies \(d>M\), since \(E/2^k>M\). Adding \(v/M\) to the reduced dyadic frequency keeps its numerator odd modulo \(d\). The addition of \(u/s\) then gives reduced denominator **exactly** \(ds\), since \(s\) is odd and \((u,s)=1\). Also \(ds\le B N<X_0\), since \(N<E\). These checks exclude both aliasing with the prescribed suffix and cancellation of an odd conductor prime.

Vaughan's Theorem 3.1 bounds \(\sum_{p\le t}(\log p)e(\alpha p)\) by an absolute constant times \((t/\sqrt q+t^{4/5}+\sqrt{tq})(\log t)^4\) at an exact reduced rational frequency of denominator \(q\le t\). Apply it with \(q=ds\) at every endpoint \(t\in[X_0,2X_0]\). Partial summation with \(1/\log t\) on \(\mathcal I_j\) bounds the corresponding unweighted interval sum by
\[
  O\!\left(X_0(\log X_0)^3
         \left((ds)^{-1/2}+X_0^{-1/5}+\sqrt{ds/X_0}\right)\right).
\]
This uses an absolute endpoint bound even when the interval is short. [Vaughan, *The Hardy–Littlewood Method*, second edition, Theorem 3.1 and proof, pp. 27–29](https://djvu.online/file/y04IjoKF754hT) · [Bhakta et al., Lemma 3.13, with the prime weights and denominator range](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/plms.12520)

After summing Fourier coefficients and dividing by the actual prime count in (3), the total absolute contribution of all nonconstant modes is
\[
 \ll 2^k (1+\log B)(\log X_0)^4\,2^g M
 \left(\sqrt{2^{k}/B}+\sqrt s\,X_0^{-1/5}
                     +s\sqrt{B/X_0}\right).
\tag{6}
\]
The \(\sqrt s\) from the Gauss expansion cancels in the first summand and is paid in the other two. In this range both \(B^{-1/2}\) and \(\sqrt{B/X_0}\) are at most \(e^{-\rho T/2}\), while \(2^k,2^g,M,s\) and the logarithmic factors together are \(\exp(o(T))\). Thus (6) is \(\exp(-\Omega(T))\). The constant mode contributes \(\widehat F(0)\mathbb E[\chi_s(W)\mid j,a]\), which is bounded in magnitude by (3). For \(k=0\) there is only this constant mode.

All three period ranges now give the uniform cell bound \({\bf1}_{s=s_*}\theta_j+O_K(e^{-cT})\). Average over the chosen cells. For the exceptional word, taking the single mask \(\psi(a)\) gives absolute correlation at least \(\mathbb E\theta_j-O(\epsilon_0)\) by (3). For a regular word at \(Q'\), the cell bound alone suffices. This proves (1), with the same four publicly testable masks as before. The comparisons concern the uniform prime within each selected cell and one contiguous block on that prime. They give no procedure for using the entire unrestricted string of digits to find a conductor.
