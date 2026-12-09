# A public quadratic-character predictor at a random lag

Let \(N=pq\) for distinct odd primes. Choose a prime \(B\equiv1\bmod4\) coprime to \(N\) with public Jacobi symbol \((B/N)=-1\). Using \(d=B\) as the naming unit designates the prime \(p\) at which \(B\) is a square. With \(\chi=(\cdot/B)\), quadratic reciprocity then gives \(\sigma=\chi(q)=-1\).

**Draw \(t\) uniformly from \(1,\ldots,B-1\) and return the pair \((t,S)\) with \(S=\sigma\chi(t)\).** This uses integer rejection for the uniform draw and one Legendre symbol, in expected polynomial work in \(\log(NB)\). Its exact correlation with the cofactor cosine is
\[
                \mathbb E[S\cos(2\pi qt/B)]=\frac{\sqrt B}{B-1}.
\]
Indeed, writing \(e(x)=\exp(2\pi ix)\), the quadratic Gauss sum \(\sum_{t=1}^{B-1}\chi(t)e(kt/B)\) equals \(\chi(k)\sqrt B\), with \(\chi(k)=0\) when \(B\mid k\). The same character evaluation was used for the squared two-posterior echo. Here the sampled quantity is an explicit sign at a single random lag. [Quadratic projection of the echo](quadratic-naming-and-resolving-echo-calibration.md) · [Murty and Pathak, Theorem 1.1](https://ncatlab.org/nlab/files/RamMurtyPathak-GaussSum.pdf#page=1)

## Sharp bound from knowing the quadratic class

Suppose a rule learns about an unknown \(k\bmod B\) only that \(\chi(k)=\sigma\). For uniform nonzero \(t\), it can use any randomized response in \([-1,1]\), with conditional mean \(g(t)\). Its worst-case correlation over that class is at most \(\sqrt B/(B-1)\). To see this, the uniform class average of \(\cos(2\pi kt/B)\) at each \(t\ne0\) is
\[
       m_t=\frac{-1+\sigma\chi(t)\sqrt B}{B-1}.
\]
This follows by inserting the class indicator \((1+\sigma\chi(k))/2\) on the units and using the Gauss sum. The worst-case correlation is at most the class average \(\mathbb E_t[g(t)m_t]\), which is at most \(\mathbb E_t|m_t|=\sqrt B/(B-1)\). The displayed public rule attains this bound separately for **every** \(k\) in the class. Thus this correlation by itself gives equal scores to all those frequencies. Even if the rule selects a different distribution of nonzero \(t\) using the class alone, the class-average argument bounds its worst case by \(\max_t|m_t|=1/(\sqrt B-1)\).

## Correlation with the actual bin-one posterior

Take an integer \(U\) with \(4/5\le\alpha=U/p<1\) and \(c_t=\operatorname{round}(Nt/B)\). Let \(J\) be the harmonic of the stride-one width-\(U\) Fejér reading conditional on the first bin \(h=1\). Its weights are \(\Pr(J=j)=\alpha |D_U(j/p-1/U)|^2\) on \(1\le j<p\), where \(D_U(x)=U^{-1}\sum_{a=0}^{U-1}e(ax)\). Indeed the padded grid gives bin mass \(1/U\) by orthogonality and the zero harmonic has zero likelihood. Write \(\psi(t)=\mathbb E[\cos(2\pi c_tJ/p)\mid h=1]\). The public pair satisfies
\[
        \mathbb E_t[S\psi(t)]>
        \frac{\sqrt B}{3(B-1)}-\frac{\pi(3+\log p)}{p},              \tag{1}
\]
with natural logarithms in this bound. [Prescribed-bin posterior](postselected-fourier-readings-at-a-prescribed-bin.md)

First, \(J=1\) has probability at least
\[
 \alpha\left(\frac{\sin(\pi(1-\alpha))}{\pi(1-\alpha)}\right)^2
     \ \ge\ \frac45(1-\pi^2/150)^2>\frac23 .
\]
The first inequality uses the sine quotient for \(D_U\) and \(\sin x\le x\) in its denominator. The second uses \(\sin x\ge x-x^3/6\). For the signed representative \(j^\sharp\in[-(p-1)/2,(p-1)/2]\), this implies \(\mathbb E[\chi(J^\sharp)\mid h=1]>1/3\).

For the rounding error set \(d_j=\operatorname{dist}(j-1/\alpha,p\mathbb Z)\). The sine quotient and the chord bound for sine give \(\Pr(J=j)\le 1/(4\alpha d_j^2)\) when \(d_j>0\). Each half-open unit shell around the center contains at most two residues. Summing \(d_j\Pr(J=j)\) first over \(d_j<1\) and then over \(m\le d_j<m+1\), \(m\ge1\), gives
\[
 \mathbb E[d_J\mid h=1]\le 1+(1+\log p)/(2\alpha).
\]
The circular triangle inequality yields \(|j^\sharp|\le1/\alpha+d_j\), so \(\mathbb E[|J^\sharp|\mid h=1]\le3+\log p\).

Since \(c_t\) is integral, the actual cosine uses \(j^\sharp\) exactly. Substituting \(Nt/B\) for \(c_t\) then changes it by at most \(\pi |j^\sharp|/p\). At each fixed signed representative, averaging \(S\cos(2\pi q t j^\sharp/B)\) over the released \(t\) gives \(\sqrt B\,\chi(j^\sharp)/(B-1)\), including representatives divisible by \(B\). Averaging over the posterior proves (1). Trial division through \(\lceil64\sqrt B(3+\lceil\log_2N\rceil)\rceil\), capped at \(\lfloor\sqrt N\rfloor\), either returns a factor or makes the right side exceed \(1/(4\sqrt B)\). This optional preliminary screen costs polynomial work in \(\sqrt B\) and \(\log N\).

The sampler always emits the stated uniform lag and public sign. Equation (1) bounds their correlation with a true conditional mean at favorable widths. It gives no pointwise approximation to that mean at a prescribed lag. The naming rule applies separately to each auxiliary \(B\), so combining different moduli for one cofactor requires an additional alignment argument.
