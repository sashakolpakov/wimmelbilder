# Which factor labels survive on the arcs with denominator equal to the grid size squared?

For fixed \(N=pq,\ p<q<2p\), let \(\ell\) be a prime in \([N^{1/4}/\sqrt8,N^{1/4}/2)\). On the grid \(v\bmod\ell\), integrate the full positive-index divisor series over the \(2/N\)-wide arcs around all reduced \(a/\ell^2\), as in the squarefull-denominator calculation. Denote the resulting real reading by \(I(v)\). Multiply it by \(\ell\) to give a bounded reading, with a uniform absolute bound independent of \(N\). For every \(0<\gamma\le1/2\), any normalized discrete Fourier coefficient of \(\ell I(v)\) of magnitude at least \(\gamma\) at \(g\bmod\ell\) obeys
\[
     s g^2\equiv Nj\pmod\ell
     \quad\text{for some }j,s\ge1,\quad js\ll\log(2/\gamma).
\]
The underlying power series and arc normalization are given in the [squarefull-denominator calculation](squarefull-denominators-for-the-factor-cosine-reading.md). This criterion concerns one specific set of addresses and a public rescaling.

In the integrand there, \(c=\ell^2,\ r=0,\ b=\ell v\). The zero translation term cancels for all \(v\), including \(v=0\) by the Laurent formula. For translation \(k\ne0\), put \(s=|k|\). Each mode has numerator sum
\[
 S(-N,-j(s+\operatorname{sgn}(k)\ell v);\ell^2)
 =\ell\!\sum_{\substack{x\bmod\ell,\ (x,\ell)=1\\Nx^2\equiv js\;(\ell)}}
 e_{\ell^2}(-Nx-js\,x^{-1})\,
 e_\ell(-\operatorname{sgn}(k)j x^{-1}v).
\]
Here \(e_m(t)=\exp(2\pi i t/m)\) and one chooses any unit lift of \(x\) for the phase at \(\ell^2\). Expanding over \(x+\ell t\) gives the congruence and makes that phase independent of the lift. Thus each surviving grid frequency obeys \(s g^2\equiv Nj\bmod\ell\).

The remaining factors in the arc integrand are independent of \(v\). After multiplication by \(\ell\), the prefactor and the lifting multiplicity contribute \(O(\sqrt N/\ell^2)=O(1)\). There are at most two roots per mode. The weight of each mode is \(O(j\exp(-16\pi j s))\), since \(N/(\ell^4(1+h^2))\ge8\) on \(|h|\le1\). Summing over signs and \(js=m\) gives an exponentially decaying tail \(O(e^{-c_0 M})\) uniformly in \(v\) upon retaining \(js\le M\), with absolute \(c_0>0\). This proves both the boundedness and the frequency criterion. Removing the two axis series changes the rescaled reading by \(O(N^{-1/4})\) uniformly. For this denominator a shift \(a\mapsto a\pm\ell v\) in the complete numerator set preserves units, so the \(m=1\) geometric terms only add frequencies \(\pm N\bmod\ell\), and the \(j=1\) terms only add \(\pm1\). The axis bound follows by summing the squared reciprocal grid distances over the reduced numerators, as in the preceding calculation.

For each fixed balanced input, a qualifying coefficient at \(p\) therefore requires
\[
                  \ell\mid s p-jq .
\]
At \(q\) the same criterion holds after interchanging \(j,s\). Take \(\gamma^{-1}=\exp(O(Q_N))\), and choose \(M=O(\log(2/\gamma))\) large enough for tail \(<\gamma/4\) and, for large \(N\), axis error \(<\gamma/4\). All \(sp-jq\) under consideration are nonzero: equality would require \(p\mid j\) and \(q\mid s\), whereas \(js\le M<N\). Each is of size \(O(M\sqrt N)\) and has at most a bounded number of distinct prime divisors in the displayed grid interval. There are \(O(M\log(2M))\) ordered pairs. By the prime number theorem the interval contains \(\asymp N^{1/4}/\log N\) primes. For a uniform grid prime, the probability of qualifying at either factor is consequently
\[
 O\!\left(\frac{M\log(2M)\log N}{N^{1/4}}\right).
\]
The union bound allows \(\exp(O(Q_N))\) trials and still gives \(N^{-1/4+o(1)}\) on every fixed balanced input. This bound covers independently uniform grid proposals, or proposals uniform conditional on their past, at the specified threshold. Input-dependent selection of grid primes by another law, other denominators in the same shell, and the full integral remain open here. The congruence is necessary; the proof allows cancellation between modes. For a qualifying congruence the candidate residues are already obtainable by modular square roots when \(\ell\nmid sN\). [Verification from a factor residue](paired-factor-cosines-on-public-prime-grids.md)
