# Gaussian splitting of the two factor readings

Let \(N\ge2\) be an integer, \(T>0\), \(z\in\mathbb R\), \(e(u)=\exp(2\pi i u)\), \(y=1/N\), and \(\tau=\alpha+i y\). For a periodic function \(F\) write
\[
 {\cal C}_N(F)=e^{2\pi}\int_0^1 e(-N\alpha)F(\alpha)\,d\alpha .
\]
The multiplier removes the radial damping at index \(N\). The original elliptic series has normalized coefficient \(\sum_{d\mid N}(d/\sqrt N)\cos(2\pi d z)\). Two absolutely convergent Gaussian sums divide that finite sum between them with explicit positive weights. [Original elliptic reading and normalization](elliptic-addresses-for-the-two-factor-cosines.md)

## The two sums

Put \(W(s)=(1+s)e^{-s}\). In both sums below \(m\) runs through the nonzero integers and \(n\) runs through all integers. Define \(\lambda=m\tau+n+z\), \(\nu=m\tau+n\), and
\[
\begin{aligned}
 P_T(\alpha,z)&=-\frac{1}{8\pi^2\sqrt N}
       \sum_{m,n}\frac{W(\pi T|\lambda|^2/y)}{\lambda^2},\\
 D_T(\alpha,z)&=-\frac{\sqrt N}{8\pi}
       \sum_{m,n} e(mz)\frac{\bar\nu}{\nu}
                        \exp\!\left(-\frac{\pi|\nu|^2}{Ty}\right).
\end{aligned}
\]
All denominators are nonzero since \(m\ne0\). Both series converge absolutely and uniformly in \(0\le\alpha\le1\) for fixed \(N,T,z\). Indeed \(W(s)\le2e^{-s/2}\), \(|\lambda|^{-2}\le1/(m^2y^2)\), and a translated one-dimensional Gaussian has bounded sum uniformly over its translation. The other Gaussian factor decays as \(\exp(-c m^2)\) for a constant \(c=c(T,y)>0\). The change \(n\mapsto n+m\) gives periodicity. Terms on the omitted horizontal line \(m=0\), if regularized separately, are independent of \(\alpha\).

There is a strictly decreasing function \(w:(0,\infty)\to(0,1)\), with endpoint limits \(1,0\), for which
\[
\begin{aligned}
 {\cal C}_N(P_T)&=\sum_{d\mid N}\frac d{\sqrt N}\cos(2\pi d z)
                      \,w\!\left(\frac{\pi TN}{d^2}\right),\\
 {\cal C}_N(D_T)&=\sum_{d\mid N}\frac d{\sqrt N}\cos(2\pi d z)
                  \left[1-w\!\left(\frac{\pi TN}{d^2}\right)\right].
\end{aligned} \tag{1}
\]

## Unfolding at each integer slope

For \(A,B>0\) set
\[
\begin{aligned}
 H(A)&=\int_{\mathbb R} e(-h)\,
        \frac{W(A(1+h^2))}{(h+i)^2}\,dh,\\
 J(B)&=\int_{\mathbb R}e(-h)\frac{h-i}{h+i}
                     \exp(-B(1+h^2))\,dh .
\end{aligned}
\]
Both are real by reflection. In the \(m\)-th row of \(P_T\), write \(n=r+mj\), with \(0\le r<|m|\). On putting \(u=\alpha+(r+z)/m+j\), the intervals for \(j\in\mathbb Z\) tile the line. The demodulation acquires the factor \(e(N(r+z)/m)\). With \(h=Nu\), the resulting row integral before its outside constant is
\[
 \frac{N}{m^2}H(\pi Tm^2/N)\,e(Nz/m)
           \sum_{r=0}^{|m|-1}e(Nr/m).
\]
The last sum equals \(|m|\) if \(|m|\mid N\) and zero otherwise. Pair the slopes \(m\) and \(-m\), then put \(d=N/|m|\). This gives
\[
 {\cal C}_N(P_T)=-\frac{e^{2\pi}}{4\pi^2}
       \sum_{d\mid N}\frac d{\sqrt N}\cos(2\pi d z)\,
                       H(\pi TN/d^2).
 \tag{2}
\]
For \(D_T\), translate by \(r/m+j\). The phase \(e(mz)\) stays outside the integral, the same residue sum occurs, and the radial integral is \(J(\pi m^2/(TN))/N\). Here \(d=|m|\) after pairing the signs. Thus
\[
 {\cal C}_N(D_T)=-\frac{e^{2\pi}}{4\pi}
       \sum_{d\mid N}\frac d{\sqrt N}\cos(2\pi d z)\,
                       J(\pi d^2/(TN)).
 \tag{3}
\]

## Complementarity and decay

Dominated convergence gives \(H(+\infty)=0\) and
\[
 H(0)=\int_{\mathbb R}\frac{e(-h)}{(h+i)^2}\,dh=-4\pi^2 e^{-2\pi}.
\]
The last equality follows by closing clockwise in the lower half-plane at the double pole \(-i\). The Gaussian integral also gives \(J(+\infty)=0\).

Since \((1+h^2)^2/(h+i)^2=(h-i)^2\), differentiation gives
\[
 H'(A)=-A\int_{\mathbb R}e(-h)(h-i)^2e^{-A(1+h^2)}\,dh
       =\sqrt{\frac{\pi}{A}}\,e^{-A-\pi^2/A}
                \left(A+2\pi-\tfrac12+\frac{\pi^2}{A}\right)>0.
 \tag{4}
\]
For the second equality use \(\int e(-h)e^{-Ah^2}\,dh=\sqrt{\pi/A}\,e^{-\pi^2/A}\). Its first and second moments have ratios \(-i\pi/A\) and \(1/(2A)-\pi^2/A^2\) to that integral, by differentiating its linear frequency. Differentiation under the integrals is justified on each compact subinterval of positive parameters. In the same way \(B J'(B)=H'(B)\). Formula (4) gives \(H'(\pi^2/A)=(A/\pi)H'(A)\). Hence the derivative of \(H(A)+\pi J(\pi^2/A)\) vanishes, and its limit as \(A\downarrow0\) gives
\[
                H(A)+\pi J(\pi^2/A)=H(0).
 \tag{5}
\]
In particular \(J\) increases from \(H(0)/\pi\) to zero. Taking \(w(A)=H(A)/H(0)\) proves (1), including strict monotonicity and both endpoint limits. Integrating (4) gives \(w(A)\ll\sqrt A\,e^{-A}\) for \(A\ge1\) and \(1-w(A)\ll\sqrt A\,e^{-\pi^2/A}\) for \(0<A\le1\). For the second bound substitute \(s=\pi^2/t\) in the integral of \(H'(t)\) over \(0<t<A\).

## The prime-grid numerator shift

For an odd prime \(\ell\nmid N\), put \(z=v/\ell\) and project by \(\ell^{-1}\sum_{v\bmod\ell} e(-bv/\ell)\). Each cosine in (1) becomes \((1_{d\equiv b}+1_{d\equiv-b})/2\), with congruences modulo \(\ell\). One can also see exactly where this restriction enters the primal sum before unfolding. Write the scaled vector as
\[
       \ell\lambda=t(c\tau-a),\qquad c>0,\quad t\ne0,\quad (a,c)=1 .
\]
Then \(\ell\mid tc\) and \(-ta\equiv v\bmod\ell\). At fixed \(t,c\), summing translated centers and demodulating gives the numerator phase \(e(-Na/c)\). All radial factors depend on \(t,c\) through \(k=tc/\ell\) after the translation. Without the outside projection factor \(1/\ell\), the complete numerator sum is therefore
\[
   \sum_{a\bmod c}^{*}e(-Na/c)e(bta/\ell)
       =c_c(N-bk),\qquad
      c_c(u)=\sum_{a\bmod c}^{*}e(ua/c).
\]
We used the reality of the Ramanujan sum. If \(\ell\mid t\), then \(c\mid bk\) and the value is \(c_c(N)\). Otherwise \(\ell\mid c\). At \(c=\ell h\) with \((h,\ell)=1\) it is \(c_\ell(N-bk)c_h(N)\), since \(h\mid k\). At \(\ell^2\mid c\) it vanishes since \(\ell\mid k\) and \(\ell\nmid N\). Thus the address shifts only the local coefficient at \(\ell\). The independent coordinate calculation (2) includes every primitive ray and all of its multiples.

For \(N=pq\) with distinct primes, adding the two coefficients in (1) and subtracting the explicit terms for \(d=1,N\) gives the desired terms for \(p,q\). Equation (5) assigns each divisor its full original weight in this addition. The result identifies exact continuous Fourier coefficients. Computing either coefficient at the precision needed for recovery requires a separate cost estimate.
