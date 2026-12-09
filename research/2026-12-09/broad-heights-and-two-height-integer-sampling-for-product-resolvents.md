# Recovering an integer histogram from broad product resolvents

Let \((a_r)_{r\in\mathbb Z}\) be a nonnegative integer histogram of finite support with supplied integer bound \(\sum_r a_r\le A\), \(A\ge1\). At positive rational height \(h\ge1\), a reading at real center \(s\) is
\[
                 H_h(s)=\sum_r a_r\,\frac{h}{h^2+(r-s)^2}.
\]
All calls in a reconstruction concern the same histogram. For a product on a fixed finite operand box one can take \(a_r=\sum_{xy-N=r}x\). The arguments below use only the histogram contract.

Fix integers \(J\ge0,\ b\ge2\), put \(\ell=\lceil\log_2(A+2)\rceil\), and seek every \(a_j\) for \(|j|\le J\) to absolute error \(2^{-b}\). Rounding then recovers the exact entries. One height suffices with \(O(J+h+\ell+b)\) rational centers. Two heights \(h,2h\) suffice with \(O(J+h+\ell+b)\) **integer** centers and two readings per center. In both cases the absolute precision per reading is \(O(J+h+\ell+b)\) bits. Postprocessing takes polynomial bit work in these parameters and the written length of \(h\). Dependence on \(h\) is numerical. No support diameter is required. A translated target interval uses translated centers, charging their address bits.

## One height and fractional centers

Use the entire function
\[
 U(s)=\frac{\cosh(2\pi h)-\cos(2\pi s)}{\pi\sinh(2\pi h)}H_h(s).
\]
Each summand has both poles canceled, since its multiplier numerator is
\(2\sin(\pi(s-r+ih))\sin(\pi(s-r-ih))\). At \(s=j+ih\) the multiplier has derivative \(2i\), and the kernel with \(r=j\) has residue \(1/(2i)\). Thus \(U(j+ih)=a_j\). From \(|\sin(\pi z)/(\pi z)|\le e^{\pi|\Im z|}\), obtained by integrating the complex exponential on a unit interval, and \(|v+h|+|v-h|=2\max(|v|,h)\), one gets
\[
        |U(s)|\le 13h A\,\exp\!\big(2\pi (|\Im s|-h)_+\big).
\]

Take \(W=\lceil h\rceil+J\), \(m=100(W+\ell+b+10)\), and nodes \(s_i=-W+2Wi/m\) for \(0\le i\le m\). At \(z=j+ih\) one has \(|z|\le W\). On the interpolation contour \(|\zeta|=16W\), every node satisfies \(|z-s_i|/|\zeta-s_i|\le2/15\). The contour remainder formula for Lagrange interpolation therefore bounds the error for exact node values by
\[
                  (16/15)\,13h A\,e^{32\pi W}(2/15)^{m+1}<2^{-b-3}.
\]
With the given nodes, the absolute sum of the Lagrange weights at \(z\) is at most \(m^m\sum_{i=0}^m[i!(m-i)!]^{-1}\le(2e)^m<8^m\). The weights are complex rational with polynomial bit length and can be computed exactly for each requested \(j\).

Request absolute error \(2^{-b-3m-6}\) on \(H_h(s_i)\). Its real multiplier has magnitude at most \(\coth(\pi h)/\pi<1\). To compute the multiplier use
\[
 \frac{1+e^{-4\pi h}-2e^{-2\pi h}\cos(2\pi s_i)}
      {\pi(1-e^{-4\pi h})}.
\]
Since \(|H_h(s_i)|\le A\), another \(\ell+O(1)\) internal precision bits suffice to form the products. Summing the weighted node errors leaves total error below \(2^{-b}\). The same real node data serve all requested \(j\).

## Two heights and integer centers

Write \(\kappa_t(n)=t/(t^2+n^2)\), so the integer readings are \(a*\kappa_t\). With the Fourier convention \(\widehat v(\theta)=\sum_n v_n e^{-in\theta}\),
\[
    \widehat\kappa_t(\theta)=\pi\,\frac{\cosh(t(\pi-|\theta|))}{\sinh(\pi t)},
                       \qquad |\theta|\le\pi.
\]
Direct integration against \(\cos(n\theta)\) on \([0,\pi]\) gives the stated coefficients, including \(n=0\). We construct two periodic even functions \(F_1,F_2\) satisfying \(F_1\widehat\kappa_h+F_2\widehat\kappa_{2h}=1\), whose Fourier coefficients can be truncated at the stated price.

Near zero put
\[
 D=\coth(2\pi h)+2\,\operatorname{csch}(2\pi h)\cosh^2(h\theta),\qquad
 (B_1,B_2)=\frac{(2\cosh(h\theta),-1)}{\pi D}.
\]
Expanding the symbols, their terms in \(\sinh(h|\theta|)\) cancel by the double-angle identity. The remaining terms give \(\pi D\) since \(\coth x-\coth(2x)=\operatorname{csch}(2x)\). Near the ends put \(u=h(\pi-|\theta|)\) and
\[
         (C_1,C_2)=\pi^{-1}(2\sinh(\pi h)\cosh u,-\sinh(2\pi h)).
\]
Here the response is \(2\cosh^2 u-\cosh(2u)=1\). The even dependence on the distance from \(\pi\) gives analytic matching at the periodic seam.

Use angles \(\alpha=\pi/4,\ \beta=3\pi/4\), the integer \(k=\lceil 10(h+\ell+b+20)\rceil\), and
\[
 S_k(x)=\frac{(2k+1)!}{(k!)^2}\int_0^x v^k(1-v)^k\,dv.
\]
This polynomial is 0 and 1 at its respective endpoints and its derivatives of orders 1 through \(k\) vanish there. On \(0\le|\theta|\le\alpha\) set \(F=B\), and on \(\beta\le|\theta|\le\pi\) set \(F=C\). On the middle arc set \(F=B+S_k((|\theta|-\alpha)/(\beta-\alpha))(C-B)\). These periodic \(C^k\) functions obey the response identity everywhere.

Each individual formula on an arc has an analytic extension to complex disks of radius \(1/16\) about every real point of that arc, using \(-\theta\) to extend \(|\theta|\) on negative arcs. For the zero chart \(|\Re\theta|\le7\pi/8\), and
\[
 \frac{|2\cosh^2(h\theta)|}{\cosh(2\pi h)}
 \le\frac{1+\cosh(7\pi h/4)}{\cosh(2\pi h)}<1/2
 \quad(h\ge1).
\]
For the last inequality bound the ratio by \(2e^{-2\pi h}+e^{-\pi h/4}(1+e^{-7\pi h/2})\). Thus \(|D|\ge1/2\). Both relevant charts have component magnitudes at most \(2e^{2\pi h}\) on the disks. In a transition disk the smoothstep argument lies within \(1/8\) of \([0,1]\). Along the straight integral path one has \(|v|,|1-v|\le9/8\), giving \(|S_k|\le(2k+1)4^k(9/8)^{2k+1}\le32^k\). Cauchy's estimate and \(k\) integrations by parts on the real arcs, with endpoint terms canceled, now bound the Fourier coefficients \(f_{i,n}\) of either component by
\[
              |f_{i,n}|\le 6e^{2\pi h}(512k/|n|)^k,\qquad n\ne0 .
\]
Set \(M=4096k\). Summing the tail by an integral gives
\[
  \tau_i=\sum_{|n|>M}|f_{i,n}|
    \le 12 e^{2\pi h}\frac{M}{k-1}8^{-k}<2^{-b-\ell-10}.
\]
All coefficient sequences are absolutely summable. The exact infinite convolution of the two filters with their respective reading sequences adds to \(a\), by the Fourier identity.

To construct finite filters use the DFT of the \(4M+1\) equally spaced real samples of each \(F_i\). Keep coefficients \(|n|\le M\). Before numerical error, each such coefficient is the sum over its residue class of the true Fourier coefficients. The absolute sum of the alias errors inside the retained range is at most \(\tau_i\), since the classes are disjoint. Thus the finite sequence, extended by zero, differs in \(\ell^1\) from the infinite one by at most \(2\tau_i\). Compute each retained coefficient within \(2^{-b-\ell-8}/(2M+1)\). On this grid, canceling \(\pi\) reduces the arc tests to rational comparisons and gives rational smoothstep arguments, so the degree-\((2k+1)\) polynomial can be evaluated exactly. Hyperbolic functions and the complex exponentials in the DFT can be evaluated by ordinary exponential series with argument reduction. The chart magnitudes are \(O(e^{2\pi h})\), the denominator is bounded away from zero, and \(O(h+k+\log(M+1))\) additional guard bits cover intermediate products and the finite DFT sums. A direct quadratic-time DFT suffices.

Compute each output by summing the two finite convolutions. Since \(\sup_n|H_t(n)|\le A\), the coefficient and alias errors together cost less than \(2^{-b-3}\). Each *real* chart component has magnitude at most \(2e^{2\pi h}\), also on the transition where \(0\le S_k\le1\). Each retained computed coefficient therefore has magnitude at most \(2e^{2\pi h}+1\). Request the integer readings of both heights over \([-J-M,J+M]\) to absolute error \(2^{-p}\), where
\[
                p=b+10\lceil h\rceil+\lceil\log_2(M+1)\rceil+12 .
\]
The two sums together amplify this by at most \(2(2M+1)(2e^{2\pi h}+1)\), leaving the required error with room for final dyadic rounding. A relative reading contract suffices after adding \(\ell\) precision bits. Acquiring the required product sums has a separate cost.

## What one height on the integer grid gives to a linear estimator

Fix \(h\ge1\). For an unrestricted finite-support histogram, consider a linear estimate of \(a_0\) from \(m\) fixed integer offsets at that height. Its error on a unit mass has the form \(c*\kappa_h-\delta_0\), up to reflection of the offsets, where \(c\) has at most \(m\) nonzero coefficients. The best uniform error on unit masses is \(\Theta_h((m+1)^{-2})\).

Indeed \(g=1/\widehat\kappa_h\) is smooth on \([0,\pi]\), has \(g'(\pi)=0\) and \(g'(0+)>0\). The Fourier coefficients of its even periodic extension satisfy \(g_n=-g'(0+)/(\pi n^2)+O_h(n^{-3})\) by integration by parts. They belong to \(\ell^1\) and \((g_n)*\kappa_h=\delta_0\). Hence
\[
       \|c-(g_n)\|_\infty\le\|(g_n)\|_1\,\|c*\kappa_h-\delta_0\|_\infty .
\]
For a sufficiently large fixed \(n_h\), some index in \([n_h,n_h+m]\) is absent from \(c\) and has \(|g_n|\ge c_h/(n_h+m)^2\). This proves the lower bound. For the upper, truncate \((g_n)\) to the central \(m\) indices and bound the error after convolution by \(\|\kappa_h\|_1\sup_{\rm omitted}|g_n|\). A mass \(A\) at the worst index multiplies the error by \(A\). Consequently uniform linear estimation followed by exact integer rounding requires order \(\sqrt A\) integer readings at fixed height and this order suffices with exact readings. This argument concerns fixed linear filters and allows residuals anywhere in \(\mathbb Z\).

The arithmetic one-height receiver has an additional identity from the divisor sum at doubled indices and uses integer centers and constant absolute data precision. Its hypotheses differ from those of the generic histogram estimate. [One-height arithmetic receiver](divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md) · [Fixed-height real product readings](factor-recovery-from-fixed-height-product-resolvents.md)
