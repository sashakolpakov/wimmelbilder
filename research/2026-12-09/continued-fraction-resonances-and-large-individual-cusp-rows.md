# Continued fractions and large individual hard cusp rows

Let \(q=2^m,\ X=\sqrt{q/m},\ A=q/2,\ 8m\le V\le16m,\ t=2\pi V/q\), and \(0<N\le q/(64m)\), with \(N,m\) integral. The native choice has \(N\asymp X^2\) and \(V=2\pi m/\log 2\). Consider a supplied odd \(c>1\), coprime to \(N\), with \(X/D\le c\le X\). For fixed \(C>0\), let \(H_c(I)\) be the normalized full cusp row on one interval \(I\subset[-Cm,Cm]\). Explicitly it sums \((2e^{tN}/q)e(-Na/q)A_{\rm heat}((a+iV)/q)\) over reduced \(h'\bmod c\) and odd \(a\) with \(s=a-qh'/c\in I\). Here \(e(z)=e^{2\pi i z}\) and \(A_{\rm heat}(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). The elementary row \(H_c^{\rm pol}\) replaces \(A_{\rm heat}\) by
\[
 B_c(s)=\tfrac1{24}\left(1-\frac{6iq}{\pi(s+iV)}
                             -\frac{q^2}{c^2(s+iV)^2}\right).
\]
At \(D=q^{o(1)}\), an interval with \(|H_c(I)|\ge X^{1-o(1)}\) exists exactly when the row has the squarefree rational approximation described below. The assertion is for sequences as \(m\to\infty\). The approximation also gives an interval realizing that scale. [Hard-row normalization and nonconstant bound](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

## Finding the possible resonance

Calculate \(\rho=[N A^{-1}]_c\). A representation \(v\mid c,\ v\mid N-jA,\ c/v\le R,\ 0<|j|\le J\) implies \(v\mid \rho-j\). Reduce the rational number
\[
 \frac{\rho-j}{c}=\frac{h}{d},\qquad
 d=\frac{c}{\gcd(c,\rho-j)}\le R,\qquad \gcd(h,d)=1 .
\]
Conversely a reduced \(h/d\) with \(d\mid c,\ d\le R,\ j=\rho-hc/d,\ 0<|j|\le J\) gives precisely this canonical denominator and \(c/d\mid N-jA\).

If \(2JR^2<c\), its distance from \(\rho/c\) is \(|j|/c<1/(2d^2)\). Legendre's criterion makes \(h/d\) a continued-fraction convergent. Two different reduced rationals with denominators at most \(R\) differ by at least \(1/R^2>2J/c\), so at most one qualifies. Euclidean division lists \(O(\log c)\) convergents, including the endpoints \(0/1\) and \(1/1\) as candidates if needed. Test the displayed divisibility and residual inequalities exactly. This costs polynomial bit work in \(m,\log(2JR)\) on one given row, without factoring \(c\) or scanning \(d\le R\). If the sign of \(\mu(d)\) is required, trial division through \(\sqrt d\) suffices and is charged separately. [Legendre's continued-fraction criterion, Theorem 8.1.5](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=88)

## What the canonical denominator contributes

Put \(y=[A h']_c,\ u=y/c\). The values \(y\) run once over the units in \(1,\ldots,c-1\). A translate indexed by \(n\in\mathbb Z\) uses \(s=2n+1-2u\). The projector has the exact form
\[
 e(-Na/q)=e(-Ns/q)\,e(-ju)\,e(-hy/d).
\]
Let \(U_n\subset[0,1]\) be the interval of \(u\)'s giving \(s\in I\) on this translate. Define \(F_c(s)=(2e^{tN}/q)e(-Ns/q)B_c(s)\) and \(A_c=(1+X^2/c^2)/m\). Then \(|F_c|\ll A_c\) and \(|F_c'|\ll A_c/m\) throughout the allowed range.

For a unit \(r\bmod d\), the number of \(y/c\) in any interval \(U\subset[0,1]\) with \(y\equiv r\bmod d\) and \((y,c)=1\) differs from \(|U|\varphi(c)/\varphi(d)\) by \(O(2^{\omega(c)-\omega(d)})\). In fact only the primes of \(c\) absent from \(d\) require inclusion-exclusion. Every squarefree subproduct \(f\) of these primes gives one residue class modulo \(df\) and counting it has endpoint error \(O(1)\). This includes \(d=1\) with its single residue. Partial summation, followed by the complete residue sum \(\sum_r^* e(-hr/d)=\mu(d)\), gives
\[
 H_c^{\rm pol}(I)=
  \frac{\mu(d)\varphi(c)}{\varphi(d)}
     \sum_n\int_{U_n}e(-ju)F_c(2n+1-2u)\,du
  +O_C\!\left(m A_c(1+|j|)\varphi(d)2^{\omega(c)}\right).
 \tag{1}
\]
There are \(O_C(m)\) translates. On one translate the \(m\) in the error can be omitted, and \(1+|j|\) can be replaced by \(1+|j||U_n|\). This estimate permits either endpoint convention. It is a value comparison and assumes no fast evaluation of \(\varphi(c)\).

In the range \(D,d,|j|=q^{o(1)}\), the error in (1) is \(q^{o(1)}\). Indeed \((\omega(c)+1)!\le c\), so \(2^{\omega(c)}=q^{o(1)}\). The completed nonconstant estimate gives \(|H_c-H_c^{\rm pol}|\le X^{1/2+o(1)}\), uniformly over intervals. Consequently a nonsquarefree canonical \(d\) limits every full row value on this denominator to \(X^{1/2+o(1)}\). [Completed nonconstant estimate](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md#all-denominators-after-removing-the-elementary-term)

## An interval for squarefree \(d\)

If \(c\le X/1000\), use \(I=[1-1/(4|j|),1]\), hence \(0\le u\le1/(8|j|)\) on a single translate. There \(|\arg e(-ju)|\le\pi/4\). The double pole supplies a positive real part comparable to \(A_c\) after multiplication by \(e(-ju)\), since the simple-pole to double-pole ratio is at most \(96/(\pi\,1000^2)\), and the phases of the double pole and of \(e(-Ns/q)\) are \(O(1/m)\). This gives in (1) an integral of real part \(\gg A_c/|j|\). [Small-offset phase estimate](selecting-smooth-divisors-for-resonant-hard-cusp-rows.md#a-certified-sign-on-the-actual-input)

A translated interval works throughout \(X/D\le c\le X\), including the range where the two pole terms at offset zero can cancel. Choose an odd \(s_0=2n+1\) in \([Cm/4,Cm/2]\), so \([s_0-2,s_0]\subset[-Cm,Cm]\) for large \(m\). Let \(\theta=\arg(s_0+iV)\). At \(s_0\) the two vectors \(-i/(s_0+iV)\) and \(-1/(s_0+iV)^2\) have arguments \(3\pi/2-\theta\) and \(\pi-2\theta\). Both have positive multipliers in \(B_c\). Their angular separation is
\[
 \pi/2+\theta=\pi-\arctan(s_0/V)\le\pi-\delta_C
\]
for a fixed \(\delta_C>0\). Bisect their angle and include the known rotation \(-2\pi Ns_0/q\). Rotating each vector back by this bisector gives real part at least \(\sin(\delta_C/2)\) times its modulus. The sum of the two normalized magnitudes is \(\asymp_C A_c\), and the normalized constant term is \(O(1/q)\).

As \(u\) traverses \([0,1/|j|]\), the factor \(e(-ju)\) makes one complete turn. Choose a subinterval of length \(\gg_C1/|j|\) whose rotation agrees with the required one to within \(\delta_C/4\) throughout. A sufficiently fine fixed grid of \(O_C(1)\) cells on that period gives rational endpoints. The bisector can be computed with fixed angular guard precision and a cell chosen strictly inside its allowed arc. If an arc wraps at the period boundary, one of its two pieces retains at least half its length. The choice is common to all \(c\) for fixed \(N,V,C,j\). The derivative bound gives \(|F_c(s_0-2u)-F_c(s_0)|=O(A_c/m)\). Sending the selected \(u\)-interval to \(I=s_0-2U\) yields \(\Re(e(-ju)F_c(s_0-2u))\gg_C A_c\) on the entire interval. For rational \(V\) or the stated native elementary height, constructing these endpoints takes polynomial bit work in the written parameters.

For squarefree \(d\), either applicable interval therefore gives
\[
 \mu(d)\Re H_c(I)\ \gg_C\
     \frac{A_c\,\varphi(c)}{\varphi(d)\,|j|}
      \ \ge\ X^{1-o(1)}
 \quad (D,d,|j|=q^{o(1)}).
 \tag{2}
\]
Indeed \(\varphi(c)\ge c/(1+\log_2 c)\) by ordering its prime divisors. The integral main term in (1) dominates both its discrepancy and the nonconstant error. The same inequality holds for the elementary row.

## Necessity and a supplied list

For the converse, fix numerical \(K\ge1,\ 0<\eta\le1\), take \(A_0\ge2(1+C)\) integral, and choose
\[
 J=\lceil 16A_0K(1+D)/\eta\rceil,\qquad
 R=J^4\,2^{80\lceil m^{1/4}\rceil}.
\]
The neighboring-integer theorem shows that if an individual row lacks an effective pair \((j,v)\) with \(0<|j|\le J,\ c/v\le R\), then for every allowed \(I\)
\[
 |H_c(I)|\le A_0(1+D^2)+B_CmX^{3/4}+\frac{\eta X}{4K}.
\]
This is its single-row bound with threshold \(\eta/K\). Here an effective pair requires \(v\mid c,\ v>1,\ v\mid N-jA\). [Effective-pair necessity and constants](large-hard-cusp-menus-and-balanced-splits-of-neighboring-integers.md#the-large-multipliers-and-frequencies)

If \(D,K/\eta=q^{o(1)}\), then \(J,R=q^{o(1)}\) and \(2JR^2<c\) for all sufficiently large \(m\). From a supplied list of \(K\) rows with \(\big|\sum_c \gamma_cH_c(I_c)\big|\ge\eta X,\ |\gamma_c|\le1\), some row has magnitude at least \(\eta X/K\). It must have an effective pair by the last bound. The unique continued-fraction candidate on that row must have squarefree \(d\), because (1) at a nonsquarefree candidate bounds its full response by \(X^{1/2+o(1)}=o(\eta X/K)\). Scanning all supplied denominators and testing squarefreeness therefore returns a squarefree canonical pair. The convergent search costs \(K\operatorname{poly}(m,\log(2JR))\) bit work plus reading the supplied data. Classifying the candidates and certifying the sign by trial division costs \(O(K\sqrt R)\) additional divisibility tests. The returned pair gives \(c/d\mid N-jA\) even if the row values themselves were not supplied.

Taking \(K=1\) shows that a sequence of allowed intervals attains \(|H_c|\ge X^{1-o(1)}\) exactly when there are canonical pairs with \(d,|j|=q^{o(1)}\) and squarefree \(d\), for all sufficiently large indices of the sequence. Necessity uses a threshold \(\eta=q^{-o(1)}\) below the attained relative size. Equation (2) proves sufficiency. This criterion prices tests on supplied \(c\). Finding such denominators directly from \(N\), or determining how the selected rows combine with the rest of the native coefficient, is a separate acquisition problem.
