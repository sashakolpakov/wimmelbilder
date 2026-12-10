# A three-adic census for padded reciprocal square families

The fixed power-of-three padding in [the full reciprocal-fiber source](global-square-members-in-bounded-reciprocal-fibers.md) gives useful-square existence, but does not remove the support obstruction for every smaller coefficient box. This note counts the padding divisibility exactly, without assuming residue equidistribution. In fixed balanced original-prime bands, all reciprocal fields of height \(\exp(O(k))m^c\), \(c<4\), still support a vanishing fraction of inputs after that padding. The positive full-fiber witness has height \(O(km^6)\) and is outside this result. No numerical experiments are used.

## 1. Fixed buckets and the square-witness cap

Let \(N_0\to\infty\), \(L=\log N_0\), and take fixed separated prime intervals with primes of size \(\Theta(\sqrt{N_0})\), whose products lie in \([N_0,CN_0]\). They give \(\Theta(N_0/L^2)\) distinct original semiprimes. Keep \(k\) fixed on each band, with
\[
                         k\to\infty,\qquad k^2=o(L).
\]
For each product \(N\), use precisely
\[
 a_3=\lceil\log_3N\rceil,\quad Q_3=3^{a_3},\quad N'=NQ_3,\quad
 s=2^{\lceil\log_2(N')/(4k)\rceil},\quad m=s^2.
\]
There are only \(O(1)\) pairs \((a_3,s)\) on this band. In one fixed bucket put \(S=s^{2k}\); then
\[
 Q_3=\Theta(N_0),\quad S\le\exp(O(k))N_0,\quad
                    \log s=L/(2k)+O(1).                    \tag{1}
\]

Fix \(2\le c<4\). Allow EVERY monic reciprocal irreducible \(F\), degree \(2k\), with
\[
 \|F\|_\infty\le\exp(O(k))m^c,\qquad F(m)=\kappa N',
 \qquad \kappa\in\mathbb Z .
\]
No multiplier law or inventory is assumed. If its root is a global field square, the reciprocal source gives a monic integer \(G\), degree \(2k\), and \(\epsilon=\pm1\), with
\[
 F(Z^2)=G(Z)G(-Z),\qquad
 Z^{2k}G(\epsilon/Z)=\epsilon^kG(Z),\qquad
 \|G\|_\infty\le2^{2k}\sqrt{\|F\|_2}\le B:=\exp(O(k))s^c. \tag{2}
\]
The product \(V=G(s)G(-s)\) is nonzero and divisible by \(Q_3\). Eventually \(B<s^4/16\), by \(k^2=o(L)\). We count all integer tuples in this box, even reducible ones; discard \(V=0\) when assigning input divisors.

## 2. Full parity kernels and injectivity

The general symmetry in (2) has exactly \(k\) free coefficients:
\[
 G(Z)=Z^{2k}+\epsilon^k+
 \sum_{j=1}^{k-1}a_j(Z^j+\epsilon^{k-j}Z^{2k-j})+a_kZ^k .
\]
Put \(E=(G(s)+G(-s))/2\), \(O=(G(s)-G(-s))/2\), and \(E_0=s^{2k}+\epsilon^k\). Absorb a sign into all coefficients of one parity group if needed. Its positive evaluation weights are
\[
 W_j=s^{2k-j}+s^j,\quad W_k=s^k
\]
in the parity of \(k\), and \(W_j=s^{2k-j}+\epsilon s^j\) in the opposite parity. Their exact gcds, with \(M_\epsilon=s^2+\epsilon\), are
\[
 (D_e,D_o)=
 \begin{cases}(s^2,sM_\epsilon),&k\ {\rm even},\\
 (s^2M_\epsilon,s),&k\ {\rm odd}.
 \end{cases}                                               \tag{3}
\]
The gcd proof in the full-fiber source applies with either sign.

For a parity list \(j_0,j_0+2,\ldots,j_\ell\), use the interior relations
\[
 (s^4+1)W_j=s^2(W_{j-2}+W_{j+2}),
\]
doubling the next coefficient when it is the undoubled middle weight. The final row is respectively
\[
 s^2W_{k-2}=(s^4+1)W_k,\qquad
 s^2W_{k-3}=(s^4-\epsilon s^2+1)W_{k-1}.
\]
There is one row for each index greater than \(j_0\), with first nonzero entry \(s^2\) at the preceding index. The rows are independent. Their signed maximal minors form a kernel vector of the weight row. The minor omitting the last column is \(s^{2\ell}\), exactly the last weight divided by its gcd. Thus ALL minors are, up to common sign, the primitive weights \(W_j/D\); their gcd is one. Smith normal form proves that these rows generate the FULL integral kernel, not merely a real subspace.

Delete the first column. Both this square matrix and its transpose have diagonal-dominance margin at least \(s^4-3s^2\ge s^4/2\), for \(s\ge4\). Interior diagonal entries have magnitude \(s^4+1\) and total off-diagonal magnitude at most \(3s^2\); the smaller boundary diagonal has only one neighboring entry. If two coefficient vectors in \([-B,B]^{\ell+1}\) have the same evaluation, their difference is an integer combination of the kernel rows. The inverse bound for the transpose bounds those combination coefficients by \(4B/s^4<1\), so they vanish. Single-index groups are immediate. Hence
\[
 B<s^4/16\ \Longrightarrow\
                 (a_1,\ldots,a_k)\mapsto(E,O)
                 \text{ is injective}.                    \tag{4}
\]

## 3. Affine rectangles and valuation splits

Write \(E=E_0+D_e z,\ O=D_o w\), with integer \(z,w\). Geometric summation of the weights gives containing intervals of lengths bounded by absolute constants times
\[
\begin{array}{c|cc}
 &X_e&X_o\\ \hline
 k\ {\rm even}&BS/s^4&BS/s^4\\
 k\ {\rm odd}&BS/s^6&BS/s^2 .
\end{array}                                                \tag{5}
\]
Their centers are arbitrary; the monic shift \(E_0\) is retained.

If \(Q_3\mid(E+O)(E-O)\), some \(0\le j\le\lfloor a_3/2\rfloor\) and one of the two orientations satisfy
\[
 E+O=0\pmod{3^j},\qquad E-O=0\pmod{3^{a_3-j}}.             \tag{6}
\]
Since two is a unit, \(E=O=0\bmod3^j\). Put \(t=3^j\). The number of residue pairs \((z_0,w_0)\bmod t\) meeting these conditions is at most
\[
 R_3=1\quad(\epsilon=1),\qquad
 R_3=3^{v_3(s^2-1)}\le3\log_2s\quad(\epsilon=-1).          \tag{7}
\]
Only one coefficient in (3) has a factor \(M_\epsilon\). For \(s=2^u\), the elementary lifting identity \(v_3(4^u-1)=1+v_3(u)\) proves the bound. Inconsistent residue conditions contribute nothing.

For each admissible pair set \(z=z_0+tz'\), \(w=w_0+tw'\). The new interval lengths are \(X_e/t,X_o/t\). Divide the high congruence by \(t\) and then divide its coefficients by their gcd \(s\), which is a unit at three. Including its actual affine constant, the resulting congruence has modulus
\(Q=3^{a_3-2j}=Q_3/t^2\) and primitive coefficient pair, up to signs,
\[
              (s,M_\epsilon)\quad\hbox{or}\quad(sM_\epsilon,1),
                                                               \tag{8}
\]
according as \(k\) is even or odd. This does not require \(M_{-1}\) to be a unit modulo \(Q\).

## 4. Exact line counting, with endpoints

Solutions of \(az+bw=c\bmod Q\), for a primitive integer pair \((a,b)\), lie on exact lines \(az+bw=c+Qv\). At most one plus the linear-form range divided by \(Q\) such lines intersect a rectangle. On one line the integer step is \((b,-a)\). These facts require no equidistribution hypothesis.

For even \(k\), put \(X=CBS/s^4\). Both sides have length at most \(X/t\), and the larger coefficient in (8) is comparable to \(s^2\). The count for one residue pair is
\[
 \ll(1+s^2X/(tQ))(1+X/(ts^2))
 \ll1+X^2/Q_3+X/(ts^2)+s^2Xt/Q_3.                         \tag{9}
\]
For odd \(k\), use \(X_e=CBS/s^6,\ X_o=CBS/s^2\). The linear-form range is \(O(X_o/t)\), since \(sM_\epsilon X_e=O(X_o)\). The step in the first coordinate has magnitude one, so
\[
 \ll(1+X_o/(tQ))(1+X_e/t)
 \ll1+X_eX_o/Q_3+X_e/t+X_ot/Q_3.                          \tag{10}
\]
These inequalities apply to all affine constants and interval centers.

Use \(1\le t\le\sqrt{Q_3}\), sum over at most \(a_3+1\) splits and two orientations, and multiply by (7). Injectivity (4) gives the finite coefficient-tuple bound
\[
 C(a_3+1)R_3\left[
 \frac{B^2S^2}{Q_3s^8}+\frac{BS}{s^6}
          +\frac{BS}{s^2\sqrt{Q_3}}+1\right].             \tag{11}
\]
An absolute factor counts both \(\epsilon\)'s. In particular the endpoints with all padding valuation in one evaluation are included. By (1), this is
\[
 \exp(O(k))\operatorname{poly}(L)
 [N_0B^2/s^8+N_0B/s^6+\sqrt{N_0}B/s^2+1].                \tag{12}
\]

## 5. Original input census and exact scope

For any relevant tuple with \(V\ne0\),
\[
 \log|V|\le2\log((2k+1)B)+4k\log s=O(L).
\]
Every original prime in the fixed boxes has logarithm \(L/2+O(1)\). Each product \(V\) therefore has only \(O(1)\) prime factors in those boxes, and only \(O(1)\) original balanced-semiprime divisors. This avoids a general divisor-function factor, whose subpower bound would be too large here. The known power of three supplies no prime in these boxes.

Every supported original input maps to a tuple counted by (11). Divide (12) by \(\Theta(N_0/L^2)\) and substitute \(B=\exp(O(k))s^c\). The factors \(\exp(O(k))\operatorname{poly}(L)\) are \(s^{o(1)}\), by \(k^2=o(L)\). For \(2\le c<4\), the supported fraction is at most
\[
                   s^{2c-8+o(1)}+N_0^{-1/2+o(1)}.        \tag{13}
\]
Smaller fixed \(c\) are covered by raising the cap to \(c=2\). The simplification of the third term in (12) to \(N_0^{-1/2+o(1)}\) uses \(k\to\infty\). For fixed \(k\), retain (11) or the term \(B/(s^2\sqrt{N_0})\).

Canonical short-slope lines up to \(J_{\max}=m^{3/2}\) have height \(\exp(O(k))m^{7/2}\), so even AFTER the specified padding their supported fraction is at most
\[
                         s^{-1+o(1)}=m^{-1/2+o(1)},
\]
apart from the smaller term in (13). This includes all coefficient choices inside that cap, so enlarging a short-slope menu within the same height bound cannot restore all-input support.

The \(O(km^6)\) positive full-fiber witness is unaffected. Larger boxes, other padding rules, and the acquisition of a guaranteed useful member of the larger fiber remain separate. This result rules out the stated low-height source family on most inputs in these bands; it is not a general lower bound on factoring.

