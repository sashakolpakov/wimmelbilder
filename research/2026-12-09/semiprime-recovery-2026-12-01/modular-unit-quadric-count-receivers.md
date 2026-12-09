# Residues of the signed unit-quadric count

A supplied count residue yields folded cofactor residues. It also yields factor-sum residues that can be combined across auxiliary moduli even when the selected orientation changes between trials. A calibrated quadratic table pays for particular small count residues. The complete-fiber and parity recurrences below do not produce a growing-modulus count source. [Finite four-arm count](coherent-four-arm-lift-readings.md) · [Calibrated quadratic column](one-fixed-column-with-a-calibrated-conductor.md)

Let \(N=pq\) have distinct odd primes, let a good two-column table select prime \(s\), and put \(t=N/s\). At any unit lag \(h\bmod N\) use
\[
 I=\frac14\sum_b\sigma_b\#\{y\bmod N:Q_b(y)=h\}
   =-N^3/s^2=-Nt^2,\qquad
 Q_b(y)=y_0^2+y_1^2-y_2^2-u_by_3^2 .
\]
This is the unnormalized signed count. The factor \(1/4\) is the average over the four table words. Computing the four counts modulo \(4M\) would supply \(I\bmod M\).

## What a residue reveals

For a supplied modulus \(M\) coprime to \(N\), the residue \(A=-I/N\bmod M\) is \(t^2\bmod M\). A proper gcd with \(M\) gives a split directly. For an odd prime power dividing \(M\), the two roots are \(\pm t\). At \(M_2=2^r\), \(r\ge3\), the four roots are
\[
 t,\quad -t,\quad t+M_2/2,\quad -t+M_2/2 .
\]
This follows by dividing by \(t\) and using \(v_2(x-1)+v_2(x+1)\ge r\) for an odd square root \(x\) of one. Thus the dyadic count residue gives \(t\bmod (M_2/2)\) up to sign. The case \(r\le2\) is read directly. The two orientation counts agree modulo \(M\) exactly when \(p^2\equiv q^2\bmod M\), equivalently when \(M\mid(p-q)(p+q)\). This collision does not affect verification of a divisibility candidate.

For factored \(M\), find roots at odd prime powers by finite-field square root extraction and simple-root lifting, and find dyadic roots by testing both lifts of each root at every level. These take polynomial expected bit work in the written modulus. CRT then lists at most \(4\cdot2^{\omega(M_{\rm odd})}\) candidate residues, where \(M_{\rm odd}\) is the odd part. Listing charges the candidates. In a supplied interval of width \(H\) containing \(t\), directly test at most \(O(1+H/M)\) representatives for each branch.

A polynomial-bit conditional receiver follows from the [divisor-height interpolation lemma](apr-subgroup-small-divisor-height.md). Its proof uses only that the unknown integer divides the supplied integer \(A\), so take \(A=N\) here. For one root branch use the singleton list \(S=\{t_0\bmod M\}\), giving \(\Lambda=\log M\). On a dyadic height band \([Y,X]\), with \(X\le\min(2Y,N)\) and \(\beta=\log Y/\log N\), its sufficient condition is
\[
                 \log M+\beta^2\log N\ge\log X+2.
\]
If \(M\ge16N^{1/4}\), then
\[
 \log M+\beta^2\log N-\log X
 \ge(\beta-\tfrac12)^2\log N+\log8>2.
\]
For a single dyadic modulus there are at most four root branches and \(O(\log N)\) height bands. The lemma therefore lists a proper divisor in polynomial bit work from the supplied residue on every odd semiprime, without a balance promise. Choose a power of two \(M\) by the exact condition \(M^4\ge2^{16}N\); its written length is \(O(\log N)\). The lattice dimensions, strict norm gap, and precision guard are those proved in the linked lemma. The count residue remains an input: the numeric modulus \(N^{1/4}\) is not a runtime of \(L_N[1/4,O(1)]\).

## Combining factor sums without an orientation promise

For each prime-power modulus, map a square-root branch \(t_0\) to \(t_0+Nt_0^{-1}\). Its residues are exactly \(\{\pm(p+q)\}\), possibly with coincidence. At an odd prime power this follows immediately from the two roots. At a dyadic \(M_2\), translation by \(M_2/2\) changes \(Nt_0^{-1}\) by \(-M_2/2\bmod M_2\), since \(N,t_0\) are odd. Thus the extra dyadic root ambiguity cancels, and the sum is folded up to sign modulo the full \(M_2\).

Writing \(S=p+q\), the identities
\[
        S^2\equiv A+2N+N^2/A,\qquad
        (p-q)^2\equiv A-2N+N^2/A\pmod M
\]
also show orientation independence. The root-then-sum map costs at most two branches per primary modulus even when \(S\) is nonunit and extracting square roots directly from \(S^2\) would give more branches. Consequently separately supplied count residues may use different selected primes. Map each to the two local sum residues and combine them by CRT, charging at most \(2^{\omega(M)}\) branches. When a promise \(|p-q|\le D\) is available,
\[
             2\sqrt N\le S\le\sqrt{4N+D^2},
 \qquad \sqrt{4N+D^2}-2\sqrt N\le D^2/(4\sqrt N).
\]
Enumerate the modular sum candidates in this interval with integer-rounded endpoints, and test whether \(S^2-4N\) is a square yielding integer factors. A branch costs \(O(1+D^2/(M\sqrt N))\) tests. The sum step discards orientation but retains the split.

## Paid small residues from quadratic calibration

For odd \(N\) coprime to three, \(t^2=1\bmod24\) and \(I=-N\bmod24\) are public. This is the largest modulus for which coprimality alone forces every unit square to be one. For odd prime powers this follows from the cyclic unit group, and at \(2^r\) use \(3^2\ne1\bmod16\) once \(r\ge4\).

A good table can supply a nontrivial fixed residue. Suppose a public word \(b\) and a unit \(v\) satisfy \(u_b=dv^2\bmod N\) for a prescribed unit \(d\). This congruence is checked by public arithmetic. Then \((d/s)=\sigma_b\) and \((d/t)=(d/N)\sigma_b\). In particular:

- For \(d=2\) the sign \((2/t)\) determines whether \(t^2\bmod16\) is \(1\) or \(9\).
- For \(d=5\) reciprocity gives \((5/t)=(t/5)=t^2\bmod5\), with the sign interpreted modulo five.

The extra bit does not always change the folded sum. Modulo sixteen the two calibrated cases give \(\{\pm(1+N)\}\) and \(\{\pm(3+11N)\}\), distinct exactly when \(N=7\bmod8\). Modulo five they give \(\{\pm(1+N)\}\) and \(\{\pm(2+3N)\}\), distinct exactly when \(N=\pm1\bmod5\).

Both calibrations in one good table, together with the trivial residue modulo three, give \(I\bmod240\) in polynomial bit work. This is a finite source from public word certificates and their fixed tag. It requires neither a root count nor construction of the chart fibers. The earlier one-column setup can instead declare one of these characters on its good events. For a fixed requested table, the needed word and its square witness are separate assumptions. Putting prescribed columns in a table does not certify its rank. [One-column setup and its success law](one-fixed-column-with-a-calibrated-conductor.md)

The next dyadic lift need not be determined even by all quadratic characters of dyadic conductor. They factor through modulo eight. Replacing a modular candidate \(t\) by \(t+8\) and the other candidate by \(N/(t+8)\) preserves their residues modulo eight and their product modulo any dyadic precision, while it changes \(t^2\bmod32\) by \(16\). For an odd prime \(\ell\) and \(r\ge2\), replace \(t\) by \(t(1+\ell^{r-1})\) and the other candidate by its reciprocal multiple of \(N\). This keeps both residues modulo \(\ell\) while changing \(t^2\bmod\ell^r\) by \(2t^2\ell^{r-1}\). These are ambiguities of the specified modular data, not claims about alternative integer factorizations of a fixed input.

## Complete-fiber and parity identities

At a prime \(\ell\mid N\), split the form as \(2xy+z^2-u_b w^2\). For unit lag \(h\), the nonzero \(x\)'s contribute \((\ell-1)\ell^2\). At \(x=0\) there are \(\ell-\chi_\ell(u_b)\) binary norm pairs and \(\ell\) free \(y\)'s. Thus the count at the whole modulus is
\[
 J_b=N(p^2-\chi_p(u_b))(q^2-\chi_q(u_b)).
\]
The public Jacobi sign identifies the unique nonzero word \(\lambda\) having both local signs negative: it is the nonzero word in the kernel of the nonzero Jacobi row. Pairing words \(b,b+\lambda\) gives the public sums \(J_0+J_\lambda=2N(N^2+1)\) and \(J_b+J_{b+\lambda}=2N(N^2-1)\) for the other pair. The differences contain \(p^2+q^2\) and \(p^2-q^2\), respectively. The signed count uses those differences. Summing complete fibers in either public pair does not provide their separate residues.

For a parity check, work in \(\mathbb Z[X]/(X^N-1)\) and let \(P_u=\sum_{y\bmod N}X^{uy^2}\). Global negation pairs the nonzero roots, giving \(P_u=1+2B_u\), where \(B_u\) counts roots in \(1,\ldots,(N-1)/2\). At a unit exponent the coefficient of \(B_u\) is zero or two. At a nonzero exponent divisible by one factor it is zero or one, with the remaining factor's quadratic character specifying which. In the good table the exact signed coefficient identity is
\[
       \tfrac14\sum_b\sigma_b P_{-u_b}
               =\sum_{x\bmod N}\chi_s(-x)X^x .
\]
For a unit \(x\), exactly one word matches both local square signs and has four roots. At a nonunit, the free sign at the zero coordinate either cancels the tag or doubles the two matching roots, giving the displayed formula. Thus the integer count \(I\) is the coefficient at unit address \(h\) of \(P_1^2 P_{-1}\sum_x\chi_s(-x)X^x\).

Modulo four, \(P_1^2=1\) and \(P_{-1}=1+2B_{-1}\). In the binary convolution, addresses of \(B_{-1}\) divisible by \(s\) contribute \((t-1)/2\). Those divisible by \(t\) contribute \((s-1)/2-\mathbf1_{\chi_s(-h)=1}\), since the address reducing to \(h\bmod s\) must be omitted when present. The unknown linear term cancels the character at \(h\), giving \(I\equiv s+t-3\equiv-N\bmod4\). This illustrates why the parity simplification does not read a new bit even though it avoids the full integer count. Higher products still contain the residue-indexed \(B_u\) coefficients and their complete-fiber correlations. The displayed identities give no target-cost way to evaluate those higher coefficients. They impose no lower bound on other arithmetic methods.

The paid residues here are fixed small moduli or conditional encodings from supplied calibrated words. A growing modulus large enough for the interval receivers remains to be acquired.
