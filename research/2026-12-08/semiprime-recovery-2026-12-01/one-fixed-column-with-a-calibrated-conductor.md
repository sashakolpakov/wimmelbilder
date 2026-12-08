# A fixed column with a calibrated hidden conductor

The signed-character table can retain one declared value at a prescribed public unit without first deciding whether that unit is a square at every prime of the input. The declaration is correct on an inverse-polynomial fraction of setups, for one fixed hidden conductor throughout each trial. This supplies setup information; it does not acquire the informative Fourier signs on a growing family of grids.

Let \(N\) be an odd composite with at least two distinct prime factors, \(n=\lceil\log_2(N+1)\rceil\), and \(a\) a public unit modulo \(N\). A polynomial-cost setup returns a signed spatial source, a fixed table and tag, and a declaration \(\kappa\in\{+1,-1\}\). With probability at least \(3/(64n)\), its signed signal is exactly \(\chi_s\), repeated on the \(N\)-grid, for a squarefree divisor satisfying
\[
             1<s\le\sqrt N,\qquad \chi_s(a)=\kappa.
\]
The setup does not recognize this event. A downstream factoring reduction still needs verified outputs and charged caps on every trial.

## Two setup branches

Choose \(k\) uniformly from \(1,\ldots,n\) and choose one of two branches fairly. In branch 0, draw \(k\) independent uniform units as the columns and declare \(\kappa=+1\). In branch 1, use \(a\) as the first column and draw \(k-1\) independent uniform units. In either branch choose an independent uniform nonzero tag \(e\in\mathbf F_2^k\). In branch 1 declare \(\kappa=(-1)^{e_1}\). Keep the table, tag, and declaration fixed for the entire inference attempt.

Use the public record law in [Isolating one hidden divisor](isolating-one-divisor-in-the-ordered-fourier-bit-test.md). It squares each fresh residue on the prime-power components where it is a unit, keeps it unsquared on the other components, multiplies by a fresh fair table word, and returns the tag sign. This construction can use an arbitrary fixed table. Its proof of the character law requires the local sign matrix to be invertible, irrespective of how its columns were selected.

For the proof let \(r=\omega(N)\), let \(M\) be the matrix of local Legendre sign bits, and let \(v\) be the local sign column of \(a\). Conditional on \(k=r\) and invertibility, the record proof gives the signal \(\chi_s\), including nonunit positions and repeated prime powers, with
\[
       c=M^{-T}e,\qquad s=\prod_{\ell:\,c_\ell=1}\ell.
\]
If \(v=0\), branch 0 has invertibility probability \(\prod_{j=1}^r(1-2^{-j})\ge9/32\). Every selected character then satisfies \(\chi_s(a)=+1\). If \(v\ne0\), branch 1 has invertibility probability \(\prod_{j=1}^{r-1}(1-2^{-j})\ge9/32\): each new independent uniform column must avoid the span of those already chosen. On this event \(c\cdot v=e_1\), proving its declaration. The setup does not test which case holds.

For every fixed invertible matrix, the uniform nonzero tag makes \(c\) uniform among nonzero vectors. Pair each nonempty proper subset of the prime divisors with its complement. Their products multiply to \(\operatorname{rad}(N)\le N\), so at least one product in each pair is at most \(\sqrt N\). Consequently
\[
 \Pr(1<s\le\sqrt N\mid M\text{ invertible})
 \ge\frac{2^r-2}{2(2^r-1)}\ge\frac13.
\]
This applies also with a fixed first column. Choosing the appropriate branch, guessing \(r\), obtaining invertibility, and selecting a small conductor therefore succeeds with probability at least
\[
       \frac12\frac1n\frac9{32}\frac13=\frac3{64n}.
\]
Unit sampling and every record cost expected polynomial bit work. A proper gcd encountered during sampling may be returned as a factor. Continuing through those exits gives the complete reference record law. Declarations on the other setups may be incorrect.

## The grid of size five and the scope of the declaration

If \(5\nmid N\), use \(a=5\). Quadratic reciprocity gives \(\chi_s(5)=(s/5)\). A correct declaration specifies \(s\bmod5\) up to sign: the pair \(\{1,4\}\) for \(\kappa=+1\), and \(\{2,3\}\) for \(\kappa=-1\). Inversion and multiplication by the public residue \(N\bmod5\) similarly specify \(Q=N/s\) up to sign. Padding to length \(M=tN\) and period \(P=ts\) preserves this cofactor.

Thus the fundamental-harmonic profile \(\cos(2\pi Qv/5)\) is known on a good setup. Bounded responses with that mean to prescribed precision can be generated in polynomial bit work. The actual bin-conditioned response also contains other harmonics, the individual padding channel, and physical-lag rounding. This setup result does not remove those contributions; they require a separate posterior accuracy argument.

For an odd auxiliary prime \(B\), first screen \(\gcd(B,N)\) and use \(a=(-1)^{(B-1)/2}B\). Reciprocity similarly gives \(\chi_s(a)=(s/B)\). This determines one quadratic class. For \(B\equiv1\pmod4\), each such class contains \((B-1)/4\) antipodal pairs. For \(B\equiv3\pmod4\), each antipodal pair contains one element of each class. Apart from the trivial folded grid at three, five is the only prime grid whose whole cosine profile is determined by this single declaration.

Changing the prescribed column and rerunning the setup may change \(s\). Those residues cannot be combined by CRT as residues of one divisor. The one-table, one-tag requirement in the [general-input Fourier reduction](one-balanced-fourier-reading-for-general-inputs.md) remains. This lemma alone does not give the all-input \(L_N[1/4,O(1)]\) bound.
