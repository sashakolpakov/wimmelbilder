# Thin convex product bands and factor windows

Let \(N\ge4\) be an integer and \(L=\operatorname{bitlen}(N)\). Suppose a supplied bounded convex patch, in an affine lattice coset of rank at most two, admits positive integer operand pairs \((x,y)\). Inside one exact-length band \(2^h\le x<2^{h+1}\), retain \(2\le x\le\lfloor\sqrt N\rfloor\), \(2\le y<N\), and \(xy\ge N\). If the maximum retained integer product is \(N+r\), all retained first coordinates fit in
\[
                    O(1+\sqrt r/N^{1/4})
\]
aligned short-divisor windows. Their locations can be found by integer linear optimization. In particular a patch with \(r\le\sqrt N\) takes only a constant number of windows in that band, regardless of how many integer sites it contains. The [midpoint bound for exact product pairs](factor-witnesses-from-concentrated-gaussian-mixtures.md#midpoints-and-individual-component-modes) and the [short-window divisor receiver](summing-binary-affine-powers-on-short-factor-windows.md#listing-every-retained-pair-in-a-window) supply the two ingredients. The width estimate below uses the slack at all admitted integer sites.

## Measuring the slack and the width

Work in the supplied injective integer coordinates of the coset, with an affine map to the physical pair. Require paid integer feasibility and linear optimization after intersecting the patch with the displayed bounds, with \(xy\ge V\) for a given positive integer \(V\), and with one parameter parity class. These operations are polynomial in the written data for a bounded convex set given by a fixed-variable rational polynomial formula, charging its length, degrees and coefficient heights. On positive operands the product superlevel is the convex epigraph \(y\ge V/x\). Pullback by the affine map preserves convexity. A parity class is parametrized by substituting \(2u+b\) in the lattice parameters. Strict integer endpoints such as \(x<2^{h+1}\) can be tightened by one. [Khachiyan and Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

Discard an empty band. On a nonempty one, integer feasibility of \(xy\ge V\) is monotone in \(V\). Binary search for the largest feasible \(V\) using the physical upper bound \(N^2\), with \(O(L)\) calls, and take \(r=V-N\). A certified upper bound on \(r\) suffices instead. The maximum is taken over **all** retained integer sites before splitting by parity.

Take two retained sites \((x_i,y_i)\), \(i=1,2\), of the same parameter parity. Their midpoint is the affine image of an integer parameter, and convexity keeps it in the patch, in the band and above the hyperbola. It can belong to another parity class. Since \(y_i\ge N/x_i\), its product satisfies
\[
 N+r\ \ge\ \frac{(x_1+x_2)(y_1+y_2)}4
       \ \ge\ N\frac{(x_1+x_2)^2}{4x_1x_2}
       =N+N\frac{(x_1-x_2)^2}{4x_1x_2}.
\]
Consequently
\[
              |x_1-x_2|\le2\sqrt{r x_1x_2/N}
                          \le 2^{h+2}\sqrt{r/N}.
\]
With two linear optimizations per nonempty parity class, compute its minimum and maximum physical \(x\). Their inclusive interval covers every first coordinate of that class, also when its extrema coincide. There are at most four classes. This proof only uses the upper-product bound on integer sites, including the legal midpoints. A real thin-band assumption is unnecessary.

## Counting and using the windows

Write \(U=L+1\) and \(w_h=\lfloor h^2/U\rfloor\). For either endpoint tie use the unique aligned half-open window \([c2^{w_h},(c+1)2^{w_h})\) that contains the endpoint. An inclusive integer interval \([A,B]\) visits exactly \(\lfloor B/2^{w_h}\rfloor-\lfloor A/2^{w_h}\rfloor+1\) windows. This is at most \(2+(B-A)2^{-w_h}\). Substituting the parity-class width and \(h-h^2/U\le U/4\) gives
\[
  2+4\,2^{h-w_h}\sqrt{r/N}
       \ \le\ 2+8\,2^{(L+1)/4}\sqrt{r/N}
       =O(1+\sqrt r/N^{1/4}),
\]
since \(2^{L-1}\le N\). Taking the union over the at most four classes preserves the bound. Enumerate these windows and remove duplicates. For each, the unknown-divisor lattice calculation lists all \(x\) of length \(h+1\) in that window dividing \(N\) in polynomial bit time, including empty windows and composite divisors. The version with eight consecutive shifted intervals uses a monic linear polynomial and permits even moduli. If several positive moduli \(n=N+j<2^{L+1}\) are requested, this same window receiver can be run on each, charging each run and separately justifying that the windows cover its intended sites. [Uniform determinant and root verification](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof) · [Consecutive-interval version](summing-binary-affine-powers-on-short-factor-windows.md#listing-every-retained-pair-in-a-window)

For a claim about the supplied patch, check divisibility and properness and test the reconstructed \((x,N/x)\) for membership in the patch and coset. Charge acquisition of the patch, optimization and membership procedures, including their numerical parameters. For an explicit family, add the costs over all attempted patches and length bands, allowing reuse of identical divisor windows. A patch whose projection covers no true divisor can still cost optimization and window tests. Finding every factor represented by a patch and proving that some supplied patch represents a factor on each input are different obligations.

## What blanket coverage costs

For large \(N\), consider every integer \(x\in[\sqrt N/2,\sqrt N]\) and \(y=\lceil N/x\rceil\). There are \(\Theta(\sqrt N)\) distinct first coordinates and \(N\le xy<N+x\), including equality at a divisor. In any occupied length band \(h\le(\log_2 N)/2\), so the aligned window width satisfies \(2^{w_h}\le N^{1/4}\). An explicit list of these divisor windows covering every such row must therefore contain \(\Omega(N^{1/4})\) distinct windows. The same order holds if only odd first coordinates are required. The balanced interval meets at most two consecutive length bands; in particular a blanket cover by patches with \(r\le\sqrt N\) on each such band requires \(\Omega(N^{1/4})\) patches.

The lower bound charges these explicitly listed physical windows, or the stipulated bounded-slack patches. It does not lower-bound a search that jointly processes many windows or only covers the actual divisor rows. A cheap construction guaranteeing the latter coverage for each input remains open.
