# What a full dyadic slope prefix measures

For a balanced odd semiprime \(N=pq,\ p<q<2p\), certain sums of many Fourier slopes are exact nonnegative tests for a prefix of \(p/q\) or \(q/p\). Once the prefix modulus is at least \(N^{1/4}\), the test is computable in polynomial bit time at any requested prefix. The early prefix decisions remain open. This is an identity for the actual full-conductor part of the [two-window Fourier expansion](two-factor-windows-and-computable-fourier-orbits.md).

Use \(H=2\lceil\sqrt N\rceil\), \(f(u)=(1-|u|/H)_+\) on centered representatives, and a power of four \(U\asymp N\) with \(U/2>N+H^2\). For \(L\) a power of two dividing \(\sqrt U\), fix a residue \(d_0\bmod L\). Sum precisely the frequency pairs \((h,hd)\bmod U\) with \(h\) odd and \(d=d_0\bmod L\). Write \(S_L(d_0,a)\) for their total contribution to the reading at label \(a\), and \(g_a(u)=f(u)\cos(2\pi au/U)\). Then
\[
 S_L(d_0,a)=\frac12\sum_{\substack{uv=N\\d_0v^2=N\bmod L}}
                  g_a(u) f(v),
\]
where all signed integer factorizations are allowed and the windows give zero weight outside their supports.

To prove the identity, expand the two normalized window coefficients as in the single-slope calculation. For a physical pair \(u,v\), one sums \(U^{-2}e_U(h(x-u)+hd(y-v))\) over the specified \(h,d\) and odd \(y\), where \(x=N/y\bmod U\). Summing \(d\) first gives a factor \(J=U/L\) and the restriction \(y=v\bmod J\), because \(h\) is odd. Thus \(v\) is odd and \(y=v+Jk\), \(k\bmod L\). As \(U\mid J^2\), the inverse satisfies \(x=N/v-JkN/v^2\bmod U\). The \(k\)-sum gives \(L\mathbf1_{d_0v^2=N\bmod L}\). The remaining odd \(h\)-sum, divided by \(U\), equals
\[
       \mathbf1_{uv=N\bmod U}-\tfrac12\mathbf1_{uv=N\bmod U/2}.
\]
Both congruences are precisely integer equality on these windows. The derivation also holds at \(L=1\).

At \(a=0\) the result is \(c\) times the number of the two orientations \(p/q,q/p\) equal to \(d_0\bmod L\), counting both if they coincide. Here \(c=f(p)f(q)\ge(1-1/\sqrt2)/2\), and division in the addresses is by inversion modulo the dyadic \(L\). Thus an absolute error below \((1-1/\sqrt2)/8\) separates occupancy from emptiness. Along the binary tree there are at most two occupied prefixes at each level. Approximating the two child masses of each retained prefix to this accuracy (with suitably amplified reliability if randomized) would give a factor after only \(O(\log N)\) decisions. Computing the root mass is unnecessary since the root is known to be occupied.

There is already a price for the deep decisions. For an odd proposed \(d_0\), an occupied prefix implies the larger prime \(q\) satisfies one of \(q^2=Nd_0\bmod L\) and \(q^2=N/d_0\bmod L\). List the at most eight root classes by binary lifting; an even \(d_0\) at \(L>1\) is empty. For each representative \(r\) seek \(q=r+Lt\) in \([\sqrt N,\sqrt{2N}]\). Break the \(t\)-interval into blocks of length \(\max(1,\lfloor N^{1/4}/4\rfloor)\). In a block starting at \(t_0\), the monic linear polynomial \(z+t_0+rL^{-1}\bmod N\) has gcd at least \(q\ge\sqrt N\) at \(z=t-t_0\) if the putative divisor is present. The classical unknown-divisor small-root theorem lists all such small \(z\) in polynomial bit time. Verify each candidate divisor and its orientation; if none is found the class is empty. With a split, the sum at any label is explicitly evaluable. This is the same arithmetic completion previously used for supplied factor residues. [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2) · [Earlier residue search](when-prime-power-grids-give-factor-residues.md)

The resulting cost is \(O((1+N^{1/4}/L)\operatorname{poly}(\log N,b))\) for requested precision \(2^{-b}\), including empty prefixes. In particular a specified class containing order \(N^{3/4}\) individual slopes at \(L\asymp N^{1/4}\) can be summed in polynomial time. It is the unknown address that matters: enumerating all prefixes at that level still incurs a power-of-\(N\) cost. The constant occupation gap specifies what a cheaper early-prefix procedure must resolve.
