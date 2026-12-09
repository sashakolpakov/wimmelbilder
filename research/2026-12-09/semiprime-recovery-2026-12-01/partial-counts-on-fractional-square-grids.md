# Computed columns on a square-denominator grid

The [fractional-window count comparison](factor-residues-from-fractional-window-counts.md) admits odd composite moduli as well. For a unit \(h=-\ell^{-1}\bmod m\), multiplication by \(h\) still permutes the grid and the same bounded-variation proof applies. Use pairwise coprime odd prime squares \(m=s^2\ge257\) for CRT and skip zero frequency during decoding. The sign and its conjugate remain distinct. Square denominators let us transport each counted root to an ordinary representative at the origin.

Take an odd squarefree semiprime \(N\), \(m=s^2\) a unit, \(B\ge1\), and a signed integer \(d\) with \((d/N)=-1\). Assume \(2|d|mB<N\). For \(0\le t<m\) the two unfiltered integer columns are
\[
    \sum_{|j|<B}(B-|j|)R(e(t+mj)),\qquad e=1,d .
\]
Indeed multiplication of a root by \(s\) sends a root at \(e(t/m+j)\) to one at \(e(t+mj)\). Half the sum of the two columns is \(C_B(t/m)\). The program works with the transported roots \(0\le z<N\), and retains \(z\) when the nearest integer to \(z^2/N\) is zero or its squarefree part is at most \(U\). For a negative centered remainder the quotient is the ceiling. Changing the representatives before this filter could change the selected set.

## Exact computation

Let \(W=|d|(mB-1)\). The root \(z=0\) contributes weight \(B\) only at \(t=0\) in each arm. Squarefreeness of \(N\) makes this the sole zero root. Positive roots with quotient zero form the ordinary square family. For each squarefree \(1\le u\le\min(U,N-1)\), the positive-quotient families are primitive pairs with
\[
                a=z_0^2-uNv_0^2,\qquad 0<|a|\le W .
\]
Their scales \(c\) run from one through \(\min(\lfloor(N-1)/z_0\rfloor,\lfloor\sqrt{W/|a|}\rfloor)\). Uniqueness follows on dividing the root and the quotient's square factor by their gcd. Since \(N\) is squarefree and \(u<N\), \(uN\) is nonsquare.

The [continued-fraction enumeration](square_window_lifts.py) now handles either sign at variable width. On \(V\le v_0<2V\), a candidate slope lies within \(J/v_0^2\) of \(\sqrt{uN}\), where \(J=\lceil W/\lfloor\sqrt{uN}\rfloor\rceil\). A convergent with denominator at most \(V\) and successor greater than \(V\) leaves \(O(1+J)\) possible integer determinants. At a nonzero determinant the rational enclosure has width \(O((1+J)/V^2)\), and distinct slopes on that line have spacing at least \(1/(4V^2)\). Both endpoints give simple integer inequalities. Thus the cost in candidates per \(u\) is \(O((1+J)^2\log N)\). [Previous positive-width derivation](fourier-readings-on-small-squarefree-lifts.md)

For each returned family solve \(e\mid ac^2\) and route the integer \(ac^2/e\) to its numerator \(t\bmod m\). A fixed congruence class of \(c\bmod |e|m\) has a constant output column. Its admissible scalings start at a known lower endpoint and end at a known upper endpoint, with an ordinary sum of squares giving the total triangular weight exactly. The [paired count implementation](paired_square_window_counts.py) returns the two arrays separately, so their sum is twice the selected positive count. Comparison with direct enumeration gave agreement on all 49,904 integer column entries in 1,016 parameter sets, including both signs of \(d\). The original positive-window checks still pass.

For balanced semiprimes, \(B\asymp\sqrt N\), \(m=\operatorname{poly}(\log N)\), and \(|d|,U\le\exp(O(Q_N))\), this costs \(\exp(O(Q_N))\) including all columns. The small-\(d\) hypothesis holds unconditionally with \(d=-1\) on \(N=3\bmod4\). For other inputs it is explicit. The sizes of \(|d|\) and \(W/\sqrt N\) both enter the invoice. In particular the claim does not charge an arbitrary uniform Jacobi-negative dilation as a small integer.

## Variation left outside the computed portion

Let \(M\) count the nonzero families from both arms after the integrality restriction on \(ac^2/e\), including any quotient-zero square families. Normalize their combined counts by \(2B\). On the unit numerators this array has the form
\[
                         c_0+c_1\chi_s(t)+O(M)
\]
uniformly, with constants independent of \(t\). The same holds after subtracting a constant baseline or restricting to a fixed set of complete families.

To prove this, divisibility \(e\mid ac^2\) selects the multiples of one integer \(c_0'\) by prime valuations. After scaling, the offsets take the form \(b x^2\) for an integer \(b\ne0\), with \(x\) in an initial interval. For a unit \(t\), a family with \(s\mid b\) makes no contribution. Otherwise \(b x^2=t\bmod s^2\) gives \(1+\chi_s(t)\chi_s(b)\) classes of \(x\bmod m\). Its weight divided by \(B\) is \((1-|b x^2-t|/(mB))_+\). Replacing \(t\) by zero in this weight costs at most \(1/B\) at each of \(O(1+\sqrt{m(B+1)}/m)\) selected points. The resulting weights decrease from at most one to zero. Partial summation gives a discrepancy at most one between a sum on any single progression and \(1/m\) times the full sum. This proves the formula for every sign of \(b\).

The full centered count \(V_B(t/m)\) varies on a larger scale. In any one nonzero residue class modulo \(s\), the arguments \(ht/m\) run over a translate of the \(s\)-point grid. The leading cosine exceeds \(1/2\) at at least \(s/3-1\) points, and is below \(-1/2\) at at least \(s/3-1\) others. The phase correction is at most \(2\pi/\ell\), the harmonic tail is at most 0.266 of the first amplitude, and that amplitude is at least \(0.48\sqrt B\) at the favorable width. Thus at least these many points on each side have \(V_B>0.10\sqrt B\) or \(V_B<-0.10\sqrt B\), respectively, for \(\ell>4096\). When \(M=\exp(O(Q_N))=o(\sqrt B)\), the selected array, even with an arbitrary common correction within each class modulo \(s\), cannot approximate this signed count to \(o(\sqrt B)\) in mean absolute error on the unit grid. The estimate concerns these actual weighted sums and the fixed choice of retained families. It leaves acquisition using the omitted roots, finer data inside a family, or a different observation open.
