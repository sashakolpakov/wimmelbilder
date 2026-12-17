# A quadratic twist tag is nearly blind at one prime

Take independent uniform CRT origins on four marked curves \(y^2=x^3+B\) over \(N=pq\), \(p\ne q>3\), conditioning initially on the four \(x,y,B\) being units on both sides. The public selection rule may observe the four Jacobi symbols \(J_i=(B_i/N)\), the modulus, and public coins independent of the origins. A partition compares the product of two lanes with the product of the other two. The rule in the frozen benchmark minimizes the imbalance of the two sums of \(J_i\), with a modulus-only hash ordering for ties. The statements below concern independent random origins; the real benchmark seeds are deterministic.

At one prime \(r\), put \(t=y^2/x^3\). It is uniform over the nonzero residues different from 1. Euler's criterion gives \(\chi_r(x)=\chi_r(t)\), hence \(\chi_r(B)=\chi_r(t(t-1))\). The complete character sum of the quadratic is \(-1\). One direct proof counts pairs \(u^2=t(t-1)\) via \((2t-1-2u)(2t-1+2u)=1\), which has \(r-1\) ordered solutions. This yields \(E\chi_r(B)=-1/(r-2)\) exactly.

Conditional on every origin and complete transfer orbit at \(p\), the public signs are the fixed signs \(L_i=\chi_p(B_i)\) times four independent partner signs of mean \(-\epsilon\), \(\epsilon=1/(q-2)\). For an arbitrary function of the four observed bits their law differs from independent fair bits in TV by at most \(2\epsilon\), by coordinatewise coupling. The rule actually tested is invariant under the simultaneous change \(J\mapsto-J\). For this quotient the exact TV is
\[
\Delta_q=(6\epsilon^2+\epsilon^4)/8 .
\]
To see this, after averaging the two orientations the density against the folded fair word is
\[
1+\epsilon^2\sum_{i<j}(L_iJ_i)(L_jJ_j)+\epsilon^4\prod_i L_iJ_i .
\]
Only the folded class where all \(L_iJ_i\) are identical has positive excess; it has fair mass \(1/8\). No correlation assumption between the sites of a single orbit is needed.

For a local event depending on a chosen partition, suppose each of the three fixed partitions has the same marginal hit probability \(\alpha_p\) by exchangeability of the four lanes. One example is the existence of any regular equality of two products through the fixed width. A selector based on four independent fair public bits is independent of all \(p\)-origins; its local hit rate is therefore \(\alpha_p\), regardless of the possibly uneven probabilities with which it selects each partition. Conditional TV now gives that any simultaneous-sign-invariant Jacobi-only rule changes the local success rate from \(\alpha_p\) by at most \(\Delta_q\). Likewise at \(q\), with error \(\Delta_p\). The claim does not extend to reading the entire originally hidden \(p\)-profile through the other prime, to a different tag, or to selecting among arbitrarily many new circuits after seeing raw curve coordinates.

For the two-prime *union* of the local section events the distinction matters. In the ideal experiments where all scheduled local addresses remain usable (or with locally defined prefixes), let \(E_{r,a}\) denote a hit on some queried tuple at \(r\) for partition \(a\). Since the complete origin tapes at \(p,q\) are independent, for every fixed \(a\), \(P(E_{p,a}\cap E_{q,a})=\alpha_p\alpha_q\). For a selected \(A\), the same intersection has probability at most \(3\alpha_p\alpha_q\) by a union bound, with no conditioning on the selected value. A proper mixed hit indicator \(V_a\), equal to one when a tuple agrees at exactly one prime, lies between the XOR and the OR of the two aggregate indicators. Consequently the difference in mean verified rate between the selected and fixed partitions is bounded in absolute value by \(\Delta_p+\Delta_q+6\alpha_p\alpha_q\). For an implementation abandoning a whole lane on a nonunit coordinate, include the chance that either side truncates a regular schedule or supplies a separate guard. The exact numerical grades make all these possible discrepancies visible. This theorem prices a single prime sharply; it leaves room for a measurable finite-panel effect on joint verification when both local hit rates are large.

The same tag can be read off the actual initial marked value:
\[
\chi_r(B)=\chi_r(1728(1728-z)).
\]
Repeating this quadratic tag down the Hessian trajectory offers no new sign away from its branch points, since
\[
1728-H(z)=\frac{(z-1728)(z+13824)^2}{27z^2}.
\]
At regular unit entries with the displayed factors units, the new native sign equals the old sign times \(\chi_r(-3)\). Over the public modulus the multiplier is the publicly computable Jacobi symbol of \(-3\). A nonunit is a separate direct gcd test, and a global equality has to be recorded as such.
