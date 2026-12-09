# First-factor probabilities in joint Gibbs updates

Let \(m=pq\) for distinct primes \(p,q>3\), and \(b=mr\) for a known third prime \(r>3\). Start with two independent positive operands of mass \(\xi_s(x)\propto x^{-s}{\bf1}_{3\nmid x}\), \(s>1\), and \(k\) independent uniform labels \(a_i\bmod b\). Condition on \(a_i xy=0\bmod b\) for all \(i\). Zero labels are included. Call an operand or a label a hit if its gcd with \(m\) equals \(p\) or \(q\).

An update refreshes one operand and \(0\le j\le k\) labels from their joint law conditional on the opposite operand and all retained labels. From any feasible state with no hit, the probability of a first hit in this update is at most
\[
 \min\!\left(1,\ \sum_{\ell=p,q}\left(\ell^{-s}
                +\tfrac54\ell^{-|s-j|}+j/\ell\right)\right).
 \tag{1}
\]
The operand-only bound improves to \(p^{-s}+q^{-s}\). Refreshing only \(j\) labels has bound \(j(p^{-1}+q^{-1})\).

## Conditional odds

Every observed variable before a hit is either zero or a unit modulo \(m\). For the unrestricted operand law, \(\Pr(\ell\mid x)=\ell^{-s}\), independently at \(p,q,r\), by scaling the sum of its weights over multiples. Label counts also factor by the Chinese remainder theorem. Consequently the constraints at \(r\) leave the following cases unchanged.

1. If \(m\mid y\), the refreshed operand \(x\) has its base indicators at \(p,q\). Refreshed labels are uniform modulo \(m\). A union bound gives the first and last terms of (1).
2. If \(y\) and any retained label are units modulo \(m\), the refreshed operand must be zero modulo \(m\). The new labels are uniform modulo \(m\).
3. If \(y\) is a unit and all retained labels vanish modulo \(m\), each new label has \(\ell\) choices at \(\ell\mid x\) and just one choice at \(\ell\nmid x\). The two divisibility indicators of \(x\) remain independent with probabilities
\[
            t_\ell(s,j)=\frac{\ell^j}{\ell^s-1+\ell^j}.
\]
For \(j\le s\) bound a split of \(x\) by \(t_p+t_q\), using \(t_\ell\le(5/4)\ell^{-(s-j)}\). For \(j\ge s\) use \((1-t_p)+(1-t_q)\), with \(1-t_\ell\le\ell^{-(j-s)}\). If the operand stays unsplit, the new labels are either all forced to vanish modulo \(m\) or are uniform there. This gives (1). Putting \(j=0\) in the exact formula proves the operand-only bound. With both operands fixed and unsplit their product is likewise a unit or zero modulo \(m\), proving the label-only estimate.

At the explicit start \(x=y=1,\ a_i=0\), the third case always applies. If \(|s-j|\le1/\log m\), then \(t_\ell\) and \(1-t_\ell\) both exceed \(1/5\), since \(e^{-1}\le\ell^{s-j}\le e\) and \(1-\ell^{-s}\ge4/5\). A single exact update exposes a proper gcd through its operand with probability at least \(2/25\). In particular \(s=j=2\) suffices when two labels can be refreshed. This is also a reduction from factoring this input class to sampling that block. Its hypothesis charges the operation that generates the fresh variables.

## Adaptive schedules

Let \(I_0\) bound the probability of a hit in any initial particle. The schedule can choose parameters, particles and blocks from the past, provided the retained states are feasible and each fresh conditional is drawn with its prescribed law. If \(B_t\) is the bound for the chosen step, then for a budget of \(T\) updates
\[
 \Pr(\text{hit by }T)\le I_0+
  {\mathbb E}\sum_{t=1}^T {\bf1}_{\text{no earlier hit}}\min(1,B_t).
\]
This follows by conditioning on the history at each first hit. Copying, exchanging or discarding particles, reweighting them, deleting labels, and appending zeros introduce no new hit. Freshly generated variables require their own conditional or initialization bound. The observable in this count is the gcd of an operand or label with \(m\).

In a joint initialization at \((s,k)=(2,1)\), integrating the single label gives weight \((xy,b)\). Put \(\rho_\ell=1-(1-\ell^{-2})^2\). The probability that \(\ell\) divides the product is \(\ell\rho_\ell/(1+(\ell-1)\rho_\ell)\le2/\ell\). If neither prime divides the product, both operands are units and the label must vanish modulo \(m\). Thus \(M\) such initializations cost at most \(2M(p^{-1}+q^{-1})\) in the first-hit bound. With ordinary operand refreshes at any \(s>1\) and joint updates at \((s,j)=(2,1)\), constant success on balanced inputs requires \(\Omega(\sqrt m)\) charged initializations and updates, counting all fresh labels. A fixed-phase fiber or a global restriction on the numerator defines another conditional law. [Joint numerator refreshes](semiprime-recovery-2026-12-01/joint-numerator-refreshes-for-a-symmetric-fejer-law.md)
