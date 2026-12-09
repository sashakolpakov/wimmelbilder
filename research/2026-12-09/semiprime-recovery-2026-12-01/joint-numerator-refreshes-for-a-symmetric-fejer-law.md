# Joint numerator refreshes for a symmetric Fejér law

Let \(b\ge1\) be supplied in binary with \(3\nmid b\), and let \(H\ge b\) be a binary integer. Write
\[
 K_H(t)=\frac1H\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2,
 \qquad \zeta_3(s)=(1-3^{-s})\zeta(s).
\]
The following joint law, on \(a\in\{0,\ldots,b-1\}\) and positive \(x,y\) with \(3\nmid xy\), has an exact sampler of expected bit work polynomial in \(\log(2b)+\log(2H)\):
\[
 \Pr(a,x,y)\ \propto\ x^{-2}y^{-2}K_H(axy/b).                    \tag{1}
\]
Neither the factorization of \(b\) nor the normalizing constant is supplied or computed. The output operands have unbounded support; their binary lengths have polynomial moments in the input length. The algorithm is exact in distribution and uses polynomial expected random-bit work, rather than a deterministic bound on output length. The law with \(a\) restricted to units is different: below we acquire its conditional refresh at a supplied phase, not its joint normalization or a draw from its full law.

This is a new joint sampling operation alongside the paid Bernoulli evaluation of a supplied one-operand Fejér reading. It does not acquire an all-input factoring algorithm. [The scalar Fejér source and its normalization](../adaptive-fejer-evaluation-on-uniform-strides.md) supply the surrounding physical convention. The direct envelope argument below is self-contained. The fixed-phase unit refresh was derived independently by the beta support reviewer; the general-\(H\) numerator completion was independently checked by the convex-source reviewer.

## Exact numerator average

For a supplied product \(n=xy\), put \(g=(n,b)\), \(q=b/g\), and \(R=H\bmod q\), with \(0\le R<q\). Reduction of the numerator gives
\[
 A_H(q):=\frac1b\sum_{a=0}^{b-1}K_H(an/b)
 =\frac Hq+\frac{R(q-R)}{Hq}.
                                                               \tag{2}
\]
Indeed, the Fourier expansion of \(K_H\) leaves precisely the differences divisible by \(q\). Equivalently, writing \(H=tq+R\), the \(q\) residue classes among \(0,\ldots,H-1\) have sizes \(t+1\) or \(t\); their squared sizes sum to \(H^2/q+R(q-R)/q\), and division by \(H\) gives (2). This covers \(q=1\). Since \(H\ge q\),
\[
 \frac{Hg}{b}\le A_H(q)\le\frac{5Hg}{4b}.                       \tag{3}
\]
All values in (2) are rational and have polynomial binary size.

Here is an explicit envelope on the operands. Set \(B=2^k\), where \(k=\lceil\log_2 b\rceil\). On a dyadic block \(2^j\le u<2^{j+1}\), define
\[
 w_b(u)=
 \begin{cases}2^{-j},&j<k,\\ B2^{-2j},&j\ge k.\end{cases}
 \qquad W_b:=\sum_{u\ge1}w_b(u)=k+2.
                                                               \tag{4}
\]
Then \(w_b(u)\ge\min(u,b)/u^2\). Each of the first \(k\) blocks has mass one; the remaining block masses are \(1,1/2,1/4,\ldots\). Thus sampling \(w_b/W_b\) uses a finite rational choice, a geometric tail index, and a uniform integer in the selected block, all without factoring.

Draw \(x,y\) independently from (4). Reject if \(3\mid xy\); otherwise accept with the exact rational probability
\[
 \frac{x^{-2}y^{-2}A_H(b/(xy,b))}
 {(5H/(4b))w_b(x)w_b(y)}.                                      \tag{5}
\]
This lies in \([0,1]\), because
\((xy,b)\le\min(x,b)\min(y,b)\). The operand normalizer is at least \(H/b\), by the admitted pair \(x=y=1\). Hence acceptance is at least \(4/(5W_b^2)\). Conditional on acceptance, the pair has precisely the marginal of (1). Rational coins can use fair-bit comparison; they need no normalizer. The proposal's tail index is geometric. Polynomially many expected trials and geometric output tails give the stated polynomial expected bit cost, including gcds and rational arithmetic on the actual operand lengths.

## Completing the numerator without a denominator inventory

For accepted \(x,y\), let \(n'=xy/g\). Multiplication by \(n'\) permutes residues modulo \(q\). It suffices to sample \(c\bmod q\) with mass \(K_H(c/q)\); then set \(a_0=c(n')^{-1}\bmod q\) and draw uniformly among \(a_0+qz\), \(0\le z<g\). For \(q=1\), simply draw a uniform numerator modulo \(b\).

For \(q>1\), give \(c=0\) envelope mass \(H\). Partition the other residues into \(O(\log q)\) disjoint blocks according to
\(2^j\le s=\min(c,q-c)<2^{j+1}\), splitting into the two sides and assigning a midpoint once. On each such block use constant envelope
\[
 E_j=\frac{q^2}{4H\,2^{2j}}.
\]
The sine bound gives \(K_H(c/q)\le E_j\). There are at most \(2\cdot2^j\) sites in the combined block, so the nonzero envelope mass is at most \(q^2/H\le H\). Its total mass is therefore at most \(2H\), whereas the actual total is
\(qA_H(q)=H+R(q-R)/H\ge H\). Select a block by its explicitly computed rational mass, choose a uniform site, and reject using \(K_H(c/q)/E_j\). Acceptance is at least \(1/2\).

The zero proposal always accepts. At a nonzero proposal, reduce the numerator sine to \(\sin(\pi R c/q)\); its zero is decided by \(q\mid Rc\), and the denominator satisfies \(\sin^2(\pi c/q)\ge4/q^2\). Enclosures to \(t\) absolute bits of the acceptance probability cost polynomial work in \(t+\log(2Hq)\), by ordinary sine evaluation. Comparing a fresh uniform binary expansion with successively refined enclosures implements an exact coin: the chance of requiring more than \(t\) guarded bits is \(O(2^{-t})\). Thus the expected bit cost is polynomial even when a probability is extremely close to zero or one. No numerical \(q\)- or \(H\)-long loop is used.

When \(b\mid H\), this completion simplifies to a uniform draw from the \(g\) numerators satisfying \(b\mid axy\), because
\[
 K_H(axy/b)=H\,\mathbf1_{b\mid axy}.                            \tag{6}
\]
In contrast, averaging (6) over unit numerators gives \(H\mathbf1_{b\mid xy}\), not \(Hg/b\).

## What the refreshed law reveals on balanced inputs

Assume for this calculation that \(b=pqr\) is squarefree, with distinct primes different from three, \(m=pq\) balanced, and \(r>m\) a known padding prime. No such decomposition is used by the sampler. If \(b\mid H\), its operand law is proportional to \(x^{-2}y^{-2}(xy,b)\). Put
\[
 u_\ell=2\ell^{-2}-\ell^{-4},\qquad
 Z_\ell=1+(\ell-1)u_\ell\quad(\ell\mid b).
\]
The base reciprocal-square law gives \(\Pr(\ell\mid xy)=u_\ell\), independently at the different primes. Weighting by the gcd therefore gives normalizer
\(\zeta_3(2)^2\prod_{\ell\mid b}Z_\ell\), and
\[
 t_\ell:=\Pr(\ell\mid xy)=\frac{\ell u_\ell}{Z_\ell},
 \qquad s_\ell:=\Pr(\ell\mid x)=\frac1{\ell Z_\ell}.
                                                               \tag{7}
\]
Consequently the probabilities of a proper gcd with \(m\) from \(xy\), or from \(x\) alone, are respectively
\(t_p+t_q-2t_pt_q\) and \(s_p+s_q-2s_ps_q\). Both are \(\Theta(1/p+1/q)=\Theta(m^{-1/2})\). The known prime \(r\) does not change these expressions. For general \(H\ge b\), (3) makes the operand law's density relative to this comparison law lie between \(4/5\) and \(5/4\), so the same orders hold. These are properties of the actual refreshed distribution, not lower bounds on other algorithms.

One useful conditional target can be stated exactly when \(b=m=pq\) and \(b\mid H\). Deleting the single numerator \(a=0\) changes the operand weight to \(x^{-2}y^{-2}((xy,m)-1)\). Moreover,
\[
 \Pr(a\ne0)=1-\frac1{Z_pZ_q},\qquad
 \Pr((a,m)=1\mid a\ne0)=
 \frac{\varphi(m)u_pu_q}{Z_pZ_q-1}=O\!\left(\frac1{p+q}\right).
                                                               \tag{8}
\]
Every remaining nonunit numerator has a proper gcd with \(m\). Thus this conditional law would reveal a factor with probability tending to one. Conditioning the acquired sampler by rejection, however, costs \(\Theta(\sqrt m)\) draws on balanced inputs. The pointwise numerator completion above does not provide a fast draw from this globally conditioned law.

## Exact refreshes on a supplied phase fiber

The following operations hold for any positive binary \(H\), with no assumption \(H\ge b\). Start at a supported state and hold \(y\) and \(t=[axy]_b\) fixed. Put \(g_y=(y,b)\), \(q=b/g_y\). When \(q>1\), set
\[
 k_0=[(t/g_y)(y/g_y)^{-1}]_q;
\]
when \(q=1\), set \(k_0=0\). Compatibility ensures \(g_y\mid t\). On the fixed fiber the Fejér factor is constant and positive.

For unrestricted numerators, a supplied \(x\) admits solutions exactly when \(d=(x,q)\) divides \(k_0\); then there are \(d\) solutions modulo \(q\), each with \(b/q\) lifts. Its conditional law is therefore
\[
 \Pr(x\mid y,t)\ \propto\ x^{-2}(x,q)\mathbf1_{(x,q)\mid k_0},
 \qquad3\nmid x.                                               \tag{9}
\]
Use (4) with \(b=q\) as the envelope. The target mass is at least one from \(x=1\), so expected trials are at most \(\lceil\log_2q\rceil+2\). After accepting, solve
\(a\equiv(k_0/d)(x/d)^{-1}\pmod{q/d}\) and choose uniformly among all its \(b/(q/d)\) lifts; when \(q/d=1\), omit the congruence and draw a uniform numerator modulo \(b\). This is an exact conditional refresh with expected polynomial bit work.

For the law restricted to \(a\in U(b)\), put \(g=(k_0,q)\), \(q_0=q/g\); for \(q=1\), take \(g=q_0=1\). Its entire fiber consists of
\[
 x=gv,\quad (v,3q_0)=1,\qquad
 a\equiv(k_0/g)v^{-1}\pmod{q_0},                               \tag{10}
\]
with the congruence omitted if \(q_0=1\). The map \(U(b)\to U(q_0)\) is onto, so every allowed \(v\) has the same \(\varphi(b)/\varphi(q_0)\) numerator multiplicity. Thus \(v\) has the reciprocal-square law on \((v,3q_0)=1\). Draw \(j\ge0\) with probability \(2^{-j-1}\), choose \(v\) uniformly in \([2^j,2^{j+1})\), and accept when the gcd test passes and a rational coin of probability \(2^{2j}/v^2\) succeeds. Acceptance is at least \(1/2\), using \(v=1\). Then choose a uniform lift of (10), rejecting unless it is a unit modulo \(b\). Its acceptance is
\[
 \frac{q_0\varphi(b)}{b\varphi(q_0)}
 =\prod_{\ell\mid b,\,\ell\nmid q_0}(1-1/\ell)
 \ge\frac{\varphi(b)}b\ge\frac1{1+\log_2b}.
                                                               \tag{11}
\]
The sampler executes gcd tests and modular inversion, not the Euler products or totients displayed in its analysis. The last elementary bound follows by ordering the distinct primes \(\ell_i\ge i+1\). These conditional operations are reversible Gibbs blocks on their respective laws, and they preserve the supplied phase \(t\).

For the balanced test \(m=pq\), \(b=mr\), suppose neither old operand already has a proper gcd with \(m\). In the unit-numerator block, if \((y,m)=1\), the phase fixes \((x,m)\) and the refresh cannot reveal a proper gcd. If \(m\mid y\), both \(g\) and \(q_0\) in (10) are coprime to \(m\). Scaling \(v\) by \(p\), \(q\), or \(m\) preserves its unit filter, so the exact proper-gcd probability is
\[
 p^{-2}+q^{-2}-2m^{-2}=\Theta(m^{-1}).                          \tag{12}
\]
A transition between gcd one and gcd \(m\) can occur without revealing a factor. The all-numerator sampler and the two phase-fiber refreshes are genuine paid operations; none supplies the missing useful conditioning or an all-input \(L[1/4,O(1)]\) factorization algorithm.
