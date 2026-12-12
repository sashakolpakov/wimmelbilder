# Local reciprocal signs on actual balanced prime products

Alexander Kolpakov — Thanksgiving 2026

The anonymous reciprocal-pair sampler replaces one hidden zero by a fair sign. We determine exactly when public information can improve its average total variation error. This gives a limitation for arbitrary computations on a fixed collection of residue rings, with an effective error on actual balanced semiprimes. A separate cubic point count supplies a real, computable correction to the orientation law. Its average improvement need not help a particular input.

## The local law and its exact deficiency

Let \(n=pq\), let \(\ell\equiv3\pmod4\) be prime with \(\ell\nmid n\), and put \(\epsilon=-\chi_\ell(n)\), \(d=\epsilon n\), \(s=p+\epsilon q\) in \(\mathbb F_\ell\). The attainable reciprocal coordinates form
\[
 \mathcal C_d=\{c:\chi_\ell(c^2-4d)=1\},\qquad
 m=|\mathcal C_d|=(\ell-1)/2,\qquad w=1/m.
\]
The native ternary record chooses \(c\) uniformly from \(\mathcal C_d\), returns zero at \(c=-s\), and otherwise returns an independent fair sign. Denote this law by \(P_s\). The public fair-fill law \(P_0\) returns a fair sign at every coordinate and has \(\operatorname{TV}(P_s,P_0)=w\) for every native trace. The subscript zero here names the public law, not a candidate trace. These facts follow from the two preimages \(a,d/a\) of \(c=a+d/a\), whose quadratic characters are opposite. [Exact reciprocal quotient law](https://github.com/sashakolpakov/wimmelbilder/blob/5233d2614b29621935fd75ae361446ff3172eb2f/research/2026-12-12-180404-992156Z-hourly-c090a7bd3b76/a-reciprocal-quotient-for-an-anonymous-shifted-character.md).

Suppose the native exceptional coordinate has an arbitrary prior \(\pi\) on \(\mathcal C_d\). Among **all** output probability laws \(Q\), including laws changing the coordinate marginal, the exact optimum is
\[
 \inf_Q\mathbb E_{s\sim\pi}\operatorname{TV}(P_s,Q)
 =w\min\{1,2(1-\|\pi\|_\infty)\}.                 \tag{1}
\]
Here the harmless relabeling \(s\mapsto-s\) leaves the maximum atom unchanged. To prove (1), minimize the expected absolute error separately at each output cell. At a zero cell its native mass is either \(w\) or zero; at either sign cell it is either zero or \(w/2\). If every prior atom is at most one half, the corresponding coordinatewise medians are exactly the fair-fill masses, which already sum to one. If one atom exceeds one half, the medians instead form the native law concentrated on that exceptional coordinate. Its expected distance is \(2w(1-\|\pi\|_\infty)\). These feasible coordinatewise minima prove the claim, including ties.

Thus injecting unlocated zeros is not an improvement whenever the posterior trace has no majority atom. Under a uniform trace prior and \(\ell\ge7\), fair-fill is the unique minimizer. The exceptional arm \(\ell=3\) has one attainable coordinate and its zero is public; it is excluded below.

## A bound for actual balanced semiprimes

Let \(P\) tend to infinity. Choose independently a uniform prime \(p\in[P,3P/2)\) and a uniform prime \(q\in[3P/2,2P)\), so \(p<q<2p\). Fix a positive integer \(M\) **before** this draw. The supplier may use the entire public residue \(D=n\bmod M\), arbitrary computations and randomness based on it, and the known interval parameters. It has no other input-dependent information. Its arm can be any prime \(\ell\ge7\), \(\ell\equiv3\pmod4\), dividing \(M\). Even the arm probabilities \(\lambda_\ell(D)\) may depend on \(D\). Write
\[
 w(D)=\sum_\ell\lambda_\ell(D)\frac{2}{\ell-1}.
\]
There are effective absolute constants \(c_0,c_1>0\) such that, if \(M\le\exp(c_0\sqrt{\log P})\), every such proposed record law \(Q_D\) satisfies
\[
 \mathbb E_{p,q}\operatorname{TV}(P_{pq},Q_D)
 \ \ge\ \mathbb E_{p,q}w(D)
             -O\!\left(e^{-c_1\sqrt{\log P}}\right).       \tag{2}
\]
The native law \(P_{pq}\) uses the stated arm probabilities followed by its genuine ternary record. No preservation of the arm or coordinate marginals is required of \(Q_D\). Fair-fill attains exactly \(\mathbb E w(D)\). This is an average over actual prime products, not a worst-input lower bound or a statement about arbitrary computations on the full binary integer \(n\).

We retain the exceptional-character term in the prime number theorem. Its effective uniform form for moduli at most \(\exp(c\sqrt{\log P})\) gives, after partial summation on each of the two fixed-relative intervals, residue probability laws within total variation
\[
 O\!\left(\varphi(M)\log P\,e^{-c\sqrt{\log P}}\right)
\]
of
\[
 \nu_i(a)=\frac{1-\theta_i\chi(a)}{\varphi(M)}
 \quad(a\in(\mathbb Z/M\mathbb Z)^\times),\qquad 0\le\theta_i<1.       \tag{3}
\]
If no exceptional real character occurs, take \(\theta_i=0\). Otherwise the same real nonprincipal character \(\chi\) occurs in both intervals; \(\theta_i\) is the ratio of the integrals of \(t^{\beta-1}/\log t\) and \(1/\log t\) on that interval. In particular (3) is a genuine probability law, even for a zero \(\beta\) close to one. Prime powers in the von Mangoldt sum are absorbed by the error. Taking \(c_0\) sufficiently small makes the displayed total error exponentially small in \(\sqrt{\log P}\). [Classical uniform prime-AP theorem with the exceptional term, Tao, Exercise 55 and Landau–Page](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/).

In the product model (3), condition on \(ab=D\bmod M\). The unnormalized weight of \(a\) is
\[
 (1-\theta_1\chi(a))(1-\theta_2\chi(D/a))
 =1+\theta_1\theta_2\chi(D)
       -(\theta_1+\theta_2\chi(D))\chi(a).               \tag{4}
\]
For an arm \(\ell\mid M\), summing over the fibers of reduction to \(\mathbb F_\ell^\times\) kills the last term unless \(\chi\) factors through that reduction. This uses character orthogonality on the kernel and covers characters with any other conductor component. If it does factor, it must be the local Legendre character: the unit kernel above an odd prime has odd order, and the prime field has a unique nonprincipal real character. The two preimages of \(a+\epsilon D/a=s\) then cancel the remaining term because their product \(\epsilon D\) is a nonsquare. Thus the local trace is exactly uniform on \(\mathcal C_d\), conditional on every positive-probability \(D\), in either case. Prime-power factors of \(M\) cause no exception.

Apply (1) conditionally on \(D\), cell by cell across the selected arms, to get the ideal-model optimum \(w(D)\). Finally transfer the bounded loss to the actual independent prime laws. We do this **before** conditioning on \(D\): rare product classes need not have small conditional error. The transfer changes the expected loss and \(\mathbb E w(D)\) by at most the total residue error each, proving (2).

For example, (2) allows a growing collection of public residue-ring computations whose combined modulus has logarithm \(O(\sqrt{\log P})\). It does not cover an input-dependent choice of \(M\) carrying extra information, a prescribed rare product class with no probability invoice, or the full collection of residues once their product reveals \(n\). Native primality, balance and the consequent absence of small factors are already present in the experiment; they have not been replaced by uniform composite operands.

## A computable orientation correction

Now retain \(b=\chi_\ell(a)\) and fair-fill the sign at the native zero. Given \(c\), \(b\) is fair, and the conditional mean of \(bY\) is \(\chi_\ell(c+s)\). Under the uniform trace prior just proved, its posterior mean is the public number
\[
 m_d(c)=\frac1{\ell-1}\sum_{x\in\mathbb F_\ell}
           \chi_\ell\big((x^2-4d)(x+c)\big).             \tag{5}
\]
Indeed the indicator weight of the attainable traces is \((1+\chi_\ell(x^2-4d))/(\ell-1)\), and the linear character sum vanishes. The cubic has three distinct roots because \(d\) is a nonzero nonsquare. Therefore
\[
 m_d(c)=\frac{\#E_{d,c}(\mathbb F_\ell)-\ell-1}{\ell-1},\qquad
 |m_d(c)|\le\frac{2\sqrt\ell}{\ell-1},
 \quad E_{d,c}:y^2=(x^2-4d)(x+c).
\]
This is an actual factor-free field computation: Schoof's algorithm gives its exact value in polynomial time in \(\log\ell\), from \(d,c,\ell\). A direct character sum is an alternative when the numerical arm is small. [Schoof's point-counting algorithm](https://cr.yp.to/bib/1985/schoof.pdf).

Among repairs preserving the already available uniform \(c\) and fair \(b\), the exact best rule at \(c\) is to make \(bY\) equal to \(+1\) if \(m_d(c)>w\), to \(-1\) if \(m_d(c)<-w\), and fair otherwise. Its improvement in expected TV over independent fair \(b,Y\) is
\[
                  \frac{(|m_d(c)|-w)_+}{2}.             \tag{6}
\]
For proof, the unknown native conditional mean takes values \(-1,0,1\), with probability \(w\) of zero and mean \(m_d(c)\). The conditional TV loss for a proposed product mean \(z\in[-1,1]\) is half the expected absolute difference. Its median is precisely the stated rule. This positive correction is at most \(O(\ell^{-1/2})\), and describes average loss, not a supplied native orientation.

The distinction is visible on an actual balanced input. Take \(n=1009\cdot1013=1022117\), \(\ell=11\). Then \(\epsilon=1,d=8,s=9\) and \(\mathcal C_d=\{0,2,5,6,9\}\). Formula (5) gives \(m_d(2)=-2/5\), \(m_d(9)=2/5\), and zero elsewhere. The public rule therefore fixes the product at those two coordinates. Its TV error for this native input is \(3/5\), whereas independent fair orientations have error \(2/5\). Under the uniform trace prior the same rule improves average error by \(1/25\). A computable posterior correction and a correct orientation on every input are different requirements.

## Exact controls and scope

The registered standard-library checker verifies 781 cubic means by literal affine point counts plus the point at infinity, 2,928 conditional trace identities including prime powers and cross-prime real characters, and twelve nonuniform-prior median identities by independent coordinatewise absolute-error minimization. The protocol explicitly discloses the preceding exploratory calculations.

The held-out census contains 190,071 actual balanced prime pairs with \(p\in[8192,12288)\), \(q\in[12288,16384)\). Given the complete product residue modulo 231, the largest posterior trace atoms at arms 7 and 11 are respectively \(587/1576\) and \(183/781\); modulo 385 they are \(283/752\) and \(96/395\). Every atom is below one half, so the exact optimum average zero-law improvement is zero in all four cases. The disclosed earlier 53,799-pair census and the adverse orientation example replay exactly. These finite controls do not prove the analytic prime-distribution estimate, implement Schoof's algorithm, or establish a computational lower bound for full-input factoring.
