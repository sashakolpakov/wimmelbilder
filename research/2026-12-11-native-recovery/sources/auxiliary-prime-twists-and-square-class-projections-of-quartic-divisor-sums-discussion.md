# Auxiliary primes isolate a square class in quartic divisor sums

Let \(H(M)=\sum_{d\mid M,\,d\equiv M\bmod4}w_d\) for odd positive \(M\). The Gaussian coordinates \(w_d\) use the phase in the [quartic order class-number formula](/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md). Given an oracle for exact \(H\), a randomized algorithm factors any odd \(N>1\) completely using \(O(2^{\omega(N)}\operatorname{poly}(\log N))\) expected oracle calls and that many expected bit operations outside the oracle. Every oracle argument has \(O(\log N)\) bits. Here \(\omega(N)\) counts distinct primes, with no restriction on their multiplicities. Every accepted split is verified.

The proof uses the local Euler law from the [two-prime divisor-coordinate calculation](/tmp/rumor-power-input-divisor-coordinates-and-two-prime-recovery-discussion.md) and the [maximal-order principality and sign receiver](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md). The two-prime calculation uses at most eleven powers of the original input on its stated domain. Here auxiliary primes keep the argument bit lengths uniform as the number of distinct input primes grows.

## A twist with a bounded number of evaluations

Fix \(M\). For squarefree odd \(n\), write \(\nu\) for the dyadic quartic character selected by \(n\bmod4\), with \(\nu^2=\chi_8\). The local formula is
\[
w_{nf^2}=\chi_8(f)f\,w_n\prod_{p\mid f,\,p\nmid n}
       (1-\nu(p)(p/n)/p).
\]
The symbol with bottom entry 1 equals 1. For \(d\mid M\), let \(n_d\) be its squarefree kernel, so \(d/n_d\) is a square. For any prime \(t\equiv1\bmod16\), \(t\nmid M\), the formula gives \(w_{dt^2}=(t-(t/d))w_d\). Subtracting \(H(Mt)\) from \(H(Mt^2)\) cancels the divisors of \(t\)-valuation zero and one, because the residue class modulo four of the argument stays fixed. Hence
\[
  (\Delta_t H)(M)=tH(M)+H(Mt)-H(Mt^2)
      =\sum_{d\mid M,\,d\equiv M\bmod4}(t/d)w_d .
\]
For two distinct eligible primes \(t,u\), applying \(\Delta_u\) to the first identity gives the same sum with weight \((tu/d)\). Indeed the divisors of \(u\)-valuation zero and one cancel in the difference as before, and \((t/(du^2))=(t/d)\) for the remaining term. The answer uses at most nine \(H\) values.

For any supplied unit \(c\bmod M\) one can therefore compute
\[
  F_M(c)=\sum_{d\mid M,\,d\equiv M\bmod4}(c/d)w_d .
\]
Use reduced progressions modulo \(16M\), all equal to one modulo 16. In each trial choose fairly between testing one uniform slot congruent to \(c\bmod M\) and drawing a fresh uniform unit \(b\bmod M\) to test two independent slots congruent to \(b,cb^{-1}\bmod M\). The single slot and the first paired slot use \((X,2X]\). The second paired slot uses \((3X,6X]\) to enforce distinctness. Here \(X=\lceil(16M)^C\rceil\), for a sufficiently large effective absolute constant \(C\). Stop upon obtaining the required prime or pair.

The [dyadic progression count and prime-pair argument](/tmp/rational-artin-symbols-from-prime-pairs-and-cyclotomic-jacobi-products-discussion.md) gives prime probability \(\gg1/\log X\) per slot in every favorable class. If the exceptional character restricts nontrivially to units congruent to one modulo 16, either the direct progression is favorable or both paired progressions are favorable with probability one half. A character trivial on that subgroup factors through modulus 16, so its primitive real zero, if any, has a fixed positive gap from one. For this finite fixed set the usual main term dominates at both intervals on increasing \(C\). This also holds in the absence of an exceptional zero. Each trial uses only gcds, modular arithmetic, uniform slots and primality tests. The expected cost per representative is polynomial in \(\log(2M)\). Each argument, including \(Mt^2u^2\), has \(O(\log(2M))\) bits. [Thorner and Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5)

## Extracting the coefficient for the input square class

Draw \(s\) independent uniform units \(z_i\bmod M\). Enumerate their \(2^s\) subset products \(c_U\bmod M\), including repetitions. Compute
\[
   C_s=2^{-s}\sum_{U\subseteq [s]}(c_U/M) F_M(c_U).
\]
The Jacobi symbol and these residues are computable without factoring \(M\). For each subset, obtain fresh one- or two-prime representatives of the single residue \(c_U\), which avoids using a growing product in any oracle argument.

Each character \(\chi_d(c)=(c/d)\) occurs with multiplier \(2^{-s}\prod_i(1+\chi_d(z_i)\chi_M(z_i))\). Its contribution is exactly retained or exactly deleted. On the units modulo \(M\), equality of two such characters is equivalent to equality of the two squarefree kernels, by CRT and the nontrivial quadratic character on each odd prime. With \(n=n_M\), every character other than \(\chi_n\) has probability \(2^{-s}\) of agreeing on all \(s\) tests. By a union bound, except with probability at most \((2^{\omega(M)}-1)2^{-s}\),
\[
  C_s=C=\sum_{d\mid M,\,n_d=n}w_d .
\]
All the displayed divisors automatically have the required residue modulo four.

Write \(M=n f^2\) for the proof. Then \(d=n v^2\), with \(v\mid f\). The Euler law makes \(C/w_n\) a product of Gaussian integers. For \(p^{2j+1}\Vert M\) the local factor is \(\sum_{a=0}^j A^a\), where \(A=\chi_8(p)p\). For \(p^{2j}\Vert M\), \(j\ge1\), it is
\[
 \frac{(A-z)A^j+z-1}{A-1}
 = A^j+(1-z)\sum_{a=0}^{j-1}A^a,\qquad z=\overline{\nu(p)}(p/n).
\]
The first factor is nonzero since \(|A|\ge3\), and the second is nonzero since \(|(A-z)A^j|\ge(p-1)p^j>2\ge|z-1|\). As \(w_n\ne0\) and \(|w_n|^2=2h(D_n)\), the integer \(|C|^2\) is a positive multiple of \(2h(D_n)\). Here \(D_n\) is the maximal order of the cyclic quartic field \(\mathbb Q(\sqrt2,\sqrt{-n(2-\sqrt2)})\), which is the same field as for \(M\). This multiple requires neither the squarefree kernel nor a base-field discriminant factorization as input.

## Factoring and the expected cost

Run deterministic primality and perfect-power tests first. On composite remaining input \(M\), at each stage \(s=0,1,\ldots\), draw fresh projections. Skip zero coordinates. For a nonzero \(C_s\), use the odd part of \(|C_s|^2\) in the fixed-degree maximal-order receiver on the original written order for \(M\). An exact projection kills its entire maximal odd image. The receiver uses bounded ideal arithmetic and the maximal polarized principal-ideal test. On a strict maximal match it recovers \(1<c\) with \(c^2\mid M\). Ordinary matches give the written-order sign calculation. The receiver has success bounded below by an absolute constant within a polynomial bit budget when the maximal odd image is trivial. This follows by truncating its expected polynomial cost in that case. Give each trial that budget, accepting only a verified proper factor. An aliased projection can also succeed and creates no correctness risk. The bound \(|w_d|\ll\sqrt d\log(2d)\) bounds the bit length of every \(C_s\) polynomially in \(\log M\), even if it contains several square classes.

Once \(s\ge\omega(M)+3\), an exact projection has probability at least \(7/8\). A fixed sufficiently large constant number of independent capped trials per stage brings the failure probability below \(1/4\). Stage \(s\) costs \(O(2^s\operatorname{poly}(s,\log M))\) in expected bit operations and queries. The geometric tail therefore gives \(O(2^{\omega(M)}\operatorname{poly}(\log M))\) expected cost for one proper split, with no knowledge of \(\omega(M)\). Apply the same process recursively and verify all primes and their product. The recursion visits \(O(\log N)\) nodes, each dividing \(N\). For \(\omega(N)=O((\log N)^{1/4}(\log\log N)^{3/4})\), the query count and argument sizes preserve a hypothetical uniform quarter-exponent cost for \(H\). Evaluation of that divisor sum remains a separate arithmetic problem.
