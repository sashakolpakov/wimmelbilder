# A large prime divisor of the gap and a two-list factor-sum search

Give each pair of primes \(X\le p<q<2X\) equal weight, with \(X=2^t\), and put \(N=pq\), \(n=\lceil\log_2(2N)\rceil\). The algorithm obtains \(t=\lfloor(\log_2 N)/2\rfloor\) from the bit length of \(N\). Let \(\log\) denote the natural logarithm. For any fixed rational \(0<\lambda<1\), define
\[
 m=\left\lceil(t\lceil\log_2(2t)\rceil^3)^{1/4}\right\rceil,\quad
 S=2^m,\quad A=2^{\lfloor\lambda m/\lceil\log_2(2m)\rceil\rfloor},
 \qquad P=2^{\lfloor t/2\rfloor}/(SA).
\]
For large \(t\), \(P\) is an integer power of two. In particular \(P\asymp\sqrt X/(SA)=X^{1/2-o(1)}\). With \(\sigma=\log S\), we have \(\log A=(\lambda\log 2+o(1))\sigma/\log\sigma\).

**Claim.** On every input for which \(q-p\) has a prime divisor \(\ell\equiv3\bmod4\) in \([P,2P)\), a trial of at most \(S\,\mathrm{poly}(n)\) bit work succeeds with probability \(\gg1/P\). For an absolute \(c>0\), the fraction of the dyadic population satisfying this condition and \(q-p\ge cX\) is \(\Theta(1/\log X)\). The probability gain over \(S\) independent uniform factor-block guesses of width comparable to \(\sqrt X\) is \(\gg A\) on each qualifying input. The prime-square congruence and group labels come from the earlier trace searches. Here the shell size makes exhaustive enumeration of the two CRT lists affordable. [Earlier prime-square congruence](early-critical-prime-routes-for-the-factor-sum.md) · [Group labels at the last join](group-labels-at-the-final-factor-sum-join.md) · [Hittmeir’s hyperbolic sieve](https://arxiv.org/html/2205.10074v2#S3)

## The trial and its list sizes

Draw one integer uniformly from \([P,2P)\) using \(\log_2P\) random bits. End the trial unless it is a prime \(\ell\equiv3\bmod4\) and \(N\) is a nonzero square modulo \(\ell\). These tests cost polynomial bit work. Compute \(u=N^{(\ell+1)/4}\bmod\ell\) and lift it to a square root of \(N\bmod D\), where \(D=\ell^2\), by inverting \(2u\bmod\ell\). Choose either of the residues \(\pm2u\bmod D\) with equal probability, using the lifted \(u\). If \(\ell\mid q-p\), exactly one choice contains \(s_*=p+q\), since \(s_*^2-4N=(q-p)^2\) and an odd prime square has precisely two square roots of a unit square.

Represent the chosen progression in \([1,4X]\) by \(s=\rho+Dv\), \(0\le v<L'\), with \(\rho\) its first positive member. Uniformly throughout the shell, \(L'=4X/D+O(1)\asymp S^2A^2\). Let \(M\) be the least initial odd primorial at least \(L'\). For every prime \(r\mid M\), enumerate those \(v\bmod r\) for which \(\rho+Dv\) lies in \(\{x+N/x:x\in\mathbb F_r^\times\}\). The sieve primes have size \(O(\log L')\), below \(\ell,p,q\) for large \(X\), so the affine map is invertible. The involution \(x\mapsto N/x\) has \(1+(\frac Nr)\) fixed points and its orbits are precisely the fibers. Thus the list size is \(h_r=(r+(\frac Nr))/2\), independently of \(\rho\).

Write \(h_M=\prod_{r\mid M}h_r\). The prime number theorem at the primorial endpoint gives \(\log M=\log L'+O(\log\log L')\) and \(\omega(M)=(1+o(1))\log L'/\log\log L'\). Since \(\log(h_r/r)=-\log2+O(1/r)\), summing and using \(\log L'=2\sigma+2\log A+O(1)\) gives, uniformly in \(N,\ell,\rho\),
\[
 \log h_M
 =2\sigma-\bigl(2(1-\lambda)\log2+o(1)\bigr)\sigma/\log\sigma .
\]
Split the primes into two sets by assigning each \(h_r\) to the smaller running product. The ratio of the two final products is at most \(\max h_r\). Each set therefore has at most \(\sqrt{h_M\max h_r}\le S\) CRT tuples for sufficiently large \(X\). Enumerate each set completely, extending its tuples by zeros at the other set of primes and taking their CRT representatives in \([0,M)\). Each representative costs \(\mathrm{poly}(n)\) bit work.

## Finding the matching trace with a fixed cap

Choose two independent random bases modulo \(N\) by making one \(\lceil\log_2 N\rceil\)-bit proposal per base. Discard the trial on zero or overflow, check the gcd, and return a proper factor if found. With probability bounded below both proposals are valid units, independently uniform given this event. For a left representative \(x\) and right representative \(y\), the lift is \(v=x+y-jM\) with \(j=0,1\). Sort the right representatives by the pair of labels \(a^{Dy}\bmod N\), one per base \(a\), and then by \(y\). For each \(x,j\) request the two labels \(a^{N+1-\rho-Dx+jDM}\) and use binary searches for \(0\le x+y-jM<L'\) within the matching bucket. Unit inversion handles negative exponents. Test at most five reported pairs in total by the discriminant \(s^2-4N\) and exact division. Each \(s\) has at most one reported representation, by the distinct CRT tuples and \(L'\le M\).

Given units, their projections to \(\mathbb F_q^\times\) jointly generate that cyclic group with probability \(\prod_{r\mid q-1,\ r\ {\rm prime}}(1-r^{-2})\ge1-\sum_{j\ge2}j^{-2}>1/4\). On this event every reported \(s\) equals \(N+1\bmod(q-1)\). There are at most five such integers in \([1,4X]\) because \(q-1\ge X\). On the correct choice of \(\ell,\rho\), the true trace belongs to both CRT halves and satisfies both label tests by \(N+1-s_*=(p-1)(q-1)\). This proves the fixed-input lower bound, including the \(1/P\) proposal probability. Enumeration, sorting, range queries, the cap of five tests and all random proposals fit the stated worst-case trial budget. Independent restarts on qualifying inputs give expected work \(O(PS\,\mathrm{poly}(n))=O(\sqrt X\,\mathrm{poly}(n)/A)\).

## How many genuine pairs qualify?

Let \(K\asymp X/\log X\) count the primes in the dyad, let \(Z\) count the eligible divisors of \(q-p\), and set \(\mu=\sum_{\ell}1/(\ell-1)\) over the shell primes \(3\bmod4\). The prime number theorem modulo four and partial summation give \(\mu\sim(\log2)/(2\log P)\). For each \(\ell\), Cauchy–Schwarz applied to the \(K\) primes in its \(\ell-1\) unit classes gives
\[
 \Pr(\ell\mid q-p)\ \ge\ \frac{K/(\ell-1)-1}{K-1}
 \ \ge\ (1-o(1))/(\ell-1).
\]
Here \(\ell=o(K)\) uniformly. In the other direction, for each \(p\) the short-interval Brun–Titchmarsh bound gives \(O(cX/((\ell-1)\log(cX/\ell)))\) possible \(q\in(p,p+cX]\). For every fixed \(0<c\le1\), \(\log(cX/\ell)\sim(\log X)/2\) uniformly, so dividing the count over \(p\) by \(\binom K2\) yields \(\mathbb E[Z\,\mathbf1_{q-p<cX}]\le Cc\mu\) for an absolute \(C\) once \(X\) is sufficiently large in terms of \(c\). With \(c=1\) this also gives \(\mathbb E Z=O(\mu)\). Choose fixed \(Cc<1/4\); then \(\mathbb E[Z\,\mathbf1_{q-p\ge cX}]\ge\mu/2\). Finally \(Z\le2\) since \(P^3>X>q-p\). The desired probability lies between \(\mu/4\) and \(O(\mu)\). [Montgomery–Vaughan, Brun–Titchmarsh inequality, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

For the stated benchmark, partition \([X,2X)\) into intervals of length \(\lfloor\sqrt X/32\rfloor\), clipping the last. Draw a uniform interval and count success only upon recovering a divisor inside it. The monic linear small-root test checks a supplied interval in \(\mathrm{poly}(n)\) bit work. Either one or two of the \(\Theta(\sqrt X)\) intervals contain a factor, so \(S=o(\sqrt X)\) independent guesses succeed with probability \(\Theta(S/\sqrt X)\). The shell trial gives \(\gg SA/\sqrt X\) on the indicated inputs. Its repeated-trial bound there is still \(X^{1/2+o(1)}\). Both the comparison and the population statement concern the specified balanced dyad. [Coarse factor verification](correlation-in-coarse-factor-addresses.md) · [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)
