# Binary tensor powers of shifted quadratic characters

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be an odd composite, \(p\) its least prime divisor, and \(a_1,\ldots,a_K\) public integer shifts with pairwise unit differences modulo \(n\). For one hidden uniform \(X\in\mathbb F_p\) put \(Z_i=\chi_p(X-a_i)\), replacing a zero by an independent fair sign once per coordinate. Every occurrence of that coordinate uses the same filled sign. Given fixed twists \(\epsilon_i\in\{-1,1\}\), set
\[
 H_\epsilon(Z)=K^{-1}\sum_{i=1}^K\epsilon_iZ_i.
\]
For a binary nonnegative integer \(d\), one can sample a sign with mean \(\mathbb E H_\epsilon(Z)^d\) in expected \(\operatorname{poly}(K,\log n,\log(2+d))\) bit operations. More generally, for \(b\) written twists and exponents, one can sample the joint law of \(b\) signs that, conditional on the **same** \(Z\), are independent with the corresponding conditional means \(H_{\epsilon_j}(Z)^{d_j}\). The expected bit cost is \(2^{O(b)}\operatorname{poly}(K,\log n,\max_j\log(2+d_j))\). A zeroth power gives the constant \(+1\). The result returns signs; it does not require the physical integer address or evaluate its numerical power.

The arithmetic primitive takes a written binary row matrix and returns its parities of \(Z\) jointly at the shared hidden address. For rank \(r\) its expected bit cost is \(2^{O(r)}\operatorname{poly}(K,\log n)\) after reducing the shifts. Its proof uses Walsh inversion, a least-prime search on rare branches and hyperelliptic point counts. A proper gcd between distinct shift residues already supplies a divisor; the stated law assumes the unit-separation condition. [Exact quadratic-character observations at the least prime divisor, §Adaptive observations and parity queries](https://github.com/sashakolpakov/wimmelbilder/blob/97e0d20f151089f7c52767c0c8852fb162382791/research/2026-12-12-190536-558699Z-hourly-e51adf20e32e/exact-character-observations-at-the-least-prime-divisor.md).

## The parity mask of a binary power

In the ordinary expansion of \(H_\epsilon^d\), draw \(d\) independent uniform indices from \([K]\). Let \(S\) be the set of indices occurring an odd number of times. Conditional on \(Z\), the expectation of \(\prod_{i\in S}\epsilon_iZ_i\) is exactly \(H_\epsilon(Z)^d\). To draw several signs, draw the masks independently, give their rows together to the native parity sampler, and apply the known twists. This reproduces conditional independence and the shared-address joint law after marginalization. It suffices to generate a mask without materializing all the indices.

For each step choose two independent uniform endpoints \(i,j\) in \([K]\), then choose one endpoint by a fair coin. This has exactly the original one-step law. Given the endpoint pairs through time \(u\), the mask in \(\mathbb F_2^K\) is uniform on
\[
  \sum_{l=1}^u e_{i_l}
   +\operatorname{span}\{e_{i_l}+e_{j_l}:1\le l\le u\}.
\]
Indeed the random vector is an affine map of independent fair bits, and every fiber of its linear part has equal size. When the undirected graph of pairs first connects, its edge vectors span the even subspace: a path gives the sum of the two endpoint basis vectors. Connectivity depends only on the pairs, so the conditional mask is uniform on the parity class of \(u\), even at this stopping time. Adding any independent future steps moves that uniform law to the parity class of \(d\). Stop immediately and return a fresh uniform vector in that final parity class. If the \(d\) steps end first, return the actual mask of the chosen endpoints. This connectivity construction was contributed in the independent release review.

When the graph has \(c>1\) components, the probability of a merger is at least \((c-1)(2K-c)/K^2\ge(c-1)/K\). The bound follows by maximizing the sum of squared component sizes, attained at \(K-c+1,1,\ldots,1\). The expected number of pairs used is at most \(\min(d,K\sum_{j=1}^{K-1}1/j)\). A component data structure or ordinary component relabeling suffices. For \(K=1\) the mask is fixed by parity. For \(K=2\) it is uniform on the prescribed parity class at every \(d\ge1\), since already the first step is uniform on the odd class. A uniform parity class is sampled by \(K-1\) fair bits and one parity check. The binary degree is used only for its written size, its parity, and an iteration limit.

## A pointwise mixing bound with exact repair

There is a second algorithm using only the number of occupied odd positions. Write \(\mu_d\) for the mask law and \(\nu_d\) for uniform measure on the parity class of \(d\). For \(K\ge2\) the Walsh mode of subset size \(j\) has eigenvalue \(1-2j/K\) under one uniform flip. The constant and full-set modes give the parity-class distribution. At every mask of the correct parity, inversion gives
\[
 \left|\frac{\mu_d(S)}{\nu_d(S)}-1\right|
 \le \tfrac12\sum_{j=1}^{K-1}{K\choose j}|1-2j/K|^d
 \le (1+e^{-2d/K})^K-1, \qquad d\ge1.                 \tag{1}
\]
The last bound pairs \(j\) and \(K-j\), and uses \(1-2j/K\le e^{-2j/K}\) for \(j\le K/2\). Half the bound controls total variation. For \(K=2\) the left-hand side is zero. For \(d>10K^2\) the right-hand side is at most \(\gamma=2^{-\lfloor d/(2K)\rfloor}\): it is at most \(2K e^{-2d/K}\) in that range.

Use direct flips for smaller degrees. Otherwise return a \(\nu_d\) mask except on a ticket of probability \(\gamma\). With \(b_0=\lfloor d/(2K)\rfloor\) written in binary, read fair bits until the first one or \(b_0\) zeros; only the latter opens the ticket. This comparison costs fewer than two flips in expectation and needs no denominator of bit length \(b_0\) on the ordinary branch.

On the exceptional branch compute the numbers \(N_{u,j}\) of length-\(u\) words with mask weight \(j\), starting with \(N_{0,0}=1\) and using zero for out-of-range terms:
\[
 N_{u+1,j}=(K-j+1)N_{u,j-1}+(j+1)N_{u,j+1}.
\]
Draw the final weight from the residual \((\mu_d-(1-\gamma)\nu_d)/\gamma\), using \(N_{d,j}/K^d\) and \({K\choose j}/2^{K-1}\) on the proper parity class. It is nonnegative by (1). Conditional on the weight, draw a uniform subset of that size. Exchangeability proves exactness on every mask. The work of the exceptional branch is polynomial in the **numerical** \(d,K\), including exact integers of \(O(d\log(2K))\) bits. Multiplication by \(\gamma\) makes its expected contribution polynomial in \(K\) and the written bit length of \(d\), since \(d^c2^{-d/(2K)}=O_c(K^c)\) for every fixed \(c\).

## What the power can distinguish

Let \(W\) have \(K\) independent fair coordinates. Combining repeated indices gives a Walsh expansion of \(H_\epsilon^d\) whose coefficient absolute sum is at most one: each sampled word contributes its signed probability to one parity. Every nonempty parity on \(Z\) has absolute expectation at most \((K-1)/\sqrt p\) by the squarefree polynomial character-sum bound; the fair fills contribute mean zero where a used factor vanishes. Thus
\[
     |\mathbb E H_\epsilon(Z)^d-\mathbb E H_\epsilon(W)^d|
               \le (K-1)/\sqrt p                                      \tag{2}
\]
for every binary \(d\), including arbitrarily large powers. For the joint report, the same argument applies to each nonempty product of conditional means, since products preserve the coefficient absolute-sum bound. Walsh inversion and Cauchy–Schwarz bound its total variation distance from the corresponding shared-fair-bank law by \(\tfrac12\sqrt{2^b-1}(K-1)/\sqrt p\). That comparison law retains dependencies between outputs induced by the same fair sign bank. On balanced semiprimes with \(K\le\exp(O(Q))\), \(b=O(Q)\), \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), even \(\exp(O(Q))\) fresh banks have vanishing total discrepancy by sequential coupling.

Even powers concentrate on the two all-aligned words as \(d\) increases: every other word has \(|H_\epsilon|\le1-2/K\) for \(K\ge2\). On a fair bank those two words have mass \(2^{1-K}\). The exact supplied observation is a sign with the stated mean, including on the off-shell words. It does not produce a bank conditioned to lie on either word. For independent hidden addresses in the \(d\) factors the corresponding mean is the product of the separate first moments. These are different experiments.

## Finite checks and reference executable

The word census enumerated 26,219 ordered index words and compared 434 individual mask counts. Six threshold cases checked 112 stationary-subtraction mask probabilities, including both parities. An independent endpoint-pair recurrence checked 70 mask probabilities, and 128 seeded mask draws at a 1,025-bit degree reached connectivity within 61 pairs. On four small prime fields the literal filled-character distribution agreed with all 24 tested power means and 16 joint sign probabilities.

The standalone reference also accepts an odd composite, shifts, and binary-degree probes directly. It uses trial division on opened search gates and direct field enumeration for their residual masses. Eight parity configurations on two semiprimes matched independent field grading over all 72 gate tickets. Of 72 end-to-end two-report calls, eight used a 92-bit composite and a 1,025-bit exponent. All eight large-input calls resolved on the public reference branch, with the largest trial bound 16,383. The asymptotic invoice above uses the cited fast least-divisor search and curve point counts.
