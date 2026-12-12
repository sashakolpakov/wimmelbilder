# Sampling a shared-bit target word in a quadratic posterior

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge3\) be odd, \(g\) a supplied unit, \(L=\lceil\log_2(2n)\rceil\), and \(h\ge1\) the number of rows to return. One Haar unit \(U\bmod n\) is the parent of independent uniform monic quadratics \(f_i(T)=T^2+A_iT+B_i\). At each of \(U,U^2\), and independently at every \(p^a\parallel n\), mask a unit evaluation by multiplying it by a fresh Haar unit square. Replace a nonunit by a fresh Haar unit. In row \(i\), prescribe the masked values \(1,g^{b_i}\), where the \(b_i\) are independent fair bits in the joint prior. One numerical bit determines the target at **all** native primes of its row. Condition the full joint experiment on the prescribed equalities, with a single normalization. We sample \(U\), the posterior bit word and every polynomial coefficient exactly, including at repeated prime powers, without a supplied factor list.

Write \(\mathcal L_x[\alpha,c]=\exp(c(\log x)^\alpha(\log\log x)^{1-\alpha})\) for \(x\ge3\). The expected bit cost is
\[
 \operatorname{poly}(h,L)\mathcal L_{\min(n,32L2^h)}[2/3,O(1)].                 \tag{1}
\]
In particular, \(h=O(L^{3/8}(\log L)^{5/8})\) costs \(\exp(O(L^{1/4}(\log L)^{3/4}))\). Output length is included. The implementation of (1) can take a long prime-search branch with small probability. This is an expected-time result. Replacing the second target with an independent uniform numerical unit gives a different, polynomial-time law at every count. [The independent-unit model](https://github.com/sashakolpakov/wimmelbilder/blob/a9f5258ceaac65a6caf58e6c9d24ce94ffbfece4/research/2026-12-12-110013-354292Z-hourly-84bd3c0dce47/an-all-input-first-harmonic-normalizer-and-its-exact-tilted-sampler.md)

## The count is sufficient

Put \(u_p=2-1/p\), and write \(j=\sum_i b_i\). A field parent is called coincident when \(U=1\bmod p\). With respect to two Haar target readings, the mean likelihood for a row at distinct field sites is one, because the two field evaluations are independent uniform. At coincident sites a common field value \(z\) has the two likelihood factors \(1+\chi_p(z)\) and \(1+\chi_p(z)\chi_p(g)^{b_i}\), with \(\chi_p(0)=0\). Their product averages to \(u_p\) for matching signs and \(1/p\) otherwise. This uses only the reductions modulo \(p\), since every principal unit at an odd prime is a square. Given the word, the coincident likelihood, the weight relative to the all-zero word, and the posterior collision probability are respectively
\[
 c_p(j)=
 \begin{cases}u_p^h,&\chi_p(g)=1,\\ u_p^{h-j}p^{-j},&\chi_p(g)=-1,\end{cases}
 \quad r_p(j)=\frac{p-2+c_p(j)}{p-2+u_p^h},
 \quad a_p(j)=\frac{c_p(j)}{p-2+c_p(j)}.                              \tag{2}
\]
The other \(p-2\) field parents have equal weight. Higher digits of the parent are uniform. The posterior law of \(j\) is proportional to \(\binom hj\prod_{p\mid n}r_p(j)\), all words of this weight are equally likely, and given a word the collision flags at distinct primes are independent Bernoulli variables of parameters \(a_p(j)\). In particular the bit word need not be summed over \(2^h\) numerical labels.

Uniformly in \(j,p\), each of the two flag probabilities \(a=a_p(j),1-r_p(j)\) satisfies \(a\le3\cdot2^h/p\) and \(1-a\ge1/(1+2^h)\). Both are exact rationals of polynomial bit length in \(h,L\) at a named prime. We use the following established prime-subset sampler. For independent native-prime flags with \(a_p\le CK/p,\ 1-a_p\ge2^{-b}\) and polynomial local bit costs, it returns the entire labelled set at cost \(\operatorname{poly}(L,b,\log(2K),\text{local cost})\mathcal L_{\min(n,\max(3,2CLK))}[2/3,O(1)]\). One may restrict to specified dyadic bands or decidable prime tests. In each band of lower endpoint \(R\), opening a gate of order \(\min(1,CLK/R)\) pays a prime search at scale \(2R\). A one-sided partial-list search, an exactly corrected coin for the union of flags, and bisection conditional on that union recover the actual labels. The inverse probability of reaching a bisection node pays its conditional rejection cost. This accounts for flags even when their probabilities are tiny. [Labelled prime-subset algorithm and cost proof](https://github.com/sashakolpakov/wimmelbilder/blob/0c66448483ec2920f33b4a3504c9cea9b37907e8/research/2026-12-12-085441-024442Z-hourly-4e6fa1872965/sampling-polynomial-posteriors-on-one-multiplicative-orbit.md#revealing-a-sparse-random-set-of-unknown-prime-divisors)

## Correcting the word by promoting named primes

Start with no known bases. At a given stage let \(K\) be the primes already named, and let the residual primes denote the other bases of \(n\). On each attempt independently generate an envelope set \(C\) among residual primes with inclusion probabilities \(a_p(0)\) from (2), using the labelled contractor. These are precisely the collision probabilities under the all-zero word. A fresh fair coin chooses one of two moves.

* In the first move, if \(C\ne\varnothing\), put one member, say the least, into \(K\). Discard the other data. Start a fresh attempt in either case.
* In the second move, propose a count \(j\) from the explicit rational weights
  \[
      \binom hj\prod_{p\in K}(p-2+c_p(j)),\qquad 0\le j\le h.
  \]
  Retain the proposal and the previously drawn \(C\) with probability
  \[
        \prod_{p\in C,\,\chi_p(g)=-1}(2p-1)^{-j}.                    \tag{3}
  \]
  On rejection discard the attempt and restart at the same \(K\). On acceptance, independently include each known \(p\in K\) among the collisions with probability \(a_p(j)\) and join those labels to \(C\). Choose a uniform word of count \(j\).

For each **fixed** \(K\), the accepted ordinary move has exactly the full desired distribution. Indeed each residual prime contributes a factor \(p-2\) or \(u_p^h\) to the envelope according as it lies outside or inside \(C\), divided by the same \(p-2+u_p^h\). Equation (3) changes the inside weight to \(c_p(j)\). The proposed count already integrates every possible collision assignment at the known primes; the final independent flags disintegrate that same sum. Thus the unconditional proposal mass of each surviving count and full collision set is a constant depending only on \(K\) times its target mass. Drawing a new word on each attempt makes the \(h+1\) counts sufficient even when a rare count dominates the normalized target.

A nonempty \(C\) ensures progress on the first move; an empty \(C\) ensures acceptance on the second. Therefore the chance of promotion or acceptance is at least \(1/2\) in every state. There are at most \(\omega(n)\) promotions. Conditional on every history leading to a state, its eventual ordinary acceptance there has the same normalized target law; the mixture over terminating states preserves that law. Equivalently one can induct on the number of remaining unlisted primes. The expected number of attempts is at most \(2(\omega(n)+1)\). Evaluating the rational proposal and coin in (3), and sampling the final word, have polynomial bit cost in \(h,L\). Apply the dyadic contraction at \(K_{\rm scale}=2^h\), with a fixed \(C_{\rm bound}=3\), to each fresh residual envelope. This proves (1). The use of a nonempty envelope as a new prime label was suggested by a collaborating researcher. The analytic prime-search input to the contractor is the bounded-time all-small-factors guarantee of Lenstra, Pila and Pomerance. [*A hyperelliptic smoothness test, I*, Corollary 1.2](https://math.dartmouth.edu/~carlp/hyperI.pdf)

## Returning the parent and polynomials

Extract the full native powers at the sampled collision labels from \(n\); call the complementary cofactor \(m\). At a labelled power choose a uniform lift of field parent one. On \(m\), choose a Haar unit \(U\) until \(\gcd(U-1,m)=1\). The conditional success probability is \(\prod_{p\mid m}(p-2)/(p-1)\ge1/(1+\omega(m))\), by ordering the distinct odd primes. Ordinary unit rejection itself has polynomial expected cost. CRT now gives the actual parent including its higher digits.

At a labelled prime \(p\) the field value shared by the two sites must be zero for opposite signs. For matching signs it is zero with probability \(1/(2p-1)\); otherwise it is uniform on nonzero squares. Given that field value, choose a uniform \(A_i\bmod p\), solve for \(B_i\bmod p\) and lift both uniformly and independently to the full power. Only field likelihoods constrain the coefficients, even if the two numerical sites at this prime power are different lifts.

On \(m\) the difference of the sites is a unit. Reverse each singleton observation independently. For its prescribed unit \(t\), choose a uniform residue \(z\bmod m\), a Haar unit \(v\bmod m\), and put \(d=\gcd(z^L,m)\) by modular powering. Keep \(z\bmod d\) and use \(tv^{-2}\bmod m/d\) for its evaluation. Indeed \(d\) selects exactly the full powers with zero field value. Those indicators retain their prior probabilities \(1/p\), with uniform higher digits given a zero; the complementary unit values have the prescribed field sign and uniform higher digits. Interpolating the two evaluations after subtracting the monic term yields unique coefficients modulo \(m\). Combine with the labelled residues by CRT (omit a trivial modulus). Subsequent independent report noise may be added directly. This completes the exact draw.

## The high-count parent

Let \(M\) be the set of primes at which \(g\) is a nonsquare. If \(C\subseteq M\) are the coincident negative sites, their one-row bit-averaged likelihood is
\[
 w(C)=\tfrac12\left(\prod_{p\in C}(2-1/p)+\prod_{p\in C}1/p\right).
\]
Multiply this by \(u_p\) for each coincident positive site. The parent-type mass is its \(h\)th power times \(\prod_{p\ \mathrm{generic}}(p-2)\), up to a common constant. Positive sites separate exactly. If \(|M|\ge2\), every strict subset \(C\) satisfies \(w(C)/w(M)\le18/25\). For a nonempty subcollection the ratio of the second product to the first is at most \(1/5\), and adjoining a prime multiplies the first product by at least \(5/3\). Thus the old/new ratio is at most \((1+1/5)/(5/3)=18/25\). The empty collection and every singleton both have weight one. A missing positive site costs a factor at most \(3/5\). Relative to full coincidence, the total wrong-type probability is at most \(n(18/25)^h\), since the sum of the unweighted type counts is \(\prod_{p\mid n}(p-1)\le n\).

When \(M=\{q\}\), \(w(\emptyset)=w(\{q\})=1\); this **one** negative field parent stays exactly Haar, while the positive fields are all coincident except with probability at most \(n(3/5)^h\). With a positive prime also present, \(\gcd(U-1,n)\) then verifies a proper divisor whenever the negative parent avoids one, of probability \(1-1/(q-1)\). For \(M=\varnothing\) all fields favor coincidence. Field coincidence does not force numerical equality at a repeated power. On squarefree inputs with many negative signs the dominant fully coincident parent is the residue one. For a uniformly random tag, a singleton occurs with probability \(\omega(n)/2^{\omega(n)}\), by the independent field signs. These high-count identities analyze the returned information; (1) prices a different, low-count regime.

## Finite checks

The frozen standard-library test enumerates monic coefficient pairs and unit parents over the primitive components used by \(9,15,25,35,45,105\), then combines their likelihood tables for every unit tag modulo the radical, each binary word at counts one through four, and every collision pattern. It checks 13,398 native coefficient/parent triples and 16,680 joint word/pattern masses across 376 modulus/tag/count cases. The initial protocol also checked 672 entries of a partial-list correction investigated before the promotion construction. A separately fixed transition test for the final algorithm enumerates all known-prime subsets on 15, 45 and 105, all unit tags and the same four counts. All 1,792 promotion transitions and 46,592 completed joint entries agree with the target; the minimum progress probability is exactly one half. These finite tables check the distributions and transition identities. The time bound follows from the labelled prime-search argument.
