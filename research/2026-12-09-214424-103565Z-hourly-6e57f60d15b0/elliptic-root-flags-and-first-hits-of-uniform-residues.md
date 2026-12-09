# Elliptic root flags and first hits of uniform residues

The probability that an elliptic address matches its seed at a prime \(p\) differs from the probability that \(p\) divides a product of eight independent uniform residues by a relative \(O(p^{-1/2})\). This permits an exact comparison of the normalized shared-root laws for **every population size at once**. A polynomial-expected-work sampler returns all prime powers and date intervals on which the two flags differ in a specified coupling. At one written date there is also a polynomial-cost way to correct a supplied reference word, including its quartic root labels.

## Local laws

Use an eligible rough odd modulus \(n\) and the full product address law at a specified seed. Put \(L=\lceil\log_2(2n)\rceil\). At \(p^e\parallel n\), let \(D_p\) be the number of reduced addresses. Fix \(1\le b\le8\) baseline roots and the \(k_p=4c_p\le16\) simple extra roots of the shared quartic test, and put \(\beta_p=k_p/b\). The flag \(E\) is the CRT idempotent of the extra-root sites. The word \(Y=Ez\) retains the actual quartic root there and is zero elsewhere. At population size \(J\ge1\) the normalized local probability of an extra root is
\[
 \lambda_J(x)=\frac{\beta_p u_J(x)}{1+\beta_p u_J(x)},\qquad
 u_J(x)=1-(1-x)^J .
\]
Use \(x=\alpha_p=1/D_p\) for the elliptic law. For the comparison law replace each address by eight fresh independent uniform residues modulo \(n\) and declare a match at \(p\) if any of the eight vanishes modulo \(p\). This gives \(x=\tau_p=1-(1-1/p)^8\). CRT gives independent match processes at different bases. Both experiments use the same baseline and quartic root lists and the same normalization rule. [Definition and derivation of the shared-root law](shared-polynomial-root-tests-on-several-elliptic-addresses.md)

Write \(g_p\) for the order of the seed curve over the residue field. The count \(8D_p=g_p-4c_p\), with \(0\le c_p\le4\), and Hasse's bound \(|g_p-p-1|\le2\sqrt p\) give \(\alpha_p=(8/p)(1+O(p^{-1/2}))\). Two Bonferroni bounds give \(8/p-28/p^2\le\tau_p\le8/p\). For \(p>257\) both rates lie between \(1/p\) and \(16/p\), and
\[
 \epsilon_p=1-\frac{\min(\alpha_p,\tau_p)}{\max(\alpha_p,\tau_p)}
       \le C/\sqrt p .
\]
For example \(C=16\) suffices using \(8D_p\ge p-2\sqrt p-15\). At a named prime the parameters are rational with polynomial bit length. Polynomial-time curve point counting gives \(g_p\), and polynomial gcds give the root count. [Address count](elliptic-orders-from-one-address-and-a-polynomial-root-test.md#the-local-count) · [Schoof, elliptic curves over finite fields, §2 and §3](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf)

## An exact list valid at all dates

At each base take a geometric count \(N\) of independent paths. Draw “path” with probability \(\beta_p/(1+\beta_p)\) or “stop” with probability \(1/(1+\beta_p)\), continuing until the first stop. Thus \(N\) has mean \(\beta_p\). At rate \(x\), give each path a first-arrival time with \(\Pr(T>t)=(1-x)^t\) for integers \(t\ge0\). The flag becomes one at the minimum arrival time and stays one. The empty family has minimum \(+\infty\). The probability of still having flag zero at date \(J\) is
\[
       \mathbb E\bigl[(1-u_J(x))^N\bigr]=(1+\beta_p u_J(x))^{-1}.
\]
Use one uniform local extra root throughout the dates on both sides whenever there are extra roots. This constructs the required normalized marginal at every date and specifies its dependence across dates.

Couple the two clocks on every path. Draw the faster arrival \(T_f\) at rate \(x_f=\max(\alpha_p,\tau_p)\). Independently, with probability \(x_s/x_f\) put \(T_s=T_f\), where \(x_s=\min(\alpha_p,\tau_p)\). On the remaining probability put \(T_s=T_f+T'\) with \(T'\) fresh geometric of rate \(x_s\). Indeed, in independent Bernoulli trials of rate \(x_f\), retaining each success with probability \(x_s/x_f\) produces independent Bernoulli trials of rate \(x_s\). Once the first success is discarded, the future retained sequence restarts. A path's clocks differ with probability \(\epsilon_p\).

The chance that at least one path differs is
\[
              a_p=\frac{\beta_p\epsilon_p}{1+\beta_p\epsilon_p}
                   \le 16 C/\sqrt p .
\]
These events are independent at different bases. Exact prime selection names all such bases in expected \(\operatorname{poly}(L)\) bit work. On each dyadic band \((P,2P]\) use a gate of probability \(\min(1,16CL/2^{\lfloor(\log_2 P)/2\rfloor})\). Complete deterministic band search costs \(O(\sqrt P\,\operatorname{poly}(L))\). On opening, sample a first marked prime with its true first-mark probability divided by the gate probability. Assign the remaining mass to an empty band and sample subsequent primes independently if there was a first mark. The rational \(a_p\) at each named prime and at most \(L\) factors per endpoint give polynomial bit cost. [Complete band search and exact gated selection](shared-polynomial-root-tests-on-several-elliptic-addresses.md#a-binary-number-of-draws-and-the-disjunction)

At a named marked prime generate the path bank conditional on a discrepancy. Up to the first discrepant path, each preceding path has equal clocks. Their number is geometric with continuation probability \(\beta_p(1-\epsilon_p)/(1+\beta_p)\), since at each trial there are three alternatives, a stop, an equal path, or a discrepant path. The number of equal paths before the first of the other two alternatives is independent of which alternative occurs. Append one forced discrepant path and an ordinary geometric tail. The conditional mean number of paths is at most 33. The faster time on each path still has its ordinary geometric law because the discrepancy flag was independent of it.

Let \(t_f,t_s\) be the minima in the completed bank. Record \(p^e\), the half-open interval \([t_f,t_s)\), the sign indicating which experiment has the faster rate, and one shared uniform quartic root. Omit empty intervals. Everywhere else both flags agree at all dates. The list gives the signed differences of \(E\) and \(Y\) modulo \(n\) by CRT, even if the dates are chosen after seeing the list. Evaluating requested answers incurs their written input and output cost.

Geometric times at a named prime have expected polynomial bit cost including their output length. In blocks of \(p\) trials the failure probability is \((1-x)^p\le e^{-1}\). Draw the number of failed blocks by successive coins. In the first successful block use the cumulative endpoints \([1-(1-x)^t]/[1-(1-x)^p]\), \(1\le t\le p\), and binary search with one fresh uniform fraction. Repeated squaring gives absolute precision \(2^{-h}\) in \(\operatorname{poly}(L+h)\) work, the denominator is at least \(1-e^{-1}\), and the probability of an ambiguous endpoint is \(O(p2^{-h})\). The number of intervals is at most \(L\). At a marked prime the extra roots are obtained by fixed-degree finite-field splitting and simple Hensel lifts. This prices the complete list.

## Correcting an observed word at one binary date

There is a separate conditional algorithm. Given \(J\ge1\) in binary and a valid reference word \((E_0,Y_0)\) from either model, apply the following transition. Write \(\lambda_0,\lambda_1\) for the site probabilities before and after the correction. A reference flag equal to one flips to zero with probability \((\lambda_0-\lambda_1)_+/\lambda_0\). A flag equal to zero flips to one with probability \((\lambda_1-\lambda_0)_+/(1-\lambda_0)\). When both probabilities vanish do nothing. These transitions preserve common mass and, from the reference law, give the target Bernoulli law independently over all bases.

Both conditional flip probabilities are at most \(\epsilon_p\), uniformly in \(J\) and in the supplied word. Indeed \(u_J\) is increasing and concave and vanishes at zero. Hence \(u_J(x_s)/u_J(x_f)\ge x_s/x_f\). For \(\beta_p>0\) this also bounds from below the smaller-to-larger ratio of the two success probabilities. For the failure probabilities the corresponding ratio is
\[
       \frac{1+\beta_p u_J(x_s)}{1+\beta_p u_J(x_f)}
                 \ \ge\ \frac{u_J(x_s)}{u_J(x_f)} .
\]
The conditional flips can therefore be named using the same band search as before. At a named \(p\), read the reference bit by reducing the supplied \(E_0\), and compute the powers with \(O(\log(J+1))\) extra fractional guard bits. A positive \(\lambda_0\) is bounded below by \(1/(136p)\) since \(\beta_p\ge1/8\), \(u_J(x)\ge1/p\), and \(1+\beta_p u_J(x)\le17\). The other denominator is at least \(1/17\). Thus the conditional probabilities and scaled band endpoints have polynomial absolute-precision cost in \(L+\log(J+1)+h\) at precision \(2^{-h}\). Lazy comparisons with a fresh uniform tape against at most \(L+1\) endpoints take polynomial expected work. The branch which costs \(O(\sqrt P)\) on a band still has probability \(O(L/\sqrt P)\).

Overwrite the flags and the rooted word at the flipped prime powers. For an addition use an independent uniform quartic root. On a removal set the rooted word to zero. On the unfactored complementary part keep the original flag and root. The transition depends on the observed flags, and it preserves the uniform root distribution whenever it keeps a root. It therefore converts genuine full-word samples exactly in either direction. The transition also works on the idempotent alone if that is the desired output. Its expected bit cost is polynomial for every fixed compatible input word.

## Consequence for bounded observations

The probability that the all-date difference list contains any interval is at most \(16C\sum_{p\mid n}p^{-1/2}\). If every base exceeds \(H\), this is at most \(16CL/\sqrt H\). Consequently every common observation of the coupled word trajectories, including an adaptive transcript of deterministic tests with shared public randomness, has total variation distance at most this quantity. For inverse-polynomial error \(\eta\), trial division through \(\lceil(16CL/\eta)^2\rceil\) either finds a factor on a composite input or gives the required bound. This applies, for example, to the half-window observation of a hidden elliptic root at a random binary date. Thus the integer-match model already suffices as an approximate supplier for that receiver if its normalized bit can be sampled. A uniform residue provides an ordinary integer trial in polynomial time. Generating the absolute normalized flag for a binary number of such trials is still an additional operation. The difference list and the conditional repair above respectively describe a shared coupling and a transition from a supplied reference word. [One-bit factor receiver and its tolerance](factoring-from-one-interval-bit-of-a-hidden-elliptic-root.md)

## Correcting an entire observed prefix

Suppose the reference input gives every change of its absolute idempotent through a binary horizon \(H\ge1\), as a list of jump dates and idempotent increments. If roots are observed too, include the rooted increments at these jumps. The list has at most \(L\) entries. The following construction realizes the **all-date coupling above conditional on this prefix**. Its expected work is polynomial in \(L+\log(H+1)\), averaged over the genuine reference prefix and fresh randomness.

Each idempotent increment gives a coprime block of whole prime powers with the same finite reference arrival date \(t\le H\). A gcd with the increment minus one recovers this block. Test for a prime power and take its prime by integer root extraction and primality testing. Trial-factor the block when it has multiple distinct bases. At base \(p\) the mass of any single finite arrival date is at most \(\mathbb EN\,x_{\rm ref}\le256/p\), by the union bound over paths and \(\Pr(T=t)\le x_{\rm ref}\). Times at different bases are independent. Conditional on the time at any other base \(q\), the chance that \(p\) joins it at a finite date is at most \(256/p\). Thus \(p\) belongs to a tied finite block with probability at most \(256L/p\). Trial division on such blocks costs at most \(\operatorname{poly}(L)(1+\sum p)\) over their constituent primes, so its unconditional expected charge is polynomial. The still-unactivated block can contain many bases with probability near one and is treated separately.

At a named finite site write \(x=x_{\rm ref}\), \(c=1-x\), \(z=\beta_p c^{t-1}/(1+\beta_p)\). Conditional on the observed minimum \(t\), the mass of \(N=l\ge1\) is proportional to \(z^l(1-c^l)\). Equivalently,
\[
                   N=1+G_z+G_{zc},
\]
where \(G_u\) is the number of continuations before a stop with continuation probability \(u\), independently in the two terms. The coefficient at \(l\) in this sum is proportional to \(z^{l-1}(1+c+\cdots+c^{l-1})\). Both continuation probabilities are at most \(16/17\) and are computable to absolute precision by binary powering. This avoids dividing by the probability of the observed date.

If the reference is the slower clock, before date \(t\) each trial of each path has a faster-clock success conditional on a slower-clock failure with probability \((x_f-x_s)/(1-x_s)\). These trials are independent. A faster success is guaranteed by \(t\). Thus if \(N=l\), the target minimum is the earlier of \(t\) and a geometric arrival with rate \(1-[1-(x_f-x_s)/(1-x_s)]^l\). At rate zero return \(t\). The capped law may be drawn by its cumulative probabilities through \(t-1\). If the reference is the faster clock, there are no slower successes before \(t\). Conditional on a reference arrival at \(t\), the chance at least one of its successes is retained at that date is \([1-(1-x_s)^l]/[1-(1-x_f)^l]\). On success return \(t\). Otherwise add a fresh geometric waiting time of rate \(1-(1-x_s)^l\), censoring the sum at \(H\). These laws follow by independent thinning on each path. The displayed denominator is at least \(1/p\). Capped geometric inversion by binary search needs polynomial expected work in \(L,l,\log(H+1)\), using powers with binary exponents and at most \(H+1\) possible endpoints for a tape. Every observed root stays the common root whenever the target activates. If only flags were observed, a uniform fresh root at each required named prime has the proper conditional law.

On the unactivated block the reference minimum exceeds \(H\). A target with slower or equal rate cannot have arrived there by \(H\). Where the target is faster put \(c_s=1-x_s,\ c_f=1-x_f\). Given reference inactivity, the probability of a target arrival by \(u\le H\) is
\[
      A_p(u)=1-\frac{1+\beta_p(1-c_s^H)}
                        {1+\beta_p(1-c_f^u c_s^{H-u})}.
\]
For one path, no faster success through \(u\) and no slower success through \(H\) has probability \(c_f^u c_s^{H-u}\). Averaging its \(N\)-th power and dividing by the reference survival probability gives the formula. In particular \(A_p(H)\le\epsilon_p\), by the one-date complement ratio. For all bases of the unactivated block independently name candidate primes with probability \(q_p=\min(1,C/2^{\lfloor(\log_2p)/2\rfloor})\) using the same priced band search. At each candidate use the subdistribution with cumulative probabilities \(A_p(u)/q_p\), assigning the remaining probability to no target arrival and using \(A_p=0\) for the slower or equal target. Inversion never divides by \(A_p(H)\), which can be extremely small. The inverse candidate scale is at most \(\sqrt n\), and the denominator in \(A_p\) is at least one. Repeated squaring with \(O(\log(H+1)+L)\) guard bits and lazy bisection give polynomial expected work. Generate a fresh uniform root for each arrival in this block.

Collect the target jumps by date and combine them by CRT. This constructs the full absolute target prefix given the stated input, in either direction. The extra expectation over the input enters through finite sites tied at the same observed time. The single-date algorithm retains its pointwise bound even for an atypical input word.
