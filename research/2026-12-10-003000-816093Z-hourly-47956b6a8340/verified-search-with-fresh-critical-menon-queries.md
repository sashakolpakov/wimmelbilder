# Verified search with fresh critical Menon queries

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with \(R\) fixed and known. Set \(G=\lceil n^{1/4}\rceil\) and \(L=\lceil\log_2(2n)\rceil\). A receiver may adaptively choose any even \(M\) and integer \(H\) in the ranges
\[
 m_- G^3\le M\le m_+G^3,\qquad h_-G^2\le H\le h_+G^2
\]
for known fixed positive bounds. Each query returns the four original half-period observations on a fresh grid and trajectory, at quotas \(K,K+D,K+2D,K+3D\), where \(K=5^{16}(16nM(4H+1))^8\) and \(D\) is uniform on \(1,\ldots,H\). The deadlines, grid sizes and half-period tests are those in the [original shared-gap model](critical-shared-menon-lags-and-a-gaussian-comparison.md). Every query uses the same input \(n\).

**Theorem.** Suppose a receiver finds a verifiable proper factor with probability at least \(1/2\) and expected cost \(T\), counting a query as a unit step and including the cost of checking candidate factors. There is an algorithm using only ordinary random bits and its input \(n\) that returns a verified proper factor in expected work
\[
          (T+1)^{3/2}\operatorname{poly}(L,\log(2+T)).
\]
It can run without knowing \(T\). In particular a receiver with \(T=\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\) would give a factoring algorithm in the same asymptotic class on this balance promise. The construction preserves the probability of reaching verified answers up to a quantified loss. Its output guarantee concerns factors.

## One scalar suffices across the adaptive menu

For each chosen \(M,H\), put \(t=H(p-1)(p-2)/M^2\). The scale bounds and \(p^2\in[n/R,n]\) place \(t\) in a common known compact subinterval of \((0,\infty)\) for all sufficiently large inputs. Treat a fixed initial range directly. From coins of bias \(x=p^2/(2n)\), the algebraic transformation
\[
 v=\frac H{CM^2}(2nx-3\sqrt{2nx}+2)
\]
produces coins with \(v=t/C\), for a known fixed \(C\) large enough to give a common upper bound \(v<1/2\). Its derivatives through order three are bounded uniformly on a fixed neighborhood of the promised \(x\)-interval, with an interior range. The smooth coin factory applies uniformly.

Use the \(v\)-coins to generate the Gaussian increments of variance \(tV\) with one common uniform \(V\), and the two independent uniform angles. With the grid roles mixed in their original proportions this gives the Gaussian reference word. At each chosen scale its smaller-role masses have the same positive lower bound by the wrapped Gaussian estimate with \(V\ge1/2\). The known-factor coupling and inverse-power gate correct the full word exactly. The constants in the \(O(n^{-1/10})\) mismatch bound, the correction and its cost depend only on the four public scale bounds and \(R\). The forward simulation uses these compactness and coupling estimates for every scale in the menu. The monotonicity of the parity inverse was needed only for the converse at one calibration. [Coin factory, Gaussian simulation and exact correction](the-smaller-prime-size-coin-and-unshifted-critical-menon-parity.md)

Run each query simulation with independent tapes and fresh \(x\)-coins. Conditional on the receiver's history, its next query has the prescribed law, polynomial expected bit work in \(L\), and a bounded expected number of \(x\)-coins. Thus after replacing the queries by these simulations the receiver uses only one unknown bias, and has expected total work \(T'\le (T+1)\operatorname{poly}(L)\) with each \(x\)-flip counted as one step. This expectation follows by summing conditional costs over queries actually reached. It also covers any verified factor found within a query if the receiver chooses to return it. In the proof below one may simply keep such discoveries internal and execute the original receiver.

## A public coin rule and its likelihood guarantee

Start a run at \(k=h=0\). Whenever the compiled receiver requests a flip, supply a head with probability \((2h+1)/(2k+2)\), where \(k\) is the total number of flips supplied so far in this run and \(h\) the number of heads. Use exact rational sampling with ordinary random bits. The counters persist across every query to the compiled receiver. This is the binary Krichevsky–Trofimov probability assignment. [Krichevsky and Trofimov, *The Performance of Universal Encoding*](https://ieeexplore.ieee.org/abstract/document/1056331)

For any specified ordered tape with \(h\) heads and \(f\) tails, \(k=h+f\), its public probability is
\[
             Q=\frac{(2h)!(2f)!}{4^k h!f!k!}.
\]
The largest probability of the tape under any fixed Bernoulli bias is \(P_*=(h/k)^h(f/k)^f\), with \(0^0=1\). The positive-real Stirling remainder bounds give \((2m)!/(4^m m!)\ge(m/e)^m\) for \(m\ge1\) and \(k!\le3\sqrt{k}(k/e)^k\) for \(k\ge1\). The first bound follows since the square-root prefactor is \(\sqrt2\) and the adverse exponent is at most \(1/(12m)\). A zero count contributes one. Hence for every bias \(x\) and every tape, including the empty tape,
\[
                      Q\ge\frac{P_x}{3\sqrt{k+1}} .
\]
All probabilities here concern ordered flips, so the same inequality holds for each stopped prefix. [Stirling remainder](https://dlmf.nist.gov/5.11.ii)

Fix the receiver's other random bits, including all auxiliary simulation tapes, and stop a run after at most \(S\) compiled steps. Successful terminal prefixes are disjoint cylinders in the space of coin sequences. Sum the displayed bound over those prefixes and integrate over the fixed tapes. The public run has at least \(1/(3\sqrt{S+1})\) times the true probability of producing a verified answer before the cutoff. The public computation uses at most \(S\) rational flips with counters of \(O(\log(2+S))\) bits, at polynomial expected overhead in this bit length per flip. The cutoff counts steps of the compiled machine, including every step of any factorization or exact correction it starts. This avoids assuming that intermediate routines have their original mean cost on the changed coin sequence.

## Restarts with a time cutoff

For cutoffs \(S=1,2,4,\ldots\), try \(\lceil 60\sqrt{S+1}\rceil\) independent public runs at each cutoff, checking every reported factor and stopping on the first verified one. Reset the two counters and all other tapes between runs. Once \(S\ge4T'\), Markov's inequality and the \(1/2\) true success guarantee give true success by the cutoff at least \(1/4\). Each public run therefore succeeds with probability at least \(1/(12\sqrt{S+1})\). Failure throughout such a stage has probability at most \(e^{-5}\). A stage costs at most \(O((S+1)^{3/2}\operatorname{poly}(L,\log(2+S)))\) in expectation conditional on reaching it. Geometric growth to \(4T'\), followed by the stage failure bound, proves the theorem and almost-sure termination under the receiver hypothesis.

The reduction permits the next scale to depend on every earlier answer. Its single pair of counters is justified by the construction of all those fresh query laws from one bias. Returning further observations on an earlier hidden trajectory would require a simulator for that joint law. The argument supplies neither the original query distribution from public coins nor a receiver that obtains a factor from the four observations.
