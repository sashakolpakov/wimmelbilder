# Predicting a fresh prime label with fully visible auxiliary primes

An observer gets \(m\) auxiliary prime records in full, including their labels. For a fresh target prime the observer gets its prescribed prefix and suffix, all \(m\) Legendre symbols against the auxiliaries, and up to \(r\) binary digits of its choice. The choice of each digit may depend on the entire observation so far. At the representative lengths below, replacing the \(m\) mutual symbols by independent fair signs changes the success probability of any predictor of the target's label by at most \(\exp(-\Omega(F))\). Thus even this use of the auxiliary records adds at most a small error to the four-mask prediction bound.

The size condition matters. The representatives have \(F+1\) bits with \(F\) larger than a constant times \(m+r\log(F+2)\). For \(m=\exp(O(q_N))\) and \(r=O(q_N)\), one can choose \(F=\exp(O(q_N))\) meeting this and the scattered-digit condition, so reading the auxiliary records and doing all the stated comparisons is affordable in the target time. The conclusion is specific to these long representatives.

## Experiment

Condition on a fixed good table, a choice of cells, and exogenous prior data. Draw the target and auxiliary records independently given those data. The target for the prediction conclusion is the uniform prime \(W\) from the fresh labeled prime sampler. Its protected tag is \(Y=(W/s)\) for a fixed nontrivial word \(s\in\{p,q,N\}\). The auxiliary \(i\) has prime \(W_i\) and record \(Z_i\); it may use a different prescribed cell. A returned sign is \(S_i=(W/W_i)\). The reverse orientation can be computed using quadratic reciprocity and the known residues modulo four. The observer may also compute all symbols among the auxiliaries from their revealed values.

For the sign comparison itself the following bounds suffice. All primes are odd and at most \(X=2^{F+1}\), and the maximum probability of an individual prime in any one of the independent laws is \(\kappa\le2^{-2F/3}\). This bound holds for the fresh prime laws under the bit-length conditions, by the actual count of primes in each cell. The held-record laws with the scattered prescriptions also satisfy it for sufficiently large \(F\), conditional on all original inputs and the good pivot bank. The four-mask conclusion below specifically uses the fresh-prime target. [Fresh prime count](one-middle-block-of-a-labeled-prime-reading.md) · [Held-record atom bound](scattered-binary-digits-on-a-held-prime-reading.md)

Write \(A_i^s=\mathbf 1_{\{S_i=s\}}\) for \(s=\pm1\), allowing \(S_i=0\) on coincident primes. The weighted quadratic large sieve gives the same estimate against arbitrary bounded endpoint functions \(a,b\) for every \(i\),
\[
 \left|\mathbb E\,a(Z_i)b(W)(A_i^s-1/2)\right|\le\epsilon,\qquad
 \epsilon=(C X^{1/2+1/16}\kappa+\kappa)/2 .
\]
In particular \(\epsilon\le2^{-F/12}\) for sufficiently large \(F\). This follows by aggregating each endpoint's mass times its weight at each prime, giving coefficient arrays of squared norm at most \(\kappa\). The quadratic large sieve and Cauchy–Schwarz bound the symbol term. A coincident prime costs at most \(\kappa\). [Full weighted inequality](mutual-legendre-readings-on-held-records.md) · [Heath-Brown, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums)

## Conditional probabilities given the entire auxiliary sample

Fix a sign vector \(g\in\{-1,1\}^m\) and a bounded target weight \(w(W)\in[0,1]\) independent of the particular auxiliary sample. For a realization \(z\) of the latter let
\[
 P(z)=\mathbb E_W\left[w(W)\prod_i A_i^{g_i}(z_i,W)\right],
 \qquad b_g=2^{-m}\mathbb E_W w(W).
\]
Then \(|\mathbb EP-b_g|\le m\epsilon\) and \(|\mathbb EP^2-b_g^2|\le2m\epsilon\). For the first inequality replace the edge indicators successively by \(1/2\). For the second, first take two independent copies of \(W\) attached to the same \(m\) auxiliaries; keep the corresponding weight on each copy. In either graph, condition on all vertices except the endpoints of the edge being replaced. Each remaining factor depends on at most one of these two endpoints, so its product with the other factors gives a bounded separable test. The edge estimate applies. It follows that
\[
           \mathbb E_z|P(z)-b_g|\le\sqrt{4m\epsilon}.
 \tag{1}
\]
This is an average over the actual, fully revealable auxiliary records.

## Adaptive observations of the target

Compare to a second experiment with the identical independent records and protected tag, but an independent uniform vector \(g\) in place of the target's \(m\) mutual symbols. For a given \(z,g\) and fixed algorithm coins, the observer is a decision tree on the target bits. Once a root-to-leaf path is fixed, its target event \(L\) is a conjunction of at most \(r\) bit values at specified positions. Across **all** possible auxiliary integers, sign vectors, and query policies, the family of possible target events has size at most \([3(F+2)]^r\). This includes early stopping and the empty conjunction. Repeated inconsistent queries give an empty leaf.

For a fixed \(z,g\) the joint probability of the sign vector, a particular leaf, and protected tag value \(y\), conditional on \(z\), is exactly \(P(z)\) with \(w=\mathbf1_L\mathbf1_{\{Y=y\}}\). Its counterpart in the comparison experiment is \(b_g\). The selected leaves can depend arbitrarily on \(z,g\). Bound the sum of discrepancies by summing over the entire fixed pool of conjunctions for each \(g,y\), then integrate over \(z\) and apply (1). Distinct feasible leaves for the same deterministic tree are disjoint, so no repeated nonempty conjunction is charged twice within that tree. The probability of any zero sign is at most \(m\kappa\). One obtains the following upper bound on joint total variation, **including the full auxiliary records, the observation transcript, and the protected tag**:
\[
       m\kappa+2^{m+1}[3(F+2)]^r\sqrt{4m\epsilon}.
 \tag{2}
\]
Integrating the algorithm's independent coins preserves the estimate. With \(F\) sufficiently large compared to \(m+r\log(F+2)+1\), (2) is \(\exp(-\Omega(F))\). The estimate allows exceptional auxiliary samples to have larger conditional errors. It requires independent fresh generation under the conditioned design.

In the comparison experiment one can fix the entire auxiliary sample and all fair signs before observing the target. For the fresh target only a depth-\(r\) digit tree remains. The one-sided exceptional estimate in the scattered-digit proof uses one common dyadic character in all cells. Consequently the best absolute target correlation in this experiment is at most the best of the four suffix-mask correlations plus \(O(2^{r-U})\), with \(U\) as defined there. Reinstating the true mutual symbols costs at most twice (2) for a bounded score, or (2) for prediction success probability. Other auxiliary labels can be used during prediction. The bound includes precisely the target access stated above; the full target integer, a fresh calculation coupling it to the auxiliaries in another way, or shorter lifts can change the experiment. [Adaptive single-target estimate](scattered-binary-digits-on-a-held-prime-reading.md)
