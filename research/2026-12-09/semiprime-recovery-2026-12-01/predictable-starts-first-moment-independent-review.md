# Whole review: predictable starts and a first-moment bound

Date: 2026-12-06. Verdict: PASS. No correction is requested.

I read the entire subject /Users/sasha/rumor/semiprime-recovery-2026-12-01/predictable-starts-first-moment-bound.md: 4,244 bytes, SHA-256 6ff4643055b29de3522669a76925073016f16f5ae0cacfc060025d753460a772. The file is unchanged.

This review discloses prior contribution: I checked the conditional-expectation argument, rounded threshold, and filtration qualification before the note was written. The current entire-file pass additionally checks the finite counterexample. The receipt's filename does not imply independence from that earlier contribution.

Predictability of \(\{U\ge i\}\) justifies equation (3). Splitting success according to \(U>t\), applying the union bound and the tail-sum identity, and then using Markov's inequality gives equation (4). For positive \(a\), the ceiling choice satisfies both required inequalities even when it equals one. The zero-\(a\) case follows by countable subadditivity. The separate bounds by one and by \(B\) are valid, including \(B=0\).

The counterexample is correct. For \(t=1\) its unconditional event probability is zero; for \(t=2\) it equals \(1/64=a\,t(t-1)\); for larger \(t\) the bound remains valid. Its mean is \(B=2/64=1/32\), while the proposed conclusion from the unconditional bound alone would give \(1/128<1/64\). Taking the initial sigma-field to contain \(V\) makes all starts predictable, but the conditional probability of \(C_2\) equals one on \(\{V=1\}\), violating its required upper bound \(1/64\). Thus the example isolates the missing conditional hypothesis.

The discussion of full-prior-tape filtrations is properly qualified. Private stopping cannot undo a charged start. Whether another invocation ever starts is measurable even if the controller stalls and no finite decision procedure detects this. The conditional bounds must hold for the enlarged filtration actually used in the proof. No independence of stopping and events, or preservation of another conditional distribution after private selection, is inferred.

This is a bounded review of an abstract probability result. No algorithm, sampler, matching procedure, readout, or operational application was developed or executed. No historical flagged material was accessed. This is ordinary mathematical checking, not formal verification.
