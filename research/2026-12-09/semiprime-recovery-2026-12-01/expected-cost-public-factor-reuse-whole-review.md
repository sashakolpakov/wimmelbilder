# Whole review of the expected-cost addendum

Date: 2026-12-06. Verdict: PASS for the specified sampler invocations and literal offset-square reader. No further correction is requested.

I read the entire final file /Users/sasha/rumor/semiprime-recovery-2026-12-01/expected-cost-of-public-factor-reuse.md: 6,735 bytes, SHA-256 b1bc1df9d251dec624635defc0042fd2d10bf67b7060c10603a0fcac51b09995.

This is a contributor-disclosed review. Before the addendum was written, I checked the truncation argument, its rounded optimization, and the started-call coupling. During the whole read I requested explicit composite-input scope and padding for an invocation that is never started, including a stalled controller. Both clarifications are in the final file. I also previously whole-reviewed the underlying application; this is not independent invention of its collision estimate.

The input application, public-factor-reuse-in-prescribed-residue-sampling.md in the same directory, is unchanged: 10,709 bytes, SHA-256 32560a9ae084668c2f1741772121a4f12ccfea114ae2482e524b09f3bbb812cb. My preceding whole review is /tmp/public-factor-reuse-review-shared-coefficient.md, 4,608 bytes, SHA-256 dfd35811584e017ec88842c765ccc0a013853237f360cf1771f3517203dd48b4.

The preserved preclarification file expected-cost-of-public-factor-reuse-before-stalling-scope-c0251569.md is 6,661 bytes, SHA-256 c0251569ff96825f309918c67210d3ebd619ed33054ed3c3fed8a458afe2e17d. The literal expected-cost-of-public-factor-reuse-stalling-scope.diff is 3,252 bytes, SHA-256 4e67dfa818d5bb1b63eb17e85574d84cd7c85a0dfe726d1978127c6b2e32bcd2. I checked that these are exactly the two stated clarification changes.

The latent-tape construction is valid. Inputs are fixed before a call's fresh independent bits are read. Conditioning on the controller's initial state and complete earlier tapes fixes those inputs while preserving the next tape's independence. Whether the next invocation is ever started is also determined by that enlarged prior information. Default inputs can therefore be assigned when it never starts, even if no finite procedure detects the stall. This is a measurable probability-space extension, not an execution or an algorithm for deciding nontermination. The unchanged sampler terminates almost surely at every admissible input, so its latent outputs are defined simultaneously outside a null event.

Every released output is one of the latent outputs. Indexing by invocation and sign, and reducing exponents modulo two, ensures that copying a record does not manufacture a nonempty relation. Suppressed, abandoned, and discarded invocations remain charged. Thus success by at most \(t\) starts implies the corresponding relation event among the first \(t\) latent records. The uniform conditional collision bound applies despite adaptive inputs, private stopping, or wall-time censoring.

Markov's inequality gives equation (1) without an independence assumption. If \(\delta>0\), a success needs at least one start, so \(\delta\le B\). Consequently \(t=\lceil2B/\delta\rceil\le3B/\delta\), and the displayed calculation proves exactly \(\delta^3\le18a_NB^2\). If \(B=0\), success has probability zero. The asymptotics \(a_N=\Theta(N^{-21/2})\), constant-success lower \(\mathbb EU=\Omega(N^{21/4})\), and expected-quarter upper \(\delta\le N^{-7/2+o(1)}\) follow with the stated scope.

The argument does not preserve a uniform private-root law after private stopping and does not need one. It does not cover different outputs from internal proposals, altered samplers or shared fresh tapes, other factor exits, added rows, or other relation targets. It gives no general factoring lower bound. Charging at least one computational step per start correctly transfers the call-count consequence to the specified bit-work model.

All listed hashes were checked after saving this receipt. No subject edits, source invocations, factoring instances, resumed processes, numerical experiments, builds, Git operations, or stopped-task inputs were used. This is an ordinary mathematical review, not formal verification.
