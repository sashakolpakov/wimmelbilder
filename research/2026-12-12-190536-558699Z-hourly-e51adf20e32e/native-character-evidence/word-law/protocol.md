# Registered exact common-T controls

Registered before writing or running this checker. The earlier fixed-u, prime-pad and character controls are known but do not test this hidden-native-prime mixture.

## Input boundary and cases

The sampler receives only the odd composite n, the numerical number k of consecutive shifts 0,...,k-1, and its public dyadic ticket. It never receives p, q, a factor list, a reference field table or a reference probability. Its search is an explicitly disclosed small-fixture trial search through the gate's public integer bound, stopping at the first divisor. This tests the search boundary exactly but does not benchmark the faster theoretical product/remainder-tree search. Field enumeration is permitted only after a factor was actually found on the opened gate. Reference routines separately receive a known least prime, validate that it is prime and least, and form literal common-T/fair-fill histograms.

Use n in {9,27,125,257^2,257*521,257^2*263,257*65537,4099^2,4099^3}, each at k=2 and3. These include prime powers, a nonsquarefree composite and an unbalanced semiprime. Registered reference least primes are respectively3,3,5,257,257,257,257,4099,4099. Check all18 cases without dropping failures.

## Exact gate and residual law

Let J=floor(log2(isqrt(n))), D=2^floor(J/2), and U uniform on {1/D,...,D/D}. For B=k*2^k use g_j=min(1,B/2^floor(j/2)). Enumerate every public ticket and find the greatest j<=J satisfying U<=g_j. Search through2^(j+1)-1 using n alone. Verify that factor discovery occurs exactly on U<=g_floor(log2p), that the least factor found is the reference p, and that no field enumeration occurs on a no-factor branch.

On a found branch calculate the true word probabilities independently from Walsh character sums, using the even-degree change of variables below where applicable. Form residual R(v)=[P(v)-(1-g)2^-k]/g. Require every rational mass nonnegative and the masses sum to1. A no-factor branch returns the uniform word law. Sum all ticket kernels exactly and compare each output mass to the independent literal reference. Record nontrivial gates, direct k>=p cases, numbers of discovered and undiscovered tickets, field-enumeration cache keys (created only on a discovered branch), and exact work counters for the disclosed trial search. The executable should expose an ordinary randomized word sampler using the same branches and an exact rational categorical coin, but its law is graded by complete ticket enumeration, not empirical frequencies.

## Field sums and conditional fibers

At p in {7,11,257,4099}, k=4, compare literal fair-fill word histograms with all16 Walsh probabilities. For each nonempty even subset S of roots and each selected root a in S verify M_f=M_g-1, where f(x)=prod_(b in S)(x-b) and g(z)=prod_(b!=a)(1+(a-b)z). Check the nonzero z to x=a+1/z bijection pointwise, including the missing x=a and z=0 corrections. Record actual degree-four controls separately.

For every positive sign word, build its true conditional T distribution by normalizing the literal joint histogram, and compare with the product likelihood 2^-k prod_i(1+v_i chi(T-i)) on every T, including zero factors with independent fair fills. This conditions the true reference law; it does not assert that the cheap word-only mixture returns the latent T.

All arithmetic comparisons use exact integers or Fraction. No native sign oracle is supplied. No large-input performance, fast point counting, or factorization cost beyond the disclosed finite search is claimed. Save code and deterministic JSON; preserve this registration and all failures.
