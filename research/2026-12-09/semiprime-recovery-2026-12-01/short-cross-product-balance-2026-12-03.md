# Balance restriction for the short cross-product pair event

Root derivation, 2026-12-03. This is a post-seal mathematical handoff, not an
alteration of the c228 power-return checkpoint. It concerns only its
e96c2416 shared-prefix pair event. No source sample, factorization call,
repository change, or claim about the complete worker is made.

Let N=pq with distinct odd primes p<=q. Suppose an acquired independent
pair supplies integers b,d,s with d nonzero, s>0, gcd(s,N)=1, and

    (b-2s)(b+2s)=d^2 c N.

Suppose also that both nonzero factors have absolute value less than
H sqrt(cN), and that H sqrt(cN)<N. Neither p nor q divides both factors:
their difference is4s, an N-unit. Every prime of N divides their product.
Because neither factor can contain all N, one is divisible by p and the
other by q. Therefore

    q < H sqrt(cN),
    q/p < H^2 c.

No factorization of c or d is needed for this implication. Even if they
share a prime with N, the unit difference and size argument remain valid.
The acquired source normally already excludes those helper gcds.

For the literal shared-prefix siblings, e96c2416 proves H=52 and pays the
guard N>2704c. Thus its independent signed-squareclass collision event is
empty whenever q/p>=2704c. For the finite P-box pencil, its sharper factor
bound gives H=227P^2, under its larger paid guard, so a collision requires

    q/p < 51529 P^4 c.

In particular, if c and P are N^{o(1)}, this event alone cannot give a
uniform lower probability for semiprimes whose smaller prime has size
N^alpha for any fixed alpha<1/2. Varying a polynomial-logarithmic helper
c does not remove this literal restriction.

This does NOT bound earlier direct gcd exits, relations involving more
than two rows, acquired half-image rows with larger cross-products,
integer-unit extraction, principal-power returns, or the full adaptive
table. The source e96c2416 made no incidence claim and remains correct.
The restriction identifies a necessary input-scope condition for a future
lower bound on that particular pair event.
