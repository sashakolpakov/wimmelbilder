# A first-moment bound with predictable starts

This is an abstract probability observation arising from correctness review of an existing stopping argument. It supplies no sampler, extraction procedure, or factoring algorithm. The older bound remains valid; the improvement uses a stronger hypothesis that was available but not used in its truncation step.

Let `(F_i)_{i>=0}` be a filtration. Let `U` be a nonnegative integer-valued random variable with finite mean `B=E U`. The event `A_i={U>=i}` means that the ith invocation starts. Assume `A_i` is measurable with respect to `F_(i-1)`. Thus a start is charged before the invocation's new information is inspected. Invocations that are later abandoned or whose outputs are suppressed still count.

Let `C_i` be events measurable with respect to `F_i`. For a constant `a>=0`, assume the conditional bounds

    P(C_i | F_(i-1)) <= 2a(i-1)                    (1)

almost surely. The bound may exceed one, in which case it is simply uninformative. Suppose a declared success event `S` requires at least one event `C_i` at a started invocation:

    S is contained in the union over i>=1 of (A_i intersect C_i).

Then

    P(S) <= min{1, B, 2 sqrt(2a) B}.              (2)

No independence between `U`, success, and the events `C_i` is assumed.

## Proof

Predictability allows the start indicator to be taken outside the conditional expectation:

    P(A_i intersect C_i)
      = E[1_(A_i) P(C_i | F_(i-1))]
      <= 2a(i-1) P(U>=i).                        (3)

Fix an integer `t>=1`. If success occurs and `U<=t`, some started event among the first t invocations must have occurred. A union bound, (3), and Markov's inequality give

    P(S) <= sum_(i=1..t) 2a(i-1) P(U>=i) + P(U>t)
         <= 2a(t-1) B + B/t.                     (4)

Here `sum_(i=1..t) P(U>=i) <= E U` is the usual tail-sum identity. This is the information lost if one replaces the first sum by an unconditional bound proportional to `t^2`.

For `a>0`, put `x=(2a)^(-1/2)` and `t=ceil(x)`. Then `t-1<x` and `1/t<=1/x`, so (4) gives `P(S)<=2 sqrt(2a) B`. This choice also works when `x<1`, in which case `t=1`. If `a=0`, (1) and countable subadditivity give `P(S)=0`. Finally, success requires at least one start, whence `P(S)<=P(U>=1)<=B`. This proves (2).

## Why the conditional hypothesis matters

A bound only on the probability of any event in the first t positions is insufficient. For example, take `a=1/128` and a Bernoulli variable `V` with `P(V=1)=1/64`. Let `C_2={V=1}`, all other `C_i` be empty, and `U=2V`. Let success be `{V=1}`. The unconditional bound

    P(some C_i with i<=t) <= a t(t-1)

holds for every integer `t>=1`. Nevertheless, `P(S)=1/64` and `B=1/32`, whereas `2 sqrt(2a) B=1/128`. If `V` is included in the initial information, the starts are predictable but the conditional bound (1) fails. The failure is therefore exactly the missing conditional hypothesis, not an exception to the theorem.

In the reviewed latent-tape model, the pre-invocation filtration contains controller randomness and the full earlier tapes. A decision to start the next invocation depends only on that information. A later private stopping decision cannot undo a start that was already charged. The same reasoning covers a controller that stalls: whether another invocation ever starts is a measurable event, although no algorithm is required to decide it in finite time. Conditional event bounds must hold for this enlarged filtration, not merely for a smaller public history.

Counting only completed, accepted, or retained invocations generally loses predictability. Nor does this observation justify treating privately selected outputs as retaining an unchanged conditional root distribution. Those are separate statements requiring separate hypotheses.

ROOT derived this sharpening during a non-operational correctness review. Two agents checked the conditional-expectation step, integer rounding, and filtration assumptions before this note was written. This is an ordinary mathematical argument, not formal verification. No sampling instance, software execution of the reviewed procedure, or new capability-development task was performed. The existing proofs and their correction histories are unchanged.
