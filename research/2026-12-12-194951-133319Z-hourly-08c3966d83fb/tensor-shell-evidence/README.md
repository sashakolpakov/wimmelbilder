# Replaying the binary tensor controls

Use Python 3.10 or later with the standard library. From this directory run

~~~sh
python3 -B check.py
python3 -B connectivity_check.py
python3 -B native_check.py
~~~

Compare the outputs with `results.json`, `connectivity-results.json`, and `native-results.json`, respectively. The three protocols define separate scopes. The connectivity construction was suggested during independent review of the stationary repair.

`tensor_masks.py` implements the stopped graph and stationary-repair mask generators. `native_tensor.py` supplies an end-to-end exact reference using only the public modulus, shifts, twists, degrees, and random bits. Example with one ordinary and one binary-degree report on a shared address:

~~~python
from native_tensor import sample_tensor

reports = sample_tensor(
    1022117,
    [0, 1, 2, 3],
    [([1, -1, -1, 1], 2), ([-1, 1, -1, 1], 2**1024 + 1)],
)
~~~

The executable expects an odd composite and pairwise unit shift differences. A failed separation check discloses its gcd. It uses gated direct trial and field enumeration to make the production interface inspectable. The manuscript's uniform asymptotic estimate uses the [fast least-prime parity construction](https://github.com/sashakolpakov/wimmelbilder/blob/97e0d20f151089f7c52767c0c8852fb162382791/research/2026-12-12-190536-558699Z-hourly-e51adf20e32e/exact-character-observations-at-the-least-prime-divisor.md). Known factors are used only to grade the small native laws. Seeded draws at the 92-bit modulus exercise the public gate, with all eight calls resolved by its reference branch.
