# Weighted multinomial principal-collision controls

The three registrations and results are independent scopes. Run these commands in this directory using Python 3.10 or later; the last two use python-flint with Arb.

~~~sh
python3 -B check.py
python3 -B binary_check.py
python3 -B elliptic_check.py
~~~

The corresponding frozen outputs are `results.json`, `binary-results.json`, and `elliptic-results.json`. `check.py` exhausts small weighted count vectors and their gcds, conditional tails, two small group kernels, and the blind additive search. `binary_check.py` draws complete counts at binary degree by certified dyadic-binomial rejection, evaluates signed group sums over the public modulus, and grades terminal identities separately from earlier arithmetic factors. `elliptic_check.py` searches all short zero-sum coefficient vectors up to radius six. Its planted point choice used known local orders before registration. Its production search receives only the curve, point formula, modulus and radius.

The two elliptic experiments use different third steps. In the binary experiment it is (0,0); in the short-vector experiment it is 13P. These data demonstrate actual factor acquisition on the declared fixtures. They do not establish a success probability on arbitrary semiprimes.
