# Exact conditional temporal-grid controls

Run the registered exact suite with Python 3 and python-flint:

```sh
python3 -B check.py | cmp - results.json
```

The callable `conditional_grid.sample(n,k,x,cuts,semiprime=False,rng=None)` accepts exact rational `x` and strictly increasing rational cuts from zero to one. It returns `(kind,value,ticket,stats)`. For general inputs the kind is `factor` or `label`. The latter label agrees with the ideal conditional grid comparison on the retained ticket; discarding factor returns is not a conditional sampler. With the trusted semiprime flag, verified factors complete the same ticket and the function returns a label. A seeded `random.Random` is optional for replay; live calls use `SystemRandom` by default.

The interface requires `gcd(n,6)=1`. Its grid is `X={sV},Y={(s-1)V}`, `s=(p-1)/2`, and the report concerns `{kY}` before integer rounding. The physical padded-divisor-gap corollary assumes composite native `n` and a padding prime greater than its square root. Inputs divisible by three are rejected, rather than being mislabeled using an abstract `s=1` grid. The standalone perfect-power utility can still be tested on 729 because it only returns an integer factor.

`sample` implements the rational-X kernel and canonical interval partitions. The manuscript separately proves the lazy uniform-real-X and compiled interval-union versions; those interfaces are not implemented here. Reference factors occur only in `check.py`, never as sampler inputs. The checker includes a huge binary harmonic, endpoint equalities, repeated native powers, proper-factor exits and the original-ticket validation. The suite is exact finite arithmetic, not a test of asymptotic work or factor discovery on cryptographic inputs.

The initial registered run and its first replay passed. After them, the input guard was tightened from odd `n` to `gcd(n,6)=1`, removing the unneeded `n%3` label branch to match the manuscript's physical scope. Registered fixtures were already in that domain; the final replay is byte-identical.
