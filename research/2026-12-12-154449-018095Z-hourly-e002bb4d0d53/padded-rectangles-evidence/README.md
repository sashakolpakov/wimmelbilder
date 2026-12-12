# Replaying the rectangular report controls

Use Python 3 and the LattE integrale count executable. All commands below run from this directory. The copy of shared_gap.py is the unchanged, archived native counting backend. Set LATTE_COUNT to the full executable path.

```sh
python3 -B check.py . "$LATTE_COUNT" | cmp - results.json
python3 -B line-audit/check.py | cmp - line-audit/results.json
python3 -B large-native/check.py "$LATTE_COUNT" | cmp - large-native/results.json
```

The primary output records five direct integer-rank fixtures, the public reference decision on a 239-bit semiprime, and a separately supplied planted frame. The independent large-native comparison uses known factors for its native endpoints and aligned frames. It checks exact counts in both directions and does not perform a search for the factors.
