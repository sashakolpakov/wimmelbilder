# Reproducing the long-prefix arithmetic checks

Run this command from the evidence directory with Python 3 and mpmath.

~~~sh
python3 check.py > replay.json
cmp replay.json results.json
~~~

The protocol covers complete local residue means, conditional-class hashing and Walsh amplitudes, and subproduct residual moments. The small finite examples can be reconstructed from the checked code and output. The large-height prime-population estimate in the manuscript is an application of the cited analytic theorem.

The separate norm-sampler subdirectory contains its own protocol, Python script and output for eight exact gcd-enumeration tests of the nonnegative observation. Run its script with Python 3; this extension was tested after the primary long-prefix protocol.
