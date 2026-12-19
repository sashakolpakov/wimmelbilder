# Full certificate transcript

This subrecord supplements the compact `../results.json`. It retains the
complete forms, defining polynomial, discriminant, saturation data and
ideal matrices for three ARSE-100/RSA-100 fields (seeds 0, 1, 2). The
compact record remains the audited summary; this directory does not
replace or modify it.

Files:

- `sampler_full.py` — full-matrix variant of the parent sampler, used
  only by the transcript runner.
- `make_transcript.py` — reruns the three fields and writes
  `transcript.json`.
- `verify_transcript.py` — reads `transcript.json` and recomputes every
  stored object from `F`, the points and the field data. It checks the
  two values `F(P_i)=v_i`, the modular value `F(r,Q)=N(1+2w)`,
  irreducibility modulo two, primitivity, `g`, the discriminant, `T0`,
  the bases `B1,B2,J1,J2`, all four saturated bases, the prime ideal
  `p`, the index identities, the certificate
  `I_i^circ = p (J_i^circ)^2`, coprimality of all saturation indices to
  `T0`, and the saved flags.
- `transcript.json` — retained full data for seeds 0, 1, 2.
- `equal-target-probe.py` — exploratory equal-target (`z_1=z_2`) ratio
  probe; prints whether the naive ratio element is integral.

Run from this directory:

```sh
python3 verify_transcript.py
```

The verifier does not import the sampler. To regenerate the transcript,
run `python3 make_transcript.py`; this overwrites only the local
`transcript.json`.

The three retained fields all pass every check and agree with the compact
`../results.json` fields for seeds 0, 1, 2 on points, `ell`, `delta`,
attempt count, certificate flags, index flags and saturation indices.
Their saturation indices
are `[3307, 162043, 1, 7]`, `[79, 711, 1, 3]`, and
`[1277, 31925, 1, 5]`. The first field shows that saturation can retain
primes from `h_i` not dividing `T0`; the certificate still holds.

A separate equal-target probe (`z_1=z_2`) found that the naive ratio
`eta=(A a_1-b_1 beta)/(A a_2-b_2 beta)` is usually not integral: the
unsatured ideals `I_1` and `I_2` can differ on the `T0`-supported part
even when their saturations agree. Thus the ratio is an `S`-unit after
localizing at `T0`, not automatically a global unit. Extracting an
integral unit requires removing that `T0`-support, which is a genuine
next step and was not attempted here.
