# Independent scalar-identity review

December 12, 2026. **PASS on the stated rough odd composite domain.** The protocol was saved before running the new standard-library checker. It generates every atom from the original two physical floor formulas, not from a triangular-law simulator.

For the unpadded modulus, put `s=(p-1)/2`. The exact representation has `A=2W+pT mod n`, with T uniform modulo q independently of W. Reflection of the two independent interval coordinates gives `W -> -1-W`, preserving its law. Consequently `Z=A+1` is symmetric under negation. Its residue cannot be zero: `2W+1` is an odd integer of absolute value less than p. Thus the positive half of Z has mass one half. The atom `Z=1`, equivalently `A=0`, requires `W=0` and `T=0 mod q`. Since `Pr(W=0)=1/s`, its mass is `1/(qs)=2p/[n(p-1)]`. Removing this atom proves the first displayed interval formula.

For the commensurate pad `C=n`, `M=nC`, let `T=-D mod(qC)` and `v=T mod C`. Conditional on v, write `T=v+Cj`, where j is uniform on `0,...,q-1` and independent of W. In the specified range `1<=v<=(C-3)/2`, the offset `pv+2W` lies strictly between zero and `pC/2`. Hence `A=pCj+(pv+2W)` has no wrap and lies below `M/2` precisely for `j=0,...,(q-1)/2`. This gives `(q+1)/(2q)` for each W separately. The displayed identity `B=nT mod M=nv` makes the admission physically observable. All reasoning is unchanged at repeated native powers; primality of q is not used.

The 13 fixed native fixtures were `25,35,49,55,77,125,143,175,221,245,323,343,385`. Results:

- 5,308 original unpadded common-rank atoms; every complete Z histogram was symmetric with no zero mass, and both exact scalar probabilities matched.
- 1,410,588 original commensurate padded common-rank atoms; both pointwise physical identities matched on every atom.
- 5,834 nonempty `(v,W)` fibers; each had exactly the claimed conditional half probability. Admission probabilities and aggregate conditional probabilities also matched.

`results.json` retains the full hit counts and denominators and their reduced rational values for every fixture. The least-prime factors are grading information only. These checks do not implement a fine scalar supplier or an all-input factoring algorithm.

Replay from this directory:

```sh
python3 -B check.py > replay-results.json
cmp results.json replay-results.json
```

Pins:

- `protocol.md`: `b36b50e3dd1a67f2190fcb0485e73c015287615f7d326bfb35b0dabb16ea6c3c`
- `check.py`: `e5166408b613a7a1dc21f66db4103420a769bdda692f709f15b8bded421eee5c`
- `results.json`: `465d6cda6eeede461f58402830562866e2deb2a77134432546f4ea5db668425b`

The entire evidence folder is public-clear. No manuscript or Git state was changed.
