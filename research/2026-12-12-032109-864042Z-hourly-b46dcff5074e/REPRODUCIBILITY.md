# Numerical checks for the conic and norm constructions

Each script writes its mathematical receipt to standard output. The two PARI/GP fixtures use the public modulus 77. One checks all 64 disjoint assignments to three ternary coefficients. The other constructs six atomic primes with one common quotient-square class, and checks the three resulting ordinary conics and three signed conics. These finite computations test the certificates. The expected running time for generating the primes is proved in the coefficient construction. [Pairwise conics](check_pairwise_soluble_conic_panel.json) · [Common class](check_common_native_profile_tag_free_conic.json)

The affine test uses Python with SymPy and an installed PARI/GP executable. It checks 1,088 signed and eight ordinary lifts, including 160 calls with nonzero nilpotent coordinates. The two conductor checks require only Python's standard library. One verifies 184 prescribed-sheet and conductor choices. The other verifies 1,052 continued-fraction calls and a seven-prime conductor obstruction on 276 balanced pairs. [Affine reductions](check_affine_reductions_on_signed_conics.json) · [Fixed conductors](check_fixed_field_pell_conductors.json) · [Arbitrary conductors](check_arbitrary_conductor_pell_windows.json)

```sh
gp -q -f check_pairwise_soluble_conic_panel.gp
gp -q -f check_common_native_profile_tag_free_conic.gp
python3 check_affine_reductions_on_signed_conics.py
python3 check_fixed_field_pell_conductors.py
python3 check_arbitrary_conductor_pell_windows.py
```
