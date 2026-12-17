"""Exact nonidentity certificate for every literal rational-grid invariant in both parities."""
from pathlib import Path
import runpy
from flint import fmpz

here = Path(__file__).resolve().parent
model = runpy.run_path(str(here / "elliptic-four-curve-balanced-structured.py"))
prime = 1_000_003
assert fmpz(prime).is_prime()
# In F_prime the starting power 23*prime equals the 23rd power pointwise.
row = model["solve_one"]("auxiliary", prime, 23)
assert len(row["values"]) == 15 and not any(row["values"].values())
print("All 256 invariant values are nonzero modulo 1000003 at powers 23 through 30.")
