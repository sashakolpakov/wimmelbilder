# Reproducing the relation-matrix and collision checks

Use Python 3 with SymPy. Set `PANEL` to the local directory containing the eight `panel-*/search.json` files from the paired study. Run these commands from the directory containing this note. [Paired study and public data](https://github.com/sashakolpakov/wimmelbilder/tree/1454730bba45a097b76b591940684e50777760ed/research/2026-12-12-045143-039719Z-hourly-36c118ca54d9)

```sh
python3 matrix_audit.py "$PANEL" > local-matrices.json
cmp local-matrices.json results.json
python3 peeling.py "$PANEL" local-matrices.json > local-membership.json
cmp local-membership.json peel-results.json
```

The archived independent verifier also checks the order-eight example using PARI/GP. It preserves the two directory assignments from the original review. To run it elsewhere, set its `base` to this directory and its `panel` to the paired study directory in a working copy of the script. The independent review records the original script hash and the scope of its checks.
