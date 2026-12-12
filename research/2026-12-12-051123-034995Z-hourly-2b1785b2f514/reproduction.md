# Reproducing the recycled-prime pilot

Use Python with SymPy and an executable named `gp` from PARI/GP on the path. The original run used CPython 3.14.6, SymPy 1.14.0, and PARI/GP 2.17.4. From this directory, invoke the following command using a new output directory.

```sh
python3 -B reproduce.py /tmp/recycled-anchor-reproduction
```

The driver verifies the five pre-run SHA-256 pins, repeats every arm under the original 180-second per-job cap, compares the 16 mathematical outputs byte for byte, and compares both arithmetic audit outputs. Runtime fields in `status.json` are local measurements. A slow machine can reach a cap, which the driver reports as a mismatch.

The original primary outputs retain all offsets, including the rejected candidates. The archived `paired_forms.py` and `paired_verify.py` are unchanged implementations from the [preceding Hensel-complement comparison](https://github.com/sashakolpakov/wimmelbilder/tree/1454730bba45a097b76b591940684e50777760ed/research/2026-12-12-045143-039719Z-hourly-36c118ca54d9). This pilot calls the first file's word arithmetic and the second file's PARI arithmetic. The primary, replay, and row-span check use only the supplied public integers and companion records. The word comparison and the row-lattice saturation check were prespecified. The row-span explanation of the collision totals was performed after the runs.
