# The divisor relation lattice of translated quadratics

The matching Markdown, TeX and PDF files use the stem 'the-divisor-relation-lattice-of-translated-quadratics'. The TeX file builds independently with pdfLaTeX. The optional build.py regenerates the TeX from Markdown with Pandoc, compiles it with latexmk, checks extracted text with pypdf, and runs Ghostscript over every page.

To replay the deterministic lattice controls from this directory, use the following command.

~~~~sh
python3 -B check.py | cmp - results.json
~~~~

The mathematical protocol is in protocol.md. All sparse gcd extractions use the public support and modulus. The finite reference checks use the written prime factors to grade divisor orders and construct the comparison list. The bounds in the Fourier check use floating point and the divisor, shortest-vector and anchored-completion checks use exact integers.

The earlier complete and interval Fourier energy calculation for the idempotent harmonic is archived in [Direct Fourier band sums for idempotent harmonics](https://github.com/sashakolpakov/wimmelbilder/blob/f076574cbbd42eb29fbbc38d0c4a7358eaa0a0ee/research/2026-12-13-000310-444674Z-hourly-c3ad690a3864/direct-fourier-band-sums-for-idempotent-harmonics.md).
