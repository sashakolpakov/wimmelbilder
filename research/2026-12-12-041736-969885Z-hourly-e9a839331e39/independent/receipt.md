# Independent replay of the prospective all-sheet conic holdout

The replay takes the four public moduli as its only acquisition inputs. It repeats the lower and upper scans in PARI/GP using BPSW screening followed by isprime on every surviving tested prime position, and Kronecker symbols for the color decisions. For each retained channel it obtains auxiliary roots by prime-field square roots and CRT. Integer Gram matrices, a unimodular qflllgram reduction and robust qfminim with 256 decimal digits enumerate each complete norm ball. Every returned point is tested with exact integer arithmetic. The primary results are read only by the later comparison program.

All 804,742 lower and 81,234 upper candidate statuses and all stopping points agree. The 27 returned rectangles comprise 13, 3, 10, 1 by increasing input size. Their 756 rooted lattice enumerations across 108 channels agree on every primitive coordinate pair, positive denominator, native root and comparison gcd. At the smaller cutoff the primary counts are 4, 0, 0, 0 hit rectangles; doubling the cutoff gives 6, 1, 0, 0. The two larger inputs had zero listed points at either cutoff. A separate post-run check recomputed the fixture hash arithmetic and verified the selected test primes by elementary trial division.

An initial verification run used PARI's default 8 MB stack and overflowed while serializing some candidate status arrays. The re-run allocated 128 MB at startup. All prescribed candidate ranges, stopping rules, precision used for norm enumeration and denominator cutoffs were unchanged.

## Reproduce

Use Python 3 and PARI/GP on PATH. Run verify.py with the four numerical moduli in order and save stdout as the independent results.json. Run compare.py with three positional arguments: the new independent results.json, the primary results.json, and the frozen protocol.txt. It emits comparison.json. The comparison checks the protocol pin, the hash-derived moduli, each trace byte, all helper roots, all primitive coordinates and gcds, and the published summaries.

- verify.py: 6471 bytes, SHA-256 c24864b02a21db29b8d6a8b1d87a16ff8bb3d3de0b34748540ca9ea9dfff51de
- results.json: 205129 bytes, SHA-256 5ed3125bee53e1ecf71b99a4942d73bf736e7d35a14cf0f47d00f9fd6cfeae08
- compare.py: 6216 bytes, SHA-256 6da8734e0f5e2c94af4c22631af3e1cb4cec9802bc7f4f3ecd176c646fa4b4a0
- comparison.json: 3465 bytes, SHA-256 66d1ea04115bc348f5e26ef817d762ca5acef0d628fd8221cdb0d4da1725c98e
