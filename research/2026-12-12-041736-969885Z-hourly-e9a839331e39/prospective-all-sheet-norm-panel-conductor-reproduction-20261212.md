# Independent publication review of the prospective four-modulus study

I read the 6,646-byte source all-sheet-norm-conics-on-a-prospective-four-modulus-panel.md, SHA-256 54ef5190a63de608419f6ff9f88468f234d875c5b616b56c477538c545140251, the predeclared protocol and the independent receipt. I checked all 14 files named in evidence-index.json against their sizes and full SHA-256 digests.

Starting in a fresh directory with the scripts and protocol, I regenerated the modulus-only file and separate verification key, then ran the primary acquisition and independent PARI/GP acquisition. Only the late verification stage read both results. The two primary outputs and two independent outputs matched their original bytes. Together the traces account for 804,742 lower candidates and 81,234 upper candidates. At the smaller threshold the four inputs supplied 4, 0, 0 and 0 hit rectangles. At the larger threshold they supplied 6, 1, 0 and 0. The ten 40-bit rectangles and one 48-bit rectangle have no listed points at either bound. The 48-bit lower and all six of its upper searches used their entire search caps. The 32-bit lower search also used its entire cap.

The selected historical 4087 example is outside this panel. Its 27 prospective rectangles arise from four fixed inputs and 18 productive lower rows, and the two cutoff tests use nested subsets of the same point lists. Neither the rectangle counts nor the two thresholds furnish independent estimates of an all-input incidence rate. The distinct two-sign solver checks archived in the solver directory are implementation tests with their own inputs and limits.

The primary/in-de-pend-ent status and coordinate checks and the manuscript tables pass. Full byte digests for this fresh run appear in publication-replay.json.
