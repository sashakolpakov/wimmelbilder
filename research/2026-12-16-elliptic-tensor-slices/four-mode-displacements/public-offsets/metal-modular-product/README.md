# Exact 928-bit modular multiplication on Apple Metal

## End-to-end curve benchmark

Increasing the bound to 2,047 gave the GPU more arithmetic per seed. On a separately scheduled batch of 32 seeds on the same hard modulus, the one-worker CPU path took 48.73 seconds and the hybrid took 28.15 seconds, a measured factor of 1.73 in this paired run. All 64 projective triples and complete worker rows matched, including every divisor check. The active GPU time for both scalars across all seeds was 17.35 seconds. These are single-machine wall times on a shared host. [Heavier-clock receipt](clock-batch-2047-result.json)

The [32-seed trial](clock-batch-result.json) compared two paths from the first 928-bit hard-control decimal to a divisor check. Metal performed the two initial scalars, then the original worker completed the linked and single-curve tests on the CPU. Both paths produced identical projective triples on all 64 points. Each tested 524,288 linked cells and returned zero divisors. Elapsed time on this shared machine was 17.50 seconds with one CPU worker and 17.06 seconds with Metal and one CPU worker, in one paired trial. The [single-seed replay](clock-result.json) took 0.59 and 2.72 seconds respectively. Each implementation used the same clock and seed inputs.

The [Linux pilot supervisor](a6000-pilot.py) schedules its CPU reference and one- or two-GPU runs within ten minutes, records each completed measurement and compares the row fingerprints. It uses the CUDA driver to load the included PTX through CuPy. It requires Python with NumPy, python-flint and a compatible CuPy installation, and two visible A6000s. Invoke it with a new result directory. The [recovery index](../gpu-pilot-recovery.md) identifies the packaged files and validation results.

An Apple M5 computed 32,768 ordinary modular products for the 928-bit generated control `matched-hard-0` in **15.11 ms** per batch, including allocation, copies, dispatch, synchronization and readback. On the same shuffled pairs, native single-threaded FLINT took 91.89 ms wall and 23.21 ms active CPU time. Wall-time speedup was **6.08×** on this heavily contended host. Comparing FLINT's active CPU time with the full GPU elapsed time gives **1.54×**. The experiment measures independent products; fraction of elliptic-curve runtime spent in such batches remains a separate measurement. [Timing receipt and raw repeats](result.json)

| Products per launch | FLINT wall ms | FLINT active ms | Metal end-to-end ms | GPU command ms | Wall-time speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 0.108 | 0.106 | 1.038 | 0.669 | 0.10× |
| 4,096 | 3.166 | 3.159 | 2.241 | 1.579 | 1.41× |
| 32,768 | 91.893 | 23.205 | 15.114 | 8.103 | 6.08× |

Each entry is the median of eight retained rounds after one warmup, alternating CPU-first and GPU-first. At the largest size FLINT wall times ranged from 23.88 to 151.09 ms and Metal wall times from 10.05 to 59.26 ms. All three sizes used the same fixed shuffled pool. It contains 828 constructed boundary cases, including zero, one, the largest residues, alternating words and powers of the limb radix plus or minus one. Every result byte in each round agreed with Python's integer product and FLINT. The largest batch contains 32,761 distinct pairs.

The GPU uses 58 radix-65,536 limbs and two Montgomery multiplications to convert ordinary input to ordinary output. FLINT 3.6.0 imports the same 120-byte operands and exports the result at the same width. The GPU uses fresh shared-memory buffers on each launch. The timings include copying from host input arrays and copying the answer back. Reference generation, compilation and output checking are priced separately from execution. [Metal kernel](mul.metal) · [Objective-C host and FLINT comparison](bench.m)

The first observed runtime Metal library and pipeline creation took 67.5 ms and 214.2 ms in the pilot. In the retained run they took 1.39 ms and 1.84 ms with a warm driver cache. The host program compiled and linked in 1.90 s. The local standalone Metal compiler was absent; the program compiles its shader through the Metal runtime. The benchmark used one Metal command for the entire batch.

For a replay, make a writable scratch copy of this directory. Use Python with python-flint, a macOS host with Metal, Xcode command line tools, and `pkg-config` configured for FLINT. Pass the public 928-bit decimal on standard input. The program writes operand and reference files in the scratch copy. [Reproduction driver](replay.py)

```sh
python3 replay.py < matched-hard-0.txt > repeat.json
```
