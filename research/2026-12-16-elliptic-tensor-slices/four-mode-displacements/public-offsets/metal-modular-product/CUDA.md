# Fixed 928-bit clock replay

On the first generated hard control, 32 fresh seeds gave identical complete worker outputs on one CPU worker and the Apple M5 hybrid. The complete batches took 17.50 and 17.06 seconds in one CPU-first measurement. All 64 projective points matched. The 92 Metal commands took 2.247 seconds of device time. No divisor appeared in either run. [Batch receipt](clock-batch-result.json)

The same arithmetic has a CUDA C++ implementation. Each lane advances the eight division-polynomial values for one point. The ninth residue holds the invariant fourth power. Memory is little-endian throughout. Both backends consume the same 58-limb Montgomery state and two-bit clock instructions. A batch of independent curves shares a modulus, clock and instruction stream. Each device writes to a separate output file and the batch driver joins points in the original seed order. [Fixture writer](clock-replay.py) · [Kernel](clock.cu) · [Backend runner](cuda-clock.py)

Use Python with NumPy and python-flint. On the GPU host use CuPy for the installed CUDA platform. The ordinary backend compiles the kernel with NVRTC. The standalone runner also accepts a driver-loaded PTX module. [CuPy runtime kernel compilation](https://docs.cupy.dev/en/stable/reference/generated/cupy.RawKernel.html) · [CuPy module loading](https://docs.cupy.dev/en/stable/reference/generated/cupy.RawModule.html)

From this directory, the first command compares a fresh CPU worker with the portable C++ emulation, and the second reproduces the uneven two-way emulation. Both commands load the generated benchmark's frozen manifest.

```sh
python3 clock-batch.py --backend emulate --workers 1 --bound 255 --start 100008 --count 1
python3 clock-batch.py --backend emulate --devices 0 1 --workers 2 --bound 255 --start 35 --count 3
```

The first replay matched two points and the complete worker row. The second split three input pairs into one pair and two pairs, and matched all six points and three rows after reassembly. The original frozen task also gave byte-identical final state on the Metal device and the CUDA source's CPU emulation. [Fresh seed](cuda-fresh-emulation.json) · [Uneven shards](clock-two-shards-emulated.json) · [Cross-checks and toolchain hashes](cuda-validation.json)

Apple clang's CUDA frontend and LLVM's NVPTX backend generated the checked-in 39,066-byte `sm_86` PTX module. The SHA-256 receipt identifies the exact source and output. The module reserves 6,732 bytes of per-thread local storage before driver compilation. NVIDIA hardware timing and driver-JIT validation remain open. A hardware receipt reports device identity, compilation or load time, host-to-device transfer, timed stream events, readback and final-state SHA-256. [Optional offline compiler](offline-ptx.py) · [Built module](clock-sm86.ptx)
