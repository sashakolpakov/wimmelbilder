#define __device__ __attribute__((device))
#define __global__ __attribute__((global))
#define __forceinline__ inline __attribute__((always_inline))
struct sreg {unsigned x;};
extern "C" __device__ unsigned clock_tid() asm("llvm.nvvm.read.ptx.sreg.tid.x");
extern "C" __device__ unsigned clock_bidx() asm("llvm.nvvm.read.ptx.sreg.ctaid.x");
extern "C" __device__ unsigned clock_bdim() asm("llvm.nvvm.read.ptx.sreg.ntid.x");
#define threadIdx (sreg{clock_tid()})
#define blockIdx (sreg{clock_bidx()})
#define blockDim (sreg{clock_bdim()})
