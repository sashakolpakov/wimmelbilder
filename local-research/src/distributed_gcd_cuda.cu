// CUDA toy benchmark: exact CPU/GPU agreement for one deterministic sample stream.
#include <cuda_runtime.h>
#include <chrono>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

#define CHECK(call) do { cudaError_t e = (call); if (e != cudaSuccess) { \
    std::fprintf(stderr, "%s: %s\n", #call, cudaGetErrorString(e)); return 1; } } while (0)

using U = unsigned long long;
__host__ __device__ U mix(U x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
__host__ __device__ U sample(U seed, U i, U n) {
    U bound = n - 1, threshold = (0ULL - bound) % bound;
    U x = mix(seed + i);
    while (x < threshold) x = mix(x);
    return x % bound + 1;
}
__host__ __device__ U gcd(U a, U b) {
    while (b) { U r = a % b; a = b; b = r; }
    return a;
}
__global__ void count_hits(U n, U count, U seed, U *hits) {
    U i = (U)blockIdx.x * blockDim.x + threadIdx.x;
    U stride = (U)blockDim.x * gridDim.x;
    U local = 0;
    for (; i < count; i += stride) {
        U g = gcd(sample(seed, i, n), n);
        local += g > 1 && g < n;
    }
    if (local) atomicAdd(hits, local);
}
bool prime(U x) {
    if (x < 2) return false;
    for (U d = 2; d <= x / d; ++d) if (x % d == 0) return false;
    return true;
}
bool parse(const char *s, U &value) {
    if (!*s || *s == '-') return false;
    char *end; errno = 0; value = std::strtoull(s, &end, 10);
    return !errno && !*end;
}
int main(int argc, char **argv) {
    if (argc != 6 || (std::strcmp(argv[1], "cpu") && std::strcmp(argv[1], "gpu"))) {
        std::fprintf(stderr, "usage: %s cpu|gpu p q samples seed\n", argv[0]); return 2;
    }
    U p, q, count, seed;
    if (!parse(argv[2], p) || !parse(argv[3], q) || !parse(argv[4], count) || !parse(argv[5], seed) ||
        p > 65535 || q > 65535 || p == q || !prime(p) || !prime(q) || !count || count > 1000000000ULL) {
        std::fprintf(stderr, "distinct primes <= 65535 and 1..1000000000 samples required\n"); return 2;
    }
    U n = p * q, hits = 0;
    auto start = std::chrono::steady_clock::now();
    if (!std::strcmp(argv[1], "cpu")) {
        for (U i = 0; i < count; ++i) { U g = gcd(sample(seed, i, n), n); hits += g > 1 && g < n; }
    } else {
        U *device_hits = nullptr;
        CHECK(cudaMalloc(&device_hits, sizeof(U)));
        CHECK(cudaMemset(device_hits, 0, sizeof(U)));
        int blocks = (int)((count + 255) / 256); if (blocks > 4096) blocks = 4096;
        count_hits<<<blocks, 256>>>(n, count, seed, device_hits);
        CHECK(cudaGetLastError());
        CHECK(cudaMemcpy(&hits, device_hits, sizeof(U), cudaMemcpyDeviceToHost));
        CHECK(cudaFree(device_hits));
    }
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("mode=%s N=%llu samples=%llu seed=%llu hits=%llu seconds=%.6f rate=%.3f million/s\n", argv[1], n, count, seed, hits, seconds, count / seconds / 1e6);
    return 0;
}
