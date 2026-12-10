// Exact small-integer consecutive-offset correlations on one CPU or CUDA GPU.
#include <cuda_runtime.h>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using U=unsigned long long;
#define CHECK(x) do { cudaError_t e=(x); if(e!=cudaSuccess) { std::fprintf(stderr,"%s: %s\n",#x,cudaGetErrorString(e)); return 1; } } while(0)

__host__ __device__ U gcd_u(U a,U b) { while(b) { U r=a%b; a=b; b=r; } return a; }
__host__ __device__ bool good(U x,U n,int d) {
    for(int j=0;j<d;++j) if(gcd_u(x+(U)j,n)!=1) return false;
    return true;
}
__global__ void sum(U n,int d,U *output) {
    U i=(U)blockDim.x*blockIdx.x+threadIdx.x;
    U stride=(U)blockDim.x*gridDim.x;
    U count=0;
    for(;i<n;i+=stride) count+=good(i,n,d);
    if(count) atomicAdd(output,count);
}
bool parse(const char *s,U& v) {
    if(!*s || *s=='-') return false;
    errno=0; char *end; v=std::strtoull(s,&end,10); return !errno && !*end;
}
int main(int argc,char **argv) {
    U n,dim;
    if(argc!=4 || (std::strcmp(argv[1],"cpu") && std::strcmp(argv[1],"gpu")) ||
       !parse(argv[2],n) || !parse(argv[3],dim) || n<2 || n>1000000000ULL || dim<1 || dim>16) {
        std::fprintf(stderr,"usage: %s cpu|gpu N(2..1e9) dimension(1..16)\n",argv[0]); return 2;
    }
    auto t=std::chrono::steady_clock::now(); U count=0;
    if(!std::strcmp(argv[1],"cpu")) {
        for(U x=0;x<n;++x) count+=good(x,n,(int)dim);
    } else {
        U *out=nullptr; CHECK(cudaMalloc(&out,sizeof(U))); CHECK(cudaMemset(out,0,sizeof(U)));
        int blocks=(int)((n+255)/256); if(blocks>4096) blocks=4096;
        sum<<<blocks,256>>>(n,(int)dim,out); CHECK(cudaGetLastError());
        CHECK(cudaMemcpy(&count,out,sizeof(U),cudaMemcpyDeviceToHost)); CHECK(cudaFree(out));
    }
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
    std::printf("mode=%s N=%llu dimension=%llu count=%llu samples=%llu seconds=%.6f\n",argv[1],n,dim,count,n,seconds);
    return 0;
}
