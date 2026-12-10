// Fixed-width CPU/GPU experiment: aggregate the same period for many random bases.
// Products use unsigned 64-bit arithmetic; N is limited to 32 bits to avoid overflow.
#include <cuda_runtime.h>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
using U=unsigned long long;
#define CHECK(x) do { cudaError_t e=(x); if(e!=cudaSuccess) { std::fprintf(stderr,"%s: %s\n",#x,cudaGetErrorString(e)); return 1; } } while(0)

__host__ __device__ U mix(U x) {
 x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
 x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);
}
__host__ __device__ U gcd_u(U a,U b) { while(b) { U r=a%b; a=b; b=r; } return a; }
__host__ __device__ U modpow(U a,unsigned e,U n) {
 U r=1; while(e) { if(e&1) r=(r*a)%n; e>>=1; if(e) a=(a*a)%n; } return r;
}
__host__ __device__ U base_for(U seed,U i,U n) {
 U bound=n-1, threshold=(0ULL-bound)%bound, x=mix(seed+i);
 while(x<threshold) x=mix(x);
 return x%bound+1;
}
__host__ __device__ int one(U n,U a,const unsigned *powers,int count,U *factor) {
 U g=gcd_u(a,n);
 if(g>1 && g<n) { *factor=g; return 0; }
 U x=a%n;
 for(int j=0;j<count;++j) x=modpow(x,powers[j],n);
 g=gcd_u((x+n-1)%n,n);
 if(g>1 && g<n) { *factor=g; return 0; }
 return g==n?1:2;
}
__global__ void kernel(U n,U samples,U seed,const unsigned *powers,int count,U *counts,U *found) {
 U i=(U)blockDim.x*blockIdx.x+threadIdx.x, stride=(U)blockDim.x*gridDim.x;
 U local[3]={0,0,0}, f=0;
 for(;i<samples;i+=stride) { U factor=0; int c=one(n,base_for(seed,i,n),powers,count,&factor); ++local[c]; if(factor && !f)f=factor; }
 for(int k=0;k<3;++k) if(local[k]) atomicAdd(counts+k,local[k]);
 if(f) atomicCAS(found,0ULL,f);
}
bool parse(const char *s,U& v) {
 if(!*s || *s=='-') return false;
 errno=0; char *end; v=std::strtoull(s,&end,10); return !errno && !*end;
}
int main(int argc,char **argv) {
 U n,bound,samples,seed;
 if(argc!=6 || (std::strcmp(argv[1],"cpu") && std::strcmp(argv[1],"gpu")) ||
    !parse(argv[2],n) || !parse(argv[3],bound) || !parse(argv[4],samples) || !parse(argv[5],seed) ||
    n<4 || n>4294967295ULL || bound<2 || bound>100000 || samples<1 || samples>1000000000ULL) {
  std::fprintf(stderr,"usage: %s cpu|gpu N(4..2^32-1) B(2..100000) samples(1..1e9) seed\n",argv[0]); return 2;
 }
 auto start=std::chrono::steady_clock::now();
 std::vector<char> prime(bound+1,1); prime[0]=prime[1]=0;
 for(U p=2;p*p<=bound;++p) if(prime[p]) for(U j=p*p;j<=bound;j+=p) prime[j]=0;
 std::vector<unsigned> powers;
 for(U p=2;p<=bound;++p) if(prime[p]) { U power=p; while(power<=bound/p) power*=p; powers.push_back((unsigned)power); }
 U counts[3]={0,0,0},found=0;
 if(!std::strcmp(argv[1],"cpu")) {
  for(U i=0;i<samples;++i) { U factor=0; int c=one(n,base_for(seed,i,n),powers.data(),(int)powers.size(),&factor); ++counts[c]; if(factor && !found) found=factor; }
 } else {
  unsigned *device_powers=nullptr; U *device_counts=nullptr,*device_found=nullptr;
  CHECK(cudaMalloc(&device_powers,powers.size()*sizeof(unsigned))); CHECK(cudaMalloc(&device_counts,3*sizeof(U))); CHECK(cudaMalloc(&device_found,sizeof(U)));
  CHECK(cudaMemcpy(device_powers,powers.data(),powers.size()*sizeof(unsigned),cudaMemcpyHostToDevice));
  CHECK(cudaMemset(device_counts,0,3*sizeof(U))); CHECK(cudaMemset(device_found,0,sizeof(U)));
  int blocks=(int)((samples+255)/256); if(blocks>4096)blocks=4096;
  kernel<<<blocks,256>>>(n,samples,seed,device_powers,(int)powers.size(),device_counts,device_found);
  CHECK(cudaGetLastError()); CHECK(cudaMemcpy(counts,device_counts,3*sizeof(U),cudaMemcpyDeviceToHost));
  CHECK(cudaMemcpy(&found,device_found,sizeof(U),cudaMemcpyDeviceToHost));
  CHECK(cudaFree(device_powers)); CHECK(cudaFree(device_counts)); CHECK(cudaFree(device_found));
 }
 double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
 bool verified=found>1 && found<n && n%found==0;
 std::printf("mode=%s N=%llu B=%llu samples=%llu seed=%llu factor_hits=%llu collisions=%llu misses=%llu found_factor=%llu verified=%d seconds=%.6f\n",argv[1],n,bound,samples,seed,counts[0],counts[1],counts[2],found,(int)verified,seconds);
 return (counts[0]+counts[1]+counts[2]==samples && (!found || verified))?0:1;
}
