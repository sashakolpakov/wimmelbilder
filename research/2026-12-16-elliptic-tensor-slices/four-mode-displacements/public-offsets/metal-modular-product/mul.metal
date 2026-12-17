#include <metal_stdlib>
using namespace metal;

constant uint N = 58;
constant uint mask = 65535;

// Coarsely integrated operand scanning in radix 2^16. Each inner sum fits uint.
inline void mont(thread uint *result, thread const uint *a, thread const uint *b,
                 constant ushort *config) {
    uint t[59] = {};
    for (uint i=0; i<N; i++) {
        uint carry=0;
        for (uint j=0; j<N; j++) {
            uint v=t[j]+a[j]*b[i]+carry;
            t[j]=v & mask;
            carry=v>>16;
        }
        t[N]+=carry;
        uint m=(t[0]*uint(config[2*N])) & mask;
        carry=0;
        for (uint j=0; j<N; j++) {
            uint v=t[j]+m*uint(config[j])+carry;
            if (j) t[j-1]=v & mask;
            carry=v>>16;
        }
        uint end=t[N]+carry;
        t[N-1]=end & mask;
        t[N]=end>>16;
    }
    uint borrow=0;
    for (uint j=0; j<N; j++) {
        uint k=uint(config[j])+borrow;
        result[j]=(t[j]-k) & mask;
        borrow=t[j]<k;
    }
    if (t[N]<borrow)
        for (uint j=0; j<N; j++) result[j]=t[j];
}

kernel void modular_product(device const ushort *left [[buffer(0)]],
                            device const ushort *right [[buffer(1)]],
                            constant ushort *config [[buffer(2)]],
                            device ushort *output [[buffer(3)]],
                            uint index [[thread_position_in_grid]]) {
    uint a[58], b[58], rr[58], am[58], product[58];
    uint start=index*60;
    for (uint j=0; j<N; j++) {
        a[j]=left[start+j]; b[j]=right[start+j]; rr[j]=config[N+j];
    }
    mont(am,a,rr,config);     // canonical a -> Montgomery
    mont(product,am,b,config); // canonical output = a*b mod n
    for (uint j=0; j<N; j++) output[start+j]=ushort(product[j]);
    output[start+58]=0; output[start+59]=0;
}
