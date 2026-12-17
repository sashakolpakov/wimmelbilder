// The same 58-limb arithmetic compiles as a CUDA kernel or a host reference.
#ifdef CLOCK_EMULATE
#define LOCAL inline
#else
#define LOCAL __device__ __forceinline__
#endif

typedef unsigned int word;
typedef unsigned short limb;
static const int width = 58;
static const word mask = 65535u;
static_assert(sizeof(word)==4 && sizeof(limb)==2, "requires 16- and 32-bit words");

// All inputs and outputs are canonical Montgomery residues for an odd 928-bit n.
// (2^16-1)^2 + 2(2^16-1) fits exactly in the unsigned inner accumulator.
LOCAL void mont(word *out, const word *a, const word *b, const limb *cfg) {
    word t[width+1] = {};
    for (int i=0; i<width; ++i) {
        word carry=0;
        for (int j=0; j<width; ++j) {
            word v=t[j]+a[j]*b[i]+carry;
            t[j]=v & mask;
            carry=v>>16;
        }
        t[width]+=carry;
        word m=(t[0]*cfg[2*width]) & mask;
        carry=0;
        for (int j=0; j<width; ++j) {
            word v=t[j]+m*cfg[j]+carry;
            if (j) t[j-1]=v & mask;
            carry=v>>16;
        }
        word high=t[width]+carry;
        t[width-1]=high & mask;
        t[width]=high>>16;
    }
    word borrow=0;
    for (int j=0; j<width; ++j) {
        word sub=cfg[j]+borrow;
        out[j]=(t[j]-sub) & mask;
        borrow=t[j]<sub;
    }
    if (t[width]<borrow)
        for (int j=0; j<width; ++j) out[j]=t[j];
}

LOCAL void subtract_mod(word *out, const word *a, const word *b, const limb *cfg) {
    word borrow=0;
    for (int j=0; j<width; ++j) {
        word sub=b[j]+borrow;
        out[j]=(a[j]-sub) & mask;
        borrow=a[j]<sub;
    }
    if (borrow) {
        word carry=0;
        for (int j=0; j<width; ++j) {
            word v=out[j]+cfg[j]+carry;
            out[j]=v & mask;
            carry=v>>16;
        }
    }
}

LOCAL void clock_lane(limb *state, const limb *cfg, const word *instructions, word lo, word hi) {
    word f[8][width], next[8][width], squares[8][width], fourth[width];
    word left[width], right[width], tmp[width];
    for (int k=0; k<width; ++k) {
        for (int j=0; j<8; ++j) f[j][k]=state[j*width+k];
        fourth[k]=state[8*width+k];
    }
    for (word b=lo; b<hi; ++b) {
        word op=instructions[b];
        for (int j=0; j<8; ++j) mont(squares[j],f[j],f[j],cfg);
        for (int j=0; j<8; ++j) {
            int shifted=int(op & 1)+j+3, m=shifted/2;
            if (shifted & 1) {
                mont(tmp,squares[m],f[m],cfg);
                mont(left,f[m+2],tmp,cfg);
                mont(tmp,squares[m+1],f[m+1],cfg);
                mont(right,f[m-1],tmp,cfg);
                if ((((op>>1)+word(m)+1u)&1u)==0) {
                    mont(tmp,left,fourth,cfg);
                    subtract_mod(next[j],tmp,right,cfg);
                } else {
                    mont(tmp,right,fourth,cfg);
                    subtract_mod(next[j],left,tmp,cfg);
                }
            } else {
                mont(left,f[m+2],squares[m-1],cfg);
                mont(right,f[m-2],squares[m+1],cfg);
                subtract_mod(tmp,left,right,cfg);
                mont(next[j],f[m],tmp,cfg);
            }
        }
        for (int j=0; j<8; ++j)
            for (int k=0; k<width; ++k) f[j][k]=next[j][k];
    }
    for (int j=0; j<8; ++j)
        for (int k=0; k<width; ++k) state[j*width+k]=(limb)f[j][k];
}

#ifdef CLOCK_EMULATE
extern "C" void clock_emulate(limb *state, const limb *cfg, const word *ops,
                              word lo, word hi, word lanes) {
    for (word lane=0; lane<lanes; ++lane)
        clock_lane(state+(unsigned long long)lane*9*width,cfg,ops,lo,hi);
}
#else
extern "C" __global__ void clock_step(limb *state, const limb *cfg, const word *ops,
                                     word lo, word hi, word lanes) {
    unsigned long long lane=(unsigned long long)blockIdx.x*blockDim.x+threadIdx.x;
    if (lane<lanes) clock_lane(state+lane*9*width,cfg,ops,lo,hi);
}
#endif
