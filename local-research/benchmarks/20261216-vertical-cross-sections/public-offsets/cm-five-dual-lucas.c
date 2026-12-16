/* V_e(c0+c1*s) modulo n, with s^2=-80. Input and output integers use hexadecimal. */
#include <gmp.h>
#include <stdio.h>
#include <time.h>

typedef struct { mpz_t re, im; } quad;
static void init(quad *a) { mpz_inits(a->re, a->im, NULL); }
static void clear(quad *a) { mpz_clears(a->re, a->im, NULL); }
static void swap(quad *a, quad *b) { mpz_swap(a->re,b->re); mpz_swap(a->im,b->im); }

int main(void) {
    mpz_t n,exponent,tmp;
    mpz_inits(n,exponent,tmp,NULL);
    quad z,a,b,mid,sq;
    init(&z); init(&a); init(&b); init(&mid); init(&sq);
    if (gmp_scanf("%Zx %Zx %Zx %Zx", n,exponent,z.re,z.im)!=4) return 2;
    if (mpz_sgn(n)<=0 || mpz_sgn(exponent)<0) return 2;
    clock_t started=clock();
    mpz_set_ui(a.re,2); mpz_set_ui(a.im,0);
    mpz_set(b.re,z.re); mpz_set(b.im,z.im);
    for (size_t index=mpz_sizeinbase(exponent,2);index-->0;) {
        /* V_{2k+1}=V_k V_{k+1}-V_1. */
        mpz_mul(mid.re,a.re,b.re);
        mpz_mul(tmp,a.im,b.im); mpz_submul_ui(mid.re,tmp,80);
        mpz_sub(mid.re,mid.re,z.re); mpz_mod(mid.re,mid.re,n);
        mpz_mul(mid.im,a.re,b.im); mpz_addmul(mid.im,a.im,b.re);
        mpz_sub(mid.im,mid.im,z.im); mpz_mod(mid.im,mid.im,n);
        int bit=mpz_tstbit(exponent,index);
        const quad *arg=bit?&b:&a;
        /* V_{2k}=V_k^2-2, and similarly at k+1. */
        mpz_mul(sq.re,arg->re,arg->re);
        mpz_mul(tmp,arg->im,arg->im); mpz_submul_ui(sq.re,tmp,80);
        mpz_sub_ui(sq.re,sq.re,2); mpz_mod(sq.re,sq.re,n);
        mpz_mul(sq.im,arg->re,arg->im); mpz_mul_2exp(sq.im,sq.im,1); mpz_mod(sq.im,sq.im,n);
        if (bit) { swap(&a,&mid); swap(&b,&sq); }
        else { swap(&a,&sq); swap(&b,&mid); }
    }
    gmp_printf("%Zx %Zx ",a.re,a.im);
    printf("%.9f\n",(double)(clock()-started)/CLOCKS_PER_SEC);
    clear(&z);clear(&a);clear(&b);clear(&mid);clear(&sq);
    mpz_clears(n,exponent,tmp,NULL);
    return 0;
}

