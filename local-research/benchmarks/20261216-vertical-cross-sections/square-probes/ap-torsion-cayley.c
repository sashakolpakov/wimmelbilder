/* Compute (x+i)^E and classify its four projective endpoint directions. */
#include <gmp.h>
#include <stdio.h>
#include <time.h>

static void output_gcd(const mpz_t value, const mpz_t modulus, mpz_t scratch) {
    mpz_gcd(scratch, value, modulus);
    gmp_printf("%Zx ",scratch);
}

int main(void) {
    mpz_t n,x,e,a,b,c,d,t;
    mpz_inits(n,x,e,a,b,c,d,t,NULL);
    if (gmp_scanf("%Zx %Zx %Zx",n,x,e)!=3) return 1;
    clock_t start=clock();
    output_gcd(x,n,t);
    mpz_sub_ui(c,x,1); output_gcd(c,n,t);
    mpz_add_ui(c,x,1); output_gcd(c,n,t);
    mpz_mul(c,x,x); mpz_add_ui(c,c,1); output_gcd(c,n,t);

    mpz_set_ui(a,1); mpz_set_ui(b,0);
    for (size_t i=mpz_sizeinbase(e,2); i-->0;) {
        mpz_add(c,a,b); mpz_sub(d,a,b);
        mpz_mul(c,c,d); mpz_mul(d,a,b); mpz_mul_2exp(d,d,1);
        mpz_mod(a,c,n); mpz_mod(b,d,n);
        if (mpz_tstbit(e,i)) {
            mpz_mul(c,a,x); mpz_sub(c,c,b);
            mpz_mul(d,b,x); mpz_add(d,d,a);
            mpz_mod(a,c,n); mpz_mod(b,d,n);
        }
    }
    output_gcd(b,n,t); output_gcd(a,n,t);
    mpz_sub(c,a,b); output_gcd(c,n,t);
    mpz_add(c,a,b); output_gcd(c,n,t);
    printf("%.9f\n",(double)(clock()-start)/CLOCKS_PER_SEC);
    mpz_clears(n,x,e,a,b,c,d,t,NULL);
    return 0;
}
