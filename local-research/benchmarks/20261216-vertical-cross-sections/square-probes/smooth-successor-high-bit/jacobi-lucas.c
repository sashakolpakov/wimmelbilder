/* V_E(t) for the separate preselected Lucas trace, in the shared hex protocol. */
#include <gmp.h>
#include <stdio.h>
#include <time.h>

int main(void) {
    mpz_t n,t,e,v,w,mixed,square,g;
    mpz_inits(n,t,e,v,w,mixed,square,g,NULL);
    if (gmp_scanf("%Zx %Zx %Zx",n,t,e)!=3) return 1;
    clock_t start=clock();
    mpz_set_ui(v,2); mpz_set(w,t);
    for (size_t i=mpz_sizeinbase(e,2);i-->0;) {
        mpz_mul(mixed,v,w); mpz_sub(mixed,mixed,t); mpz_mod(mixed,mixed,n);
        if (mpz_tstbit(e,i)) {
            mpz_mul(square,w,w); mpz_sub_ui(square,square,2); mpz_mod(square,square,n);
            mpz_swap(v,mixed); mpz_swap(w,square);
        } else {
            mpz_mul(square,v,v); mpz_sub_ui(square,square,2); mpz_mod(square,square,n);
            mpz_swap(w,mixed); mpz_swap(v,square);
        }
    }
    mpz_gcd(g,v,n);
    gmp_printf("%Zx %Zx ",v,g);
    printf("%.9f\n",(double)(clock()-start)/CLOCKS_PER_SEC);
    mpz_clears(n,t,e,v,w,mixed,square,g,NULL);
    return 0;
}
