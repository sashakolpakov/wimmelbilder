/* Binary x-coordinate and Lucas ladders. All integer input and output is hexadecimal. */
#include <gmp.h>
#include <stdio.h>
#include <time.h>

typedef struct { mpz_t x, z; } point;
static mpz_t n, x0, expo, a, b, c, d;

static void init(point *p) { mpz_inits(p->x,p->z,NULL); }
static void exchange(point *p, point *q) {
    mpz_swap(p->x,q->x); mpz_swap(p->z,q->z);
}
static void mul(mpz_t out, const mpz_t x, const mpz_t y) {
    mpz_mul(out,x,y); mpz_mod(out,out,n);
}
static void dbl(point *out, const point *p) {
    mul(a,p->x,p->x); mul(b,p->z,p->z);
    mpz_add(c,a,b); mul(out->x,c,c);
    mpz_sub(c,a,b); mul(d,p->x,p->z); mul(out->z,c,d);
    mpz_mul_2exp(out->z,out->z,2); mpz_mod(out->z,out->z,n);
}
static void add(point *out, const point *p, const point *q) {
    mul(a,p->x,q->x); mul(b,p->z,q->z); mpz_add(a,a,b); mul(out->x,a,a);
    mul(c,p->x,q->z); mul(d,p->z,q->x); mpz_sub(c,c,d);
    mul(c,c,c); mul(out->z,c,x0);
}
static void print_gcd(const mpz_t value) {
    mpz_gcd(d,value,n); gmp_printf("%Zx ",d);
}
static void initial_gcd(long delta) {
    mpz_set_si(c,delta); mpz_add(c,c,x0); print_gcd(c);
}
static void ap(void) {
    point p,q,sum,twice;
    init(&p); init(&q); init(&sum); init(&twice);
    mpz_set_ui(p.x,1); mpz_set_ui(p.z,0); mpz_set(q.x,x0); mpz_set_ui(q.z,1);
    initial_gcd(0); initial_gcd(-1); initial_gcd(1);
    for (size_t i=mpz_sizeinbase(expo,2); i-->0;) {
        add(&sum,&p,&q);
        if (mpz_tstbit(expo,i)) {
            dbl(&twice,&q); exchange(&p,&sum); exchange(&q,&twice);
        } else {
            dbl(&twice,&p); exchange(&p,&twice); exchange(&q,&sum);
        }
    }
    print_gcd(p.z); print_gcd(p.x);
    mpz_sub(c,p.x,p.z); print_gcd(c);
    mpz_add(c,p.x,p.z); print_gcd(c);
    mpz_clears(p.x,p.z,q.x,q.z,sum.x,sum.z,twice.x,twice.z,NULL);
}
static void lucas(void) {
    mpz_t v,w,mixed,square;
    mpz_inits(v,w,mixed,square,NULL); mpz_set_ui(v,2); mpz_set(w,x0);
    initial_gcd(-2); initial_gcd(2);
    for (size_t i=mpz_sizeinbase(expo,2); i-->0;) {
        mul(mixed,v,w); mpz_sub(mixed,mixed,x0); mpz_mod(mixed,mixed,n);
        if (mpz_tstbit(expo,i)) {
            mul(square,w,w); mpz_sub_ui(square,square,2);
            mpz_swap(v,mixed); mpz_swap(w,square);
        } else {
            mul(square,v,v); mpz_sub_ui(square,square,2);
            mpz_swap(w,mixed); mpz_swap(v,square);
        }
    }
    mpz_sub_ui(c,v,2); print_gcd(c);
    mpz_add_ui(c,v,2); print_gcd(c);
    mpz_clears(v,w,mixed,square,NULL);
}
int main(void) {
    mpz_inits(n,x0,expo,a,b,c,d,NULL);
    if (gmp_scanf("%Zx %Zx %Zx",n,x0,expo)!=3) return 1;
    clock_t start=clock(); ap(); clock_t middle=clock(); lucas(); clock_t end=clock();
    printf("%.9f %.9f\n",(double)(middle-start)/CLOCKS_PER_SEC,(double)(end-middle)/CLOCKS_PER_SEC);
    return 0;
}
