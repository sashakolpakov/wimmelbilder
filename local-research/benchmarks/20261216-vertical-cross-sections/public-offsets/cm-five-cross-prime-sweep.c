/* Compare a fixed library of integer resultants modulo a single decimal n. */
#include <gmp.h>
#include <stdbool.h>
#include <stdio.h>
#include <time.h>

enum { WIDTH = 8, LIMIT = 4093, PAIRS = 28 };
typedef struct { mpz_t x, y; } quad;
typedef struct {
    bool good;
    quad slope, prev, current;
} center;
typedef struct { int c, d; mpz_t value; } pair;

static void init_quad(quad *v) { mpz_inits(v->x, v->y, NULL); }
static void clear_quad(quad *v) { mpz_clears(v->x, v->y, NULL); }

static bool is_prime(int k) {
    for (int d=2; d*d<=k; ++d)
        if (k%d==0) return false;
    return k>1;
}

static bool audit(int k,int c,int d) {
    return (k==3 && c==1 && d==2) || (k==23 && c==3 && d==7) ||
           (k==257 && c==2 && d==5) || (k==4093 && c==7 && d==8);
}

int main(void) {
    mpz_t n,a,b,h,r,t,product,g,den;
    mpz_inits(n,a,b,h,r,t,product,g,den,NULL);
    if (gmp_scanf("%Zd",n)!=1 || mpz_cmp_ui(n,3)<0 || mpz_even_p(n)) return 2;
    clock_t start=clock();
    center points[WIDTH];
    pair batch[PAIRS];
    for (int i=0;i<PAIRS;++i) mpz_init(batch[i].value);
    for (int i=0;i<WIDTH;++i) {
        int c=i+1, c2=c*c, c4=c2*c2;
        center *p=&points[i];
        init_quad(&p->slope); init_quad(&p->prev); init_quad(&p->current);
        mpz_set_si(den,c4-20*c2-80);
        mpz_gcd(g,den,n);
        p->good=mpz_cmp_ui(g,1)==0;
        if (!p->good) { gmp_printf("S %d %Zd\n",c,g); continue; }
        if (!mpz_invert(r,den,n)) return 3;
        mpz_mul_ui(p->slope.x,r,2*(c4+80)); mpz_mod(p->slope.x,p->slope.x,n);
        mpz_mul_ui(p->slope.y,r,24*c2); mpz_mod(p->slope.y,p->slope.y,n);
        mpz_set(p->current.x,p->slope.x); mpz_set(p->current.y,p->slope.y);
        mpz_set_ui(p->prev.x,2); mpz_set_ui(p->prev.y,0);
    }
    int bands[3]={0,0,0}, nonunit_batches=0;
    for (int k=1;k<=LIMIT;++k) {
        if (k>=2) {
            for (int i=0;i<WIDTH;++i) {
                center *p=&points[i];
                if (!p->good) continue;
                mpz_mul(a,p->slope.x,p->current.x);
                mpz_mul(t,p->slope.y,p->current.y); mpz_addmul_ui(a,t,5);
                mpz_sub(a,a,p->prev.x); mpz_mod(a,a,n);
                mpz_mul(b,p->slope.x,p->current.y); mpz_addmul(b,p->slope.y,p->current.x);
                mpz_sub(b,b,p->prev.y); mpz_mod(b,b,n);
                mpz_swap(p->prev.x,p->current.x); mpz_swap(p->prev.y,p->current.y);
                mpz_swap(p->current.x,a); mpz_swap(p->current.y,b);
            }
        }
        if (k!=1 && (k<3 || !is_prime(k))) continue;
        int used=0;
        mpz_set_ui(product,1);
        for (int i=0;i<WIDTH;++i) for (int j=i+1;j<WIDTH;++j) {
            if (!points[i].good || !points[j].good) continue;
            pair *w=&batch[used++];
            w->c=i+1; w->d=j+1;
            mpz_sub(a,points[i].current.x,points[j].current.x);
            mpz_add(b,points[i].current.y,points[j].current.y);
            mpz_mul(a,a,a); mpz_mul(b,b,b); mpz_submul_ui(a,b,5);
            mpz_mod(w->value,a,n);
            mpz_mul(product,product,w->value); mpz_mod(product,product,n);
            if (audit(k,w->c,w->d)) gmp_printf("A %d %d %d %Zd\n",k,w->c,w->d,w->value);
        }
        bands[k==1?0:(k<=251?1:2)]+=used;
        mpz_gcd(h,product,n);
        if (mpz_cmp_ui(h,1)==0) continue;
        ++nonunit_batches;
        for (int j=0;j<used;++j) {
            mpz_gcd(g,batch[j].value,n);
            if (mpz_cmp_ui(g,1)>0) gmp_printf("H %d %d %d %Zd\n",k,batch[j].c,batch[j].d,g);
        }
    }
    printf("E %d %d %d %d %.6f\n",bands[0],bands[1],bands[2],nonunit_batches,(double)(clock()-start)/CLOCKS_PER_SEC);
    for (int i=0;i<WIDTH;++i) {
        clear_quad(&points[i].slope); clear_quad(&points[i].prev); clear_quad(&points[i].current);
    }
    for (int i=0;i<PAIRS;++i) mpz_clear(batch[i].value);
    mpz_clears(n,a,b,h,r,t,product,g,den,NULL);
    return 0;
}
