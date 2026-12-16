#include <gmpxx.h>
#include <flint/fmpq.h>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using Z = mpz_class;
using Clock = std::chrono::steady_clock;

Z residue(const Z& x, const Z& m) {
    Z z; mpz_mod(z.get_mpz_t(),x.get_mpz_t(),m.get_mpz_t()); return z;
}
Z inverse(const Z& x, const Z& m) {
    Z u;
    if (!mpz_invert(u.get_mpz_t(),x.get_mpz_t(),m.get_mpz_t()))
        throw std::runtime_error("nonunit inverse");
    return u;
}
Z power(unsigned long a,unsigned long b) {
    Z r; mpz_ui_pow_ui(r.get_mpz_t(),a,b); return r;
}
Z iroot(const Z& x) {
    Z r; mpz_sqrt(r.get_mpz_t(),x.get_mpz_t()); return r;
}
Z integer_gcd(const Z& a,const Z& b) {
    Z g; mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); return g;
}
std::vector<int> primes(int cap) {
    std::vector<bool> sieved(cap+1);
    std::vector<int> ps;
    for(int i=2;i<=cap;++i) if(!sieved[i]) {
        if(i!=2) ps.push_back(i);
        for(int j=i*i;j<=cap;j+=i) sieved[j]=true;
    }
    return ps;
}
Z shared_root(const Z& n,int c,int depth) {
    // For c=2 solve y(y+1)=(-n-1)/4 and use x=1+2y. Its derivative is odd.
    const bool two=c==2;
    const int digits=two?depth-2:depth;
    const Z target=two?Z((-n-1)/4):Z(-n);
    Z r=0;
    if (!two) {
        for (int u=1;u<c;++u)
            if (residue(Z(u*u)+n,Z(c))==0) { r=u; break; }
        if (!r) throw std::runtime_error("no unit root");
    }
    for(int bits=1;bits<digits;) {
        bits=std::min(2*bits,digits);
        Z m=power(c,bits);
        Z err=two?Z(r*(r+1)-target):Z(r*r-target);
        Z derivative=two?Z(2*r+1):Z(2*r);
        r=residue(r-err*inverse(derivative,m),m);
    }
    Z x=two?Z(1+2*r):r;
    if(residue(x*x+n,power(c,depth))!=0) throw std::runtime_error("shared lift");
    return x;
}

struct Reconstruction {
    fmpz_t z,m,X,Y;
    fmpq_t f;
    Reconstruction() { fmpz_init(z);fmpz_init(m);fmpz_init(X);fmpz_init(Y);fmpq_init(f); }
    ~Reconstruction() { fmpz_clear(z);fmpz_clear(m);fmpz_clear(X);fmpz_clear(Y);fmpq_clear(f); }
    void bounds(const Z& mod,const Z& xb,const Z& yb) {
        fmpz_set_mpz(m,mod.get_mpz_t()); fmpz_set_mpz(X,xb.get_mpz_t()); fmpz_set_mpz(Y,yb.get_mpz_t());
    }
    bool get(const Z& a,Z& x,Z& y) {
        fmpz_set_mpz(z,a.get_mpz_t());
        if (!fmpq_reconstruct_fmpz_2(f,z,m,X,Y)) return false;
        fmpz_get_mpz(x.get_mpz_t(),fmpq_numref(f));
        fmpz_get_mpz(y.get_mpz_t(),fmpq_denref(f));
        return true;
    }
};

void solve(const std::string& cohort,const std::string& label,const Z& n,int c,const std::vector<int>& es) {
    auto wall=Clock::now(); auto cpu=std::clock();
    const int maxe=es.back();
    const Z lift2=shared_root(n,2,2*maxe+2);
    const Z lift3=shared_root(n,3,2*maxe);
    const Z lift5=shared_root(n,5,2*maxe);
    int skipped=0,reconstructions=0,short_fractions=0,certificates=0;
    Reconstruction rr;
    for(int e:es) {
        Z H=2*power(c,e), M=H*H;
        if (M<n) { ++skipped; continue; }
        Z B=iroot(M/n);
        if(2*B*H>=M) throw std::runtime_error("bounds not unique");
        rr.bounds(M,H,B);
        std::vector<Z> roots;
        // Fix the global sign on the four 2-adic roots. The two odd-prime
        // square-root signs remain independent, yielding eight orbits.
        const Z m2=power(2,2*e+2), m3=power(3,2*e), m5=power(5,2*e);
        const Z m23=m2*m3;
        const Z inv2=inverse(m2,m3),inv23=inverse(m23,m5);
        for(int offset=0;offset<2;++offset) {
            const Z x=residue(lift2+offset*(m2/2),m2);
            for(int s3 : {-1,1}) {
                const Z xy=x+m2*residue((s3*lift3-x)*inv2,m3);
                for(int s5 : {-1,1})
                    roots.push_back(xy+m23*residue((s5*lift5-xy)*inv23,m5));
            }
        }
        std::set<Z> visited;
        for(const Z& a:roots) {
            Z neg=M-a;
            Z z=std::min(a,neg);
            if(!visited.insert(z).second) throw std::runtime_error("root orbit");
            if(residue(z*z+n,M)!=0) throw std::runtime_error("truncated root");
            ++reconstructions;
            Z X,Y;
            if(!rr.get(z,X,Y)) continue;
            if(residue(X-z*Y,M)!=0 || abs(X)>H || Y<1 || Y>B) throw std::runtime_error("reconstruction");
            ++short_fractions;
            X=abs(X);
            if(X*X+n*Y*Y!=M || X==0 || integer_gcd(Y,M)!=1) continue;
            ++certificates;
            Z left=H-X,right=H+X;
            Z g=integer_gcd(left,n), g2=integer_gcd(right,n);
            if (integer_gcd(left,right)!=1 || left*right!=n*Y*Y) throw std::runtime_error("norm oracle");
            Z factor=0,sqrt_c=0;
            if(g>1 && g<n) factor=g;
            if(g2>1 && g2<n && (factor==0 || g2<factor)) factor=g2;
            if(factor>0) { if(n%factor!=0) throw std::runtime_error("division"); }
            else {
                Z unit_side=g==1?left:right;
                Z t=iroot(unit_side);
                if(t*t!=unit_side) throw std::runtime_error("semiprime square");
                sqrt_c=residue(t*inverse(2*power(c,(e-1)/2),n),n);
                if(residue(sqrt_c*sqrt_c-c,n)!=0) throw std::runtime_error("QR receipt");
            }
            std::cout<<"hit\t"<<cohort<<"\t"<<label<<"\t"<<c<<"\t"<<e<<"\t"<<X<<"\t"<<Y
                     <<"\t"<<factor<<"\t"<<sqrt_c<<"\n"<<std::flush;
        }
    }
    std::cout<<"end\t"<<cohort<<"\t"<<label<<"\t"<<c<<"\t"<<es.size()<<"\t"<<skipped
             <<"\t"<<reconstructions<<"\t"<<short_fractions<<"\t"<<certificates<<"\t"
             <<double(std::clock()-cpu)/CLOCKS_PER_SEC<<"\t"
             <<std::chrono::duration<double>(Clock::now()-wall).count()<<"\n"<<std::flush;
}

int main() {
    const auto es=primes(4096);
    std::string cohort,label;
    Z n;
    while(std::cin>>cohort>>label>>n) {
        if(n<=4) throw std::runtime_error("expected odd semiprime");
        if(n%8!=7 || residue(-n,Z(3))!=1 || (residue(-n,Z(5))!=1 && residue(-n,Z(5))!=4))
            throw std::runtime_error("expected all three unit roots");
        solve(cohort,label,n,30,es);
    }
}
