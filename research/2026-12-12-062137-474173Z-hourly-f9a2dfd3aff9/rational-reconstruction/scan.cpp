#include <cstdint>
#include <cmath>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>

using integer = std::int64_t;

integer square_root(integer n) {
    integer r = static_cast<integer>(std::sqrt(static_cast<long double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
}

std::vector<bool> prime_pool(integer n, integer limit) {
    std::vector<bool> prime(limit + 1, true);
    prime[0] = prime[1] = false;
    for (integer p = 2; p * p <= limit; ++p) {
        if (prime[p]) {
            for (integer k = p * p; k <= limit; k += p) prime[k] = false;
        }
    }
    for (integer p = 2; p <= limit; ++p) {
        prime[p] = prime[p] && p > limit / 2 && p % 24 == 5 && std::gcd(p, n) == 1;
    }
    return prime;
}

std::pair<integer, integer> recover(integer n, integer y, const std::vector<bool>& eligible) {
    const integer limit = static_cast<integer>(eligible.size()) - 1;
    integer num = y, den = n;
    integer prev_a = 0, a = 1, prev_b = 1, b = 0;
    while (den != 0) {
        const integer quotient = num / den;
        const integer next_a = quotient * a + prev_a;
        const integer next_b = quotient * b + prev_b;
        if (next_b > limit) break;
        const integer t = next_b * y - next_a * n;
        if (t >= 0 && t <= limit && t != next_b && eligible[t] && eligible[next_b]) {
            return {next_b, t};
        }
        const integer rem = num % den;
        num = den;
        den = rem;
        prev_a = a;
        prev_b = b;
        a = next_a;
        b = next_b;
    }
    return {0, 0};
}

integer composite_challenge(integer n) {
    integer k = square_root(n) + 11;
    if (k % 2 == 0) ++k;
    for (;; k += 2) {
        const integer x = k * k % n;
        if (std::gcd(k,n) == 1 && x > 2 && x % 2 == 0) return x;
    }
}

int main() {
    std::cout << "kind\tN\tx\tv_or_unit_count\tb_or_successes\tt\tbv\n";
    for (const integer n : {1022117, 1827299, 1865641, 1951039, 2849191}) {
        const auto pool = prime_pool(n, 2 * (square_root(n) / 8));
        for (const integer x : std::vector<integer>{1, composite_challenge(n)}) {
            integer units = 0, successes = 0;
            for (integer v = 1; v < n; ++v) {
                if (std::gcd(v,n) != 1) continue;
                ++units;
                const integer y = (v * v % n) * x % n;
                const auto [b,t] = recover(n,y,pool);
                if (b == 0) continue;
                ++successes;
                std::cout << "seed\t" << n << '\t' << x << '\t' << v << '\t' << b
                          << '\t' << t << '\t' << b * v % n << '\n';
            }
            std::cout << "total\t" << n << '\t' << x << '\t' << units << '\t'
                      << successes << "\t0\t0\n";
        }
    }
}
