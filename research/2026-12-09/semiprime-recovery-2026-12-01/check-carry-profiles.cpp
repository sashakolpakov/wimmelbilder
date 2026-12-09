#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
constexpr int Modulus = 998244353;

int power(int base, int exponent, int modulus) {
    Int result = 1;
    while (exponent != 0) {
        if (exponent & 1) result = result * base % modulus;
        base = Int(base) * base % modulus;
        exponent >>= 1;
    }
    return result;
}

void transform(std::vector<int>& values, bool inverse) {
    const int length = values.size();
    for (int i = 1, j = 0; i < length; ++i) {
        int bit = length >> 1;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i < j) std::swap(values[i], values[j]);
    }
    for (int span = 2; span <= length; span <<= 1) {
        int exponent = (Modulus - 1) / span;
        if (inverse) exponent = Modulus - 1 - exponent;
        const int stride = power(3, exponent, Modulus);
        for (int begin = 0; begin < length; begin += span) {
            Int phase = 1;
            for (int k = begin; k < begin + span / 2; ++k) {
                const int other = k + span / 2;
                const int a = values[k];
                const int b = phase * values[other] % Modulus;
                values[k] = a + b >= Modulus ? a + b - Modulus : a + b;
                values[other] = a < b ? a - b + Modulus : a - b;
                phase = phase * stride % Modulus;
            }
        }
    }
    if (inverse) {
        const int scale = power(length, Modulus - 2, Modulus);
        for (int& value : values) value = Int(value) * scale % Modulus;
    }
}

// Index n represents n - offset = y0^2 + y1^2 - y2^2.
std::vector<int> triple_histogram(int n, int offset) {
    int length = 1;
    while (length <= 3 * offset) length <<= 1;
    assert(length <= (1 << 23));
    assert(Int(n) * n < Modulus);
    std::vector<int> positive(length), reversed(length);
    for (int y = 0; y < n; ++y) {
        positive[y * y] = 1;
        reversed[offset - y * y] = 1;
    }
    transform(positive, false);
    transform(reversed, false);
    for (int i = 0; i < length; ++i) {
        positive[i] = (Int(positive[i]) * positive[i] % Modulus)
                        * reversed[i] % Modulus;
    }
    transform(positive, true);
    positive.resize(3 * offset + 1);
    assert(std::accumulate(positive.begin(), positive.end(), Int(0)) ==
           Int(n) * n * n);
    return positive;
}

struct Moment {
    Int count = 0;
    Int first = 0;
};

struct ProfileEntry {
    Wide count = 0;
    Wide absolute = 0;
    Wide shifted_absolute = 0;
    Wide last_square = 0;
};

std::string decimal(Wide number) {
    if (number == 0) return "0";
    const bool negative = number < 0;
    if (negative) number = -number;
    std::string result;
    while (number != 0) {
        result.push_back(char('0' + number % 10));
        number /= 10;
    }
    if (negative) result.push_back('-');
    std::reverse(result.begin(), result.end());
    return result;
}

int sign_at(int unit, int prime) {
    return power(unit % prime, (prime - 1) / 2, prime) == 1 ? 1 : -1;
}

std::array<int, 4> words(int p, int q, int selector) {
    const int n = p * q;
    std::vector<int> first, second;
    for (int u = 1; u < n; ++u) {
        if (std::gcd(u, n) != 1) continue;
        if (sign_at(u, p) == -1 && sign_at(u, q) == 1) first.push_back(u);
        if (sign_at(u, p) == 1 && sign_at(u, q) == -1) second.push_back(u);
    }
    const int a = first[selector % first.size()];
    const int b = second[(3 * selector) % second.size()];
    return {1, a, b, int(Int(a) * b % n)};
}

Wide absolute_sum(Int split, const Moment& below, const Moment& total) {
    return total.first - Wide(split) * total.count
         + 2 * (Wide(split) * below.count - below.first);
}

void fixture(int p, int q, int selector) {
    const int n = p * q;
    const auto table = words(p, q, selector);
    const int offset = (n - 1) * (n - 1);
    const auto raw = triple_histogram(n, offset);
    std::vector<Moment> prefix(raw.size()), totals(n);
    for (std::size_t i = 0; i < raw.size(); ++i) {
        auto& running = totals[i % n];
        running.count += raw[i];
        running.first += Int(i) * raw[i];
        prefix[i] = running;
    }

    std::array<std::vector<ProfileEntry>, 2> result{
        std::vector<ProfileEntry>(n), std::vector<ProfileEntry>(n)};
    for (int u : table) {
        const std::array<int, 2> signs{sign_at(u, p), sign_at(u, q)};
        for (Int y = 0; y < n; ++y) {
            const Int square = y * y;
            const Int shift = offset + u * square;
            for (int lag = 0; lag < n; ++lag) {
                const Int split = shift + lag;
                const Int shifted_split = split + n * square;
                const auto& total = totals[split % n];
                const auto& below = split < Int(prefix.size()) ? prefix[split] : total;
                const auto& shifted_below = shifted_split < Int(prefix.size())
                                            ? prefix[shifted_split] : total;
                const Wide absolute = absolute_sum(split, below, total);
                const Wide shifted_absolute =
                    absolute_sum(shifted_split, shifted_below, total);
                for (int tag = 0; tag < 2; ++tag) {
                    auto& entry = result[tag][lag];
                    entry.count += Wide(signs[tag]) * total.count;
                    entry.absolute += signs[tag] * absolute;
                    entry.shifted_absolute += signs[tag] * shifted_absolute;
                    entry.last_square -= Wide(signs[tag]) * square * total.count;
                }
            }
        }
    }

    for (int tag = 0; tag < 2; ++tag) {
        const int s = tag == 0 ? p : q;
        const Int quotient = n / s;
        for (int lag = 0; lag < n; ++lag) {
            const Wide expected = Wide(4) * n * quotient * quotient
                                * (s * (lag % s == 0) - 1);
            assert(result[tag][lag].count == expected);
        }
        std::cout << "{\"N\":" << n << ",\"s\":" << s
                  << ",\"words\":[" << table[0] << ',' << table[1]
                  << ',' << table[2] << ',' << table[3] << "],\"profiles\":[";
        for (int lag = 0; lag < n; ++lag) {
            if (lag != 0) std::cout << ',';
            const auto& e = result[tag][lag];
            std::cout << '[' << decimal(-e.absolute) << ','
                      << decimal(-e.shifted_absolute) << ','
                      << decimal(e.last_square) << ']';
        }
        std::cout << "]}\n";
    }
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--toy") {
        fixture(3, 5, 0);
        return 0;
    }
    fixture(11, 13, 0);
    fixture(17, 19, 19);
    fixture(23, 29, 41);
    fixture(31, 37, 97);
}
