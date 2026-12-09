"""Reproduce the fixed 28-case synthetic study in weighted-threshold-harmonics.md."""

from math import comb, cos, fsum, isqrt, pi, sin


def first_prime(start, residue):
    candidate = start + (residue - start) % 4
    while any(candidate % i == 0 for i in range(3, isqrt(candidate) + 1, 2)):
        candidate += 4
    return candidate


def synthetic_inputs():
    for k in range(6, 13):
        for residue in (1, 3):
            p = first_prime(2**k, residue)
            for ratio in (5, 7):
                q = first_prime((ratio * p + 3) // 4, 4 - residue)
                yield p, q


def sign(n):
    return (n > 0) - (n < 0)


def folded_jumps(modulus, width, dilation, side, period):
    """Use exact integer arm counts, then fold their threshold jumps modulo period."""
    denominator = side**4
    inverse = pow(dilation, -1, modulus)
    events = {}
    count_at_zero = 0
    for w in range(4 * (side - 1) + 1):
        weight = sum((-1)**j * comb(4, j) * comb(w - j * side + 3, 3)
                     for j in range(w // side + 1))
        square = ((1 + 2 * w) * inverse)**2 % modulus
        for site in (square, -square % modulus):
            if site < width:
                count_at_zero += weight
            enter = (site - width + 1) % modulus
            leave = (site + 1) % modulus
            events[enter] = events.get(enter, 0) + weight
            events[leave] = events.get(leave, 0) - weight

    def label(count):
        return sign(modulus * count - 2 * denominator * width)

    folded = [0] * period
    count = count_at_zero
    first = previous = label(count)
    for x in sorted(events):
        if x:
            count += events[x]
            current = label(count)
            folded[x % period] += current - previous
            previous = current
    folded[0] += first - previous
    assert count + events.get(0, 0) == count_at_zero
    return folded


def first_mode(values):
    """Unnormalized sum of values[x] exp(-2 pi i x/len(values))."""
    angles = [2 * pi * i / len(values) for i in range(len(values))]
    return complex(fsum(v * cos(t) for v, t in zip(values, angles)),
                   -fsum(v * sin(t) for v, t in zip(values, angles)))


def full_harmonic(period, width):
    # For N=3 mod 4 the full equal-arm law has density 1+Legendre(t, period).
    character = [-1] * period
    character[0] = 0
    for t in range(1, (period + 1) // 2):
        character[t*t % period] = 1
    width %= period
    total = sum(character[:width])
    signs = []
    for x in range(period):
        signs.append(sign(total))
        total += character[(x + width) % period] - character[x]
    return abs(first_mode(signs)) / period


def dense_check(modulus, width, dilation, side, period, folded):
    """Independent convolution and direct windows on the four smallest study cases."""
    weights = [1]
    for _ in range(4):
        prefix = [0]
        for weight in weights:
            prefix.append(prefix[-1] + weight)
        weights = [prefix[min(x + 1, len(weights))] - prefix[max(0, x + 1 - side)]
                   for x in range(len(weights) + side - 1)]
    histogram = [0] * modulus
    inverse = pow(dilation, -1, modulus)
    for w, weight in enumerate(weights):
        square = ((1 + 2 * w) * inverse)**2 % modulus
        histogram[square] += weight
        histogram[-square % modulus] += weight
    extended = histogram + histogram[:width - 1]
    threshold = 2 * width * sum(weights)
    signs = [sign(modulus * sum(extended[x:x + width]) - threshold)
             for x in range(modulus)]
    reference = [0] * period
    for x, s in enumerate(signs):
        reference[x % period] += s - signs[x - 1]
    assert folded == reference


def measure(p, q, width, dilation, dense=False):
    n = p * q
    side = 4 * (1 + isqrt(n))
    period = p if p % 4 == 1 else q
    assert n % 4 == 3 and 1 + 8 * (side - 1) < n
    folded = folded_jumps(n, width, dilation, side, period)
    if dense:
        dense_check(n, width, dilation, side, period, folded)
    # The transform of s(x)-s(x-1) contributes a factor 1-exp(-2 pi i/period).
    chart = abs(first_mode(folded)) / (2 * n * sin(pi / period))
    return period, full_harmonic(period, width), chart


def main():
    _, full, chart = measure(1009, 1223, 550, 32)
    assert abs(chart - 0.04707439) < 5e-9 and abs(full - 0.63181224) < 5e-9
    print("| p | q | N | B | d | C | Full magnitude | Chart magnitude | Scaled chart | Balance |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|")
    for p, q in synthetic_inputs():
        n = p * q
        width = isqrt(n) // 2
        dilation = 1 << (isqrt(n // width).bit_length() - 1)
        c, full, chart = measure(p, q, width, dilation, dense=(p < 128))
        status = "in" if q < 2 * p else "out"
        print(f"| {p} | {q} | {n} | {width} | {dilation} | {c} | {full:.7f} "
              f"| {chart:.7f} | {n**0.25 * chart:.5f} | {status} |")


if __name__ == "__main__":
    main()
