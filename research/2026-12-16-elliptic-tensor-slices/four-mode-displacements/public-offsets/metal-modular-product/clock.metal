// Append to mul.metal. All entries use its radix and Montgomery representation.
inline void subtract_mod(thread uint *out, thread const uint *a, thread const uint *b,
                         constant ushort *config) {
    uint borrow = 0;
    for (uint i = 0; i < N; ++i) {
        uint x = a[i], sub = b[i] + borrow;
        out[i] = (x - sub) & mask;
        borrow = x < sub;
    }
    if (borrow) {
        uint carry = 0;
        for (uint i = 0; i < N; ++i) {
            uint value = out[i] + config[i] + carry;
            out[i] = value & mask;
            carry = value >> 16;
        }
    }
}

kernel void step(device ushort *state [[buffer(0)]],
                 constant ushort *config [[buffer(1)]],
                 constant uint *instructions [[buffer(2)]],
                 constant uint *bounds [[buffer(3)]],
                 uint lane [[thread_position_in_grid]]) {
    uint f[8][58], next[8][58], squares[8][58], fourth[58];
    uint left[58], right[58], tmp[58];
    uint begin = lane * 9 * N;
    for (uint k = 0; k < N; ++k) {
        for (uint j = 0; j < 8; ++j)
            f[j][k] = state[begin + j*N + k];
        fourth[k] = state[begin + 8*N + k];
    }
    for (uint b = bounds[0]; b < bounds[1]; ++b) {
        uint instruction = instructions[b];
        int bit = int(instruction & 1);
        for (uint j = 0; j < 8; ++j)
            mont(squares[j], f[j], f[j], config);
        for (int j = 0; j < 8; ++j) {
            // Index 3 holds f(t). The new slot is f(2t + bit + j - 3).
            int shifted = bit + j + 3;
            int m = shifted / 2;
            if (shifted & 1) {
                mont(tmp, squares[m], f[m], config);
                mont(left, f[m+2], tmp, config);
                mont(tmp, squares[m+1], f[m+1], config);
                mont(right, f[m-1], tmp, config);
                bool even_half_index = (((instruction >> 1) + uint(m) + 1u) & 1u) == 0;
                if (even_half_index) {
                    mont(tmp, left, fourth, config);
                    subtract_mod(next[j], tmp, right, config);
                } else {
                    mont(tmp, right, fourth, config);
                    subtract_mod(next[j], left, tmp, config);
                }
            } else {
                mont(left, f[m+2], squares[m-1], config);
                mont(right, f[m-2], squares[m+1], config);
                subtract_mod(tmp, left, right, config);
                mont(next[j], f[m], tmp, config);
            }
        }
        for (uint j = 0; j < 8; ++j)
            for (uint k = 0; k < N; ++k)
                f[j][k] = next[j][k];
    }
    for (uint j = 0; j < 8; ++j)
        for (uint k = 0; k < N; ++k)
            state[begin + j*N + k] = ushort(f[j][k]);
}
