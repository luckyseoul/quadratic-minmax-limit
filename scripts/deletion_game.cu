// Build with -DN=<order>, 9 <= N <= 24. Last spin is fixed to +1.
// One thread per spin, one grid row per noisy signing, 256 threads/block.
#define STATES (1u << (N - 1))
#define ALL ((1u << N) - 1)

__device__ __forceinline__ unsigned opposed(unsigned row, unsigned x, int i) {
    // For j != i, bit j is one iff A_ij x_i x_j = -1.
    return (row ^ x ^ (0u - ((x >> i) & 1u))) & ALL;
}

extern "C" __global__ void scores(const unsigned* a, short* q, int* best) {
    const unsigned x = 256u * blockIdx.x + threadIdx.x;
    const unsigned s = blockIdx.y;
    int value = N * (N - 1) / 2;
    #pragma unroll
    for (int i = 0; i < N; ++i) {
        // Each opposed unordered edge is counted at both ends.
        value -= __popc(opposed(a[s * N + i], x, i));
    }
    q[(unsigned long long)s * STATES + x] = value;
    int m = abs(value);
    #pragma unroll
    for (int offset = 16; offset; offset >>= 1)
        m = max(m, __shfl_down_sync(0xffffffff, m, offset));
    if ((threadIdx.x & 31) == 0) atomicMax(best + s, m);
}

// A template move flips the same edge on every sample. A winner opposed
// there gives +2. A two-point runner-up gives at least 0. Else it is -2.
extern "C" __global__ void near_edges(const unsigned* a, const short* q,
                                      const int* best, unsigned* masks) {
    const unsigned x = 256u * blockIdx.x + threadIdx.x;
    const unsigned s = blockIdx.y;
    const int value = q[(unsigned long long)s * STATES + x];
    const int gap = best[s] - abs(value);
    if (gap > 2) return;
    const unsigned off = (2 * s + gap / 2) * N;
    #pragma unroll
    for (int i = 0; i < N; ++i) {
        unsigned bad = opposed(a[s * N + i], x, i);
        if (value < 0) bad = (ALL ^ bad) & ~(1u << i);
        atomicOr(masks + off + i, bad);
    }
}

// Output per board: count, N packed maxima on deletion, N complemented
// minimum fields over winners, N sums of fields over winners.
// All writes are integers, so launch and block order have no effect.
extern "C" __global__ void recovery(const unsigned* a, const short* q,
                                    const int* best, int* results) {
    const unsigned x = 256u * blockIdx.x + threadIdx.x;
    const unsigned s = blockIdx.y;
    const int value = q[(unsigned long long)s * STATES + x];
    const int gap = best[s] - abs(value);
    // A best restricted spin has an extension with |Q| at least its
    // restricted score. That score is at least best - (N - 1).
    if (gap > N - 1) return;
    int* r = results + s * (3 * N + 1);
    if (gap == 0) atomicAdd(r, 1);
    #pragma unroll
    for (int i = 0; i < N; ++i) {
        int field = N - 1 - 2 * __popc(opposed(a[s * N + i], x, i));
        // Low ten bits break ties by highest original absolute score.
        int key = 1024 * abs(value - field) + abs(value);
        atomicMax(r + 1 + i, key);
        if (gap == 0) {
            int h = value < 0 ? -field : field;
            atomicMax(r + 1 + N + i, N - h);
            atomicAdd(r + 1 + 2 * N + i, h);
        }
    }
}
