// Simulated annealing lower bound for Phi(S) = max_x |(1/2) x^T S x|, S symmetric integer, zero diagonal.
// usage: ./sa n restarts sweeps seed < matrix.txt
// prints: best value for +Q, then the witness x (n numbers); best value for -Q, then its witness.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nxt(void) { uint64_t s0 = s[0], s1 = s[1], r = s0 + s1; s1 ^= s0;
  s[0] = rotl(s0, 55) ^ s1 ^ (s1 << 14); s[1] = rotl(s1, 36); return r; }
static inline double U(void) { return (nxt() >> 11) * (1.0 / 9007199254740992.0); }
int main(int argc, char **argv) {
  int n = atoi(argv[1]), R = atoi(argv[2]), SW = atoi(argv[3]);
  s[0] = (uint64_t)atoll(argv[4]) * 0x9E3779B97F4A7C15ULL + 1; s[1] = 0xD1B54A32D192ED03ULL;
  int *S = malloc(sizeof(int) * n * n);
  for (int i = 0; i < n * n; i++) if (scanf("%d", &S[i]) != 1) return 1;
  int *x = malloc(sizeof(int) * n), *bx = malloc(sizeof(int) * n);
  long *h = malloc(sizeof(long) * n);
  for (int sg = 0; sg < 2; sg++) {
    int sign = sg ? -1 : 1; long best = -(1L << 60);
    for (int r = 0; r < R; r++) {
      for (int i = 0; i < n; i++) x[i] = (nxt() & 1) ? 1 : -1;
      for (int i = 0; i < n; i++) { long t = 0; for (int j = 0; j < n; j++) t += (long)S[i * n + j] * x[j]; h[i] = sign * t; }
      long Q = 0; for (int i = 0; i < n; i++) Q += x[i] * h[i]; Q /= 2;
      double T0 = 2.0 * sqrt((double)n), T1 = 0.05;
      for (int sw = 0; sw < SW; sw++) {
        double T = T0 * pow(T1 / T0, (double)sw / (SW - 1));
        for (int k = 0; k < n; k++) {
          int i = nxt() % n; long d = -2L * x[i] * h[i];
          if (d >= 0 || U() < exp(d / T)) {
            x[i] = -x[i]; Q += d;
            for (int j = 0; j < n; j++) h[j] += 2L * sign * S[j * n + i] * x[i];
            if (Q > best) { best = Q; memcpy(bx, x, sizeof(int) * n); }
          }
        }
      }
      int imp = 1;
      while (imp) { imp = 0; for (int i = 0; i < n; i++) { long d = -2L * x[i] * h[i];
        if (d > 0) { x[i] = -x[i]; Q += d; for (int j = 0; j < n; j++) h[j] += 2L * sign * S[j * n + i] * x[i]; imp = 1; } } }
      if (Q > best) { best = Q; memcpy(bx, x, sizeof(int) * n); }
    }
    printf("%ld", best); for (int i = 0; i < n; i++) printf(" %d", bx[i]); printf("\n");
  }
  return 0;
}
