#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;

int main(int argc, char **argv) {
  int nx = argc - 1;
  u64 *xs = malloc(nx * sizeof(u64));
  for (int i = 0; i < nx; i++) xs[i] = strtoull(argv[i + 1], 0, 10);
  for (int i = 0; i < nx; i++)
    for (int j = i + 1; j < nx; j++)
      if (xs[j] < xs[i]) { u64 t = xs[i]; xs[i] = xs[j]; xs[j] = t; }
  u64 N = xs[nx - 1];
  u64 r = (u64)sqrt((double)N) + 2;
  char *comp = calloc(r + 1, 1);
  u64 *pr = malloc((r + 1) * sizeof(u64));
  int np = 0;
  for (u64 i = 2; i <= r; i++) {
    if (!comp[i]) {
      pr[np++] = i;
      for (u64 j = i * i; j <= r; j += i) comp[j] = 1;
    }
  }
  const u64 S = 1 << 22;
  u64 *rem = malloc(S * sizeof(u64));
  u64 *sg = malloc(S * sizeof(u64));
  u64 cnt[5] = {0, 0, 0, 0, 0};
  int k = 0;
  for (u64 lo = 1; lo <= N; lo += S) {
    u64 hi = lo + S - 1;
    if (hi > N) hi = N;
    u64 len = hi - lo + 1;
    for (u64 i = 0; i < len; i++) { rem[i] = lo + i; sg[i] = 1; }
    for (int t = 0; t < np; t++) {
      u64 p = pr[t];
      if (p * p > hi) break;
      u64 first = ((lo + p - 1) / p) * p;
      for (u64 m = first; m <= hi; m += p) {
        u64 i = m - lo;
        u64 v = rem[i], pk = 1, sum = 1;
        while (v % p == 0) { v /= p; pk *= p; sum += pk; }
        rem[i] = v;
        sg[i] *= sum;
      }
    }
    for (u64 i = 0; i < len; i++) {
      u64 n = lo + i;
      u64 s = rem[i] > 1 ? sg[i] * (rem[i] + 1) : sg[i];
      if (s > 2 * n) { cnt[0]++; if (n & 1) cnt[4]++; }
      if (s > 3 * n) cnt[1]++;
      if (s > 4 * n) cnt[2]++;
      if (s > 5 * n) cnt[3]++;
      while (k < nx && xs[k] == n) {
        printf("x=%llu c2=%llu c3=%llu c4=%llu c5=%llu odd2=%llu\n", n, cnt[0], cnt[1], cnt[2], cnt[3], cnt[4]);
        fflush(stdout);
        k++;
      }
    }
  }
  return 0;
}
