#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef unsigned long long u64;
typedef __uint128_t u128;
typedef long double ld;

static u64 X, R, LS;
static int C;
static int np;
static u64 *P;
static u64 *bits;
static unsigned *bc;
static u64 *Lg;
static ld *G;
static u64 nodes, leaves, phicalls;

#define S0 6
static u64 Qs[S0 + 1];
static unsigned *wt[S0 + 1];
static u64 wphi[S0 + 1];

static u64 isqrt(u64 n) {
  u64 r = (u64)sqrtl((ld)n);
  while ((u128)r * r > n) r--;
  while ((u128)(r + 1) * (r + 1) <= n) r++;
  return r;
}

static inline u64 PI(u64 v) {
  if (v <= LS) {
    u64 sh = v & 63;
    u64 m = sh == 63 ? ~(u64)0 : (((u64)1 << (sh + 1)) - 1);
    return bc[v >> 6] + __builtin_popcountll(bits[v >> 6] & m);
  }
  return Lg[X / v];
}

static void lucy(void) {
  u64 r = R;
  unsigned *lo = malloc((r + 2) * sizeof(unsigned));
  u64 *hi = malloc((r + 2) * sizeof(u64));
  u64 pstart = 2;
  char name[64];
  snprintf(name, sizeof name, "ckpt_%llu.bin", X);
  FILE *f = fopen(name, "rb");
  if (f) {
    u64 ps;
    int ok = fread(&ps, 8, 1, f) == 1;
    ok = ok && fread(lo, 4, r + 2, f) == r + 2;
    ok = ok && fread(hi, 8, r + 2, f) == r + 2;
    if (ok) pstart = ps;
    fclose(f);
  }
  if (pstart == 2) {
    for (u64 i = 1; i <= r; i++) {
      lo[i] = i - 1;
      hi[i] = X / i - 1;
    }
  }
  time_t last = time(0);
  for (u64 p = pstart; p <= r; p++) {
    if (lo[p] == lo[p - 1]) continue;
    u64 pc = lo[p - 1];
    u64 p2 = p * p;
    u64 lim = r < X / p2 ? r : X / p2;
    u64 i = 1;
    u64 b = r / p;
    for (; i <= lim && i <= b; i++) {
      u64 ip = i * p;
      hi[i] -= hi[ip] - pc;
    }
    for (; i <= lim; i++) {
      hi[i] -= lo[X / (i * p)] - pc;
    }
    for (u64 v = r; v >= p2; v--) lo[v] -= lo[v / p] - pc;
    if (time(0) - last >= 120) {
      char tmp[80];
      snprintf(tmp, sizeof tmp, "%s.tmp", name);
      FILE *g = fopen(tmp, "wb");
      u64 nx = p + 1;
      fwrite(&nx, 8, 1, g);
      fwrite(lo, 4, r + 2, g);
      fwrite(hi, 8, r + 2, g);
      fclose(g);
      rename(tmp, name);
      last = time(0);
    }
  }
  Lg = hi;
  free(lo);
}

static void init(void) {
  R = isqrt(X);
  LS = isqrt((u64)8 * X) + 100;
  if (LS < 1000) LS = 1000;
  u64 nw = (LS >> 6) + 2;
  bits = calloc(nw, sizeof(u64));
  bc = malloc(nw * sizeof(unsigned));
  {
    u64 SL = R + 2000;
    char *s = calloc(SL + 1, 1);
    P = malloc((SL / 2 + 100) * sizeof(u64));
    np = 0;
    for (u64 i = 2; i <= SL; i++) {
      if (!s[i]) {
        P[np++] = i;
        for (u64 j = i * i; j <= SL; j += i) s[j] = 1;
      }
    }
    free(s);
  }
  {
    char *s = calloc(LS + 1, 1);
    for (u64 i = 2; i * i <= LS; i++)
      if (!s[i]) for (u64 j = i * i; j <= LS; j += i) s[j] = 1;
    for (u64 i = 2; i <= LS; i++) if (!s[i]) bits[i >> 6] |= (u64)1 << (i & 63);
    free(s);
  }
  unsigned acc = 0;
  for (u64 w = 0; w < nw; w++) {
    bc[w] = acc;
    acc += __builtin_popcountll(bits[w]);
  }
  G = malloc((np + 2) * sizeof(ld));
  G[0] = 1;
  for (int i = 0; i < np; i++) G[i + 1] = G[i] * (ld)P[i] / (ld)(P[i] - 1);
  Qs[0] = 1;
  for (int k = 1; k <= S0; k++) Qs[k] = Qs[k - 1] * P[k - 1];
  for (int k = 1; k <= S0; k++) {
    u64 Q = Qs[k];
    wt[k] = malloc(Q * sizeof(unsigned));
    unsigned cnt = 0;
    for (u64 r = 0; r < Q; r++) {
      int ok = 1;
      if (r == 0) ok = 0;
      else for (int t = 0; t < k; t++) if (r % P[t] == 0) { ok = 0; break; }
      cnt += ok;
      wt[k][r] = cnt;
    }
    wphi[k] = wt[k][Q - 1];
  }
  if (X > LS) lucy();
}

static u64 phi(u64 y, int s) {
  if (s == 0) return y;
  if (y == 0) return 0;
  if (s <= S0) {
    u64 Q = Qs[s];
    return (y / Q) * wphi[s] + wt[s][y % Q];
  }
  if (y < P[s]) return 1;
  if ((u128)P[s] * P[s] > y) return PI(y) - s + 1;
  phicalls++;
  u64 res = phi(y, S0);
  int t = S0;
  for (; t < s; t++) {
    u64 pt = P[t];
    if ((u128)pt * pt > y) break;
    res -= phi(y / pt, t);
  }
  if (t < s) {
    u64 top = PI(y);
    int hiT = (int)top;
    if (hiT > s) hiT = s;
    if (hiT > t) res -= (u64)(hiT - t);
  }
  return res;
}

static int ubound_ok(ld r, u64 y, int j) {
  u64 prod = 1;
  int k = 0;
  for (;;) {
    if (j + k >= np) {
      fprintf(stderr, "prime table exhausted\n");
      exit(1);
    }
    if ((u128)prod * P[j + k] > y) break;
    prod *= P[j + k];
    k++;
  }
  ld U = G[j + k] / G[j];
  return r * U > (ld)C * (1.0L - 1e-12L);
}

static u64 F(u64 a, u64 sa, int i) {
  nodes++;
  u64 y = X / a;
  if ((u128)sa > (u128)C * a) {
    leaves++;
    return phi(y, i);
  }
  if ((u128)sa == (u128)C * a) {
    leaves++;
    return phi(y, i) - 1;
  }
  u64 total = 0;
  u64 sq = isqrt(y);
  ld r = (ld)sa / (ld)a;
  for (int j = i; j < np && P[j] <= sq; j++) {
    u64 p = P[j];
    if (!ubound_ok(r, y, j)) break;
    u64 pe = 1, spe = 1;
    for (;;) {
      if ((u128)pe * p > y) break;
      pe *= p;
      spe += pe;
      total += F(a * pe, sa * spe, j + 1);
    }
  }
  u64 d = (u64)((u128)C * a - sa);
  u64 hi = (sa - 1) / d;
  if (hi > y) hi = y;
  u64 lo = sq;
  if (i > 0 && P[i] - 1 > lo) lo = P[i] - 1;
  if (hi > lo) {
    if (hi > LS && hi != y) { fprintf(stderr, "range\n"); exit(1); }
    total += PI(hi) - PI(lo);
  }
  return total;
}

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s x c:i0 [c:i0 ...]\n", argv[0]);
    return 1;
  }
  X = strtoull(argv[1], 0, 10);
  if (X < 1 || X > 2000000000000000000ULL) {
    fprintf(stderr, "x out of range\n");
    return 1;
  }
  clock_t t0 = clock();
  init();
  double t1 = (double)(clock() - t0) / CLOCKS_PER_SEC;
  for (int q = 2; q < argc; q++) {
    int cc, ii;
    int bad = sscanf(argv[q], "%d:%d", &cc, &ii) != 2;
    bad = bad || cc < 2 || cc > 8 || ii < 0 || ii >= np;
    bad = bad || (ii > 0 && P[ii] > R);
    if (bad) {
      fprintf(stderr, "bad argument %s\n", argv[q]);
      return 1;
    }
    C = cc;
    nodes = leaves = phicalls = 0;
    clock_t t3 = clock();
    u64 res = F(1, 1, ii);
    double t4 = (double)(clock() - t3) / CLOCKS_PER_SEC;
    printf("x=%llu c=%d i0=%d count=%llu ", X, C, ii, res);
    printf("nodes=%llu leaves=%llu ", nodes, leaves);
    printf("phicalls=%llu init=%.2f tree=%.2f\n", phicalls, t1, t4);
    fflush(stdout);
  }
  return 0;
}
