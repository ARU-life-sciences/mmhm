#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
/* random doubles across magnitudes (E-values, scores, ties), printed as HMMER prints them */
int main(void) {
  uint64_t x = 88172645463325252ULL;
  for (int i = 0; i < 200000; i++) {
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    double v;
    switch (i % 4) {
      case 0: v = ldexp((double)(x >> 11), -53) * pow(10.0, (double)((int)(x % 60) - 50)); break; /* E-values */
      case 1: v = ((double)(int64_t)(x % 200000) - 50000.0) / 100.0; break;                         /* scores, x.xx */
      case 2: v = ((double)(int64_t)(x % 4096) - 1024.0) / 64.0; break;                              /* exact binary ties */
      default: { float f; uint32_t b = (uint32_t)(x >> 32) & 0x7f7fffff; memcpy(&f, &b, 4); v = f; } /* float bits */
    }
    uint64_t bits; memcpy(&bits, &v, 8);
    printf("%016llx\t%9.2g\t%6.1f\t%5.1f\t%4.2f\n", (unsigned long long) bits, v, v, v, v);
  }
}
