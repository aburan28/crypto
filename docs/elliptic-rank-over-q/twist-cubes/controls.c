#include <stdio.h>

/* Expand the twisted action directly at eight vertices. */
static int third(int x, int a, int b, int c, unsigned mask) {
    int sum = 0;
    for (unsigned v = 0; v != 8; ++v) {
        int t = x;
        if (v & 1) t += a;
        if (v & 2) t += b;
        if (v & 4) t += c;
        for (unsigned bit = 1; bit < 8; bit *= 2) {
            if (v & mask & bit) t = -t;
            if (!(v & bit)) t = -t;
        }
        sum += t;
    }
    return (sum % 8 + 8) % 8;
}

int main(void) {
    unsigned n = 0, changed = 0;
    for (int x = 0; x < 8; ++x)
    for (int a = 0; a < 8; a += 2)
    for (int b = 0; b < 8; b += 2)
    for (int c = 0; c < 8; c += 2)
    for (unsigned m = 0; m < 8; ++m) {
        if (third(x,a,b,c,m)) return 1;
        changed += third(x,a+1,b,c,m) != 0;
        ++n;
    }
    printf("even increments %u, failures after one odd increment %u\n", n, changed);
    return n != 4096 || changed != 1024;
}
