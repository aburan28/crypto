/* Cold verification of a table of synthetic points and supplied addition rows.
 * The caller selects a certified smooth y^2 = x^3 + 2x + 3 over a prime 3 < p < 2^31.
 * Integer fields are little-endian. Never cast unaligned input to a word pointer.
 */
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint32_t x, y;
} point;

typedef struct {
    uint64_t p, inverse, limit;
} field;

static inline uint32_t word(const uint8_t *src) {
    return (uint32_t)src[0] | (uint32_t)src[1] << 8 |
           (uint32_t)src[2] << 16 | (uint32_t)src[3] << 24;
}

static inline point read_point(const uint8_t *points, uint32_t index) {
    const uint8_t *src = points + (size_t)index * 8;
    return (point){word(src), word(src + 4)};
}

static inline bool infinity(point q) {
    return q.x == UINT32_MAX;
}

static inline bool equal(point u, point v) {
    return u.x == v.x && u.y == v.y;
}

static inline bool multiple(int64_t n, const field *f, bool fast) {
    if (!fast)
        return n % (int64_t)f->p == 0;
    /* Unsigned multiplication wraps modulo 2^64. */
    return (uint64_t)n * f->inverse + f->limit <= 2 * f->limit;
}

static inline bool member(point q, const field *f, bool fast) {
    if (infinity(q))
        return q.y == UINT32_MAX;
    if (q.x >= f->p || q.y >= f->p)
        return false;
    uint64_t x = q.x, y = q.y;
    uint64_t rhs = (x * x % f->p + 2) * x + 3;
    uint64_t lhs = y * y;
    return multiple((int64_t)rhs - (int64_t)lhs, f, fast);
}

static inline uint64_t residue(int64_t z, int64_t p) {
    int64_t r = z % p;
    return (uint64_t)(r < 0 ? r + p : r);
}

static bool exceptional(point u, point v, point w, const field *f) {
    if (infinity(u))
        return equal(v, w);
    if (infinity(v))
        return equal(u, w);
    uint64_t p = f->p;
    int64_t x = u.x, y = u.y;
    if (x == v.x && ((uint64_t)y + v.y) % p == 0)
        return infinity(w);
    if (infinity(w))
        return false;
    uint64_t n, d;
    if (x == v.x) {
        n = (3 * (uint64_t)x * x + 2) % p;
        d = 2 * y % p;
    } else {
        n = residue((int64_t)v.y - y, p);
        d = residue((int64_t)v.x - x, p);
    }
    uint64_t sum = ((uint64_t)x + v.x + w.x) % p;
    return n * n % p == sum * (d * d % p) % p &&
           ((y + w.y) % p) * d % p == n * residue(x - w.x, p) % p;
}

static inline bool relation(point u, point v, point w, const field *f, bool fast,
                            bool all_finite) {
    if ((!all_finite && (infinity(u) || infinity(v) || infinity(w))) ||
        u.x == v.x || u.x == w.x || v.x == w.x)
        return exceptional(u, v, w, f);
    int64_t dx = (int64_t)v.x - u.x;
    int64_t dy = (int64_t)v.y - u.y;
    /* Twice the signed area inside a (p-1) by 2(p-1) rectangle. */
    int64_t det = dy * ((int64_t)w.x - u.x) + ((int64_t)w.y + u.y) * dx;
    return multiple(det, f, fast);
}

static inline bool check_rows(const uint8_t *points, uint32_t count, uint32_t rows,
                              const field *f, bool fast, bool all_finite) {
    const uint8_t *row = points + (size_t)count * 8;
    for (uint32_t i = 0; i < rows; ++i, row += 12) {
        uint32_t a = word(row), b = word(row + 4), c = word(row + 8);
        if (a >= count || b >= count || c >= count)
            return false;
        if (!relation(read_point(points, a), read_point(points, b), read_point(points, c),
                      f, fast, all_finite))
            return false;
    }
    return true;
}

static inline bool verify(const uint8_t *data, size_t len, uint32_t p, bool fast) {
    if (len < 8 || p <= 3 || !(p & 1) || p >= (UINT32_C(1) << 31))
        return false;
    uint32_t count = word(data), rows = word(data + 4);
    if (!count || !rows || 8 + 8ULL * count + 12ULL * rows != len)
        return false;
    field f = {.p = p};
    if (fast) {
        f.inverse = 1;
        for (int i = 0; i < 6; ++i)
            f.inverse *= 2 - p * f.inverse;
        f.limit = INT64_MAX / p;
    }
    const uint8_t *points = data + 8;
    bool all_finite = true;
    for (uint32_t i = 0; i < count; ++i) {
        point q = read_point(points, i);
        if (!member(q, &f, fast))
            return false;
        all_finite &= !infinity(q);
    }
    if (all_finite)
        return check_rows(points, count, rows, &f, fast, true);
    return check_rows(points, count, rows, &f, fast, false);
}

bool verify_remainder(const uint8_t *data, size_t len, uint32_t p) {
    return verify(data, len, p, false);
}

bool verify_reciprocal(const uint8_t *data, size_t len, uint32_t p) {
    return verify(data, len, p, true);
}
