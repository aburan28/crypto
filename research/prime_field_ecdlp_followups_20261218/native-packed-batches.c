/* Verify supplied synthetic addition certificates on y^2 = x^3 + 2x + 3.
 * The caller passes immutable bytes, the SHA-256 identifier of the table and
 * field parameters, and a certified prime of good reduction. The default
 * build uses p < 2^31. WIDE_FIELDS uses p < 2^63 and 64-bit coordinates.
 */
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifdef WIDE_STREAM_REPLAY
#include <errno.h>
#include <unistd.h>
#endif

#ifdef WIDE_FIELDS
typedef uint64_t coordinate;
typedef unsigned __int128 product;
typedef __int128 signed_product;
#define INFINITY_COORDINATE UINT64_MAX
#define FIELD_LIMIT (UINT64_C(1) << 63)
#else
typedef uint32_t coordinate;
typedef uint64_t product;
typedef int64_t signed_product;
#define INFINITY_COORDINATE UINT32_MAX
#define FIELD_LIMIT (UINT32_C(1) << 31)
#endif

typedef struct { coordinate x, y; } point;
enum { POINT_BYTES = 2 * sizeof(coordinate), ROW_BYTES = 12, ID_BYTES = 32, HEADER_BYTES = 36 };
enum { DECODED_CAPACITY = 768 };

#if defined(WIDE_RECIPROCAL) && !defined(WIDE_FIELDS)
#error WIDE_RECIPROCAL requires WIDE_FIELDS
#endif
#if defined(WIDE_MEMBERSHIP) && !defined(WIDE_RECIPROCAL)
#error WIDE_MEMBERSHIP requires WIDE_RECIPROCAL
#endif
#if defined(WIDE_EXCEPTIONAL) && !defined(WIDE_MEMBERSHIP)
#error WIDE_EXCEPTIONAL requires WIDE_MEMBERSHIP
#endif
#if defined(WIDE_TANGENT_CACHE) && !defined(WIDE_EXCEPTIONAL)
#error WIDE_TANGENT_CACHE requires WIDE_EXCEPTIONAL
#endif
#if defined(WIDE_ROW_CACHE) && !defined(WIDE_TANGENT_CACHE)
#error WIDE_ROW_CACHE requires WIDE_TANGENT_CACHE
#endif
#if defined(WIDE_ADAPTIVE_ROW_CACHE) && !defined(WIDE_ROW_CACHE)
#error WIDE_ADAPTIVE_ROW_CACHE requires WIDE_ROW_CACHE
#endif
#if defined(WIDE_RECORD_ROW_CACHE) && (!defined(WIDE_ROW_CACHE) || defined(WIDE_ADAPTIVE_ROW_CACHE))
#error WIDE_RECORD_ROW_CACHE requires WIDE_ROW_CACHE without WIDE_ADAPTIVE_ROW_CACHE
#endif
#if defined(WIDE_SCAN_PERIOD) && !defined(WIDE_RECORD_ROW_CACHE)
#error WIDE_SCAN_PERIOD requires WIDE_RECORD_ROW_CACHE
#endif
#if defined(WIDE_SEGMENT_REUSE) && !defined(WIDE_SCAN_PERIOD)
#error WIDE_SEGMENT_REUSE requires WIDE_SCAN_PERIOD
#endif
#if defined(WIDE_STREAM_REPLAY) && !defined(WIDE_SEGMENT_REUSE)
#error WIDE_STREAM_REPLAY requires WIDE_SEGMENT_REUSE
#endif
#if defined(WIDE_STREAM_READ_AHEAD) && !defined(WIDE_STREAM_REPLAY)
#error WIDE_STREAM_READ_AHEAD requires WIDE_STREAM_REPLAY
#endif
#if defined(WIDE_DUAL_WINDOW_PERIOD) && !defined(WIDE_IN_WINDOW_PERIOD)
#error WIDE_DUAL_WINDOW_PERIOD requires WIDE_IN_WINDOW_PERIOD
#endif
#if defined(WIDE_PERSISTENT_WINDOW_PERIOD) && !defined(WIDE_IN_WINDOW_PERIOD)
#error WIDE_PERSISTENT_WINDOW_PERIOD requires WIDE_IN_WINDOW_PERIOD
#endif
#if defined(WIDE_FULL_WINDOW_PERIOD) && \
    (!defined(WIDE_DUAL_WINDOW_PERIOD) || !defined(WIDE_PERSISTENT_WINDOW_PERIOD))
#error WIDE_FULL_WINDOW_PERIOD requires WIDE_DUAL_WINDOW_PERIOD and WIDE_PERSISTENT_WINDOW_PERIOD
#endif
#if defined(WIDE_FULL_WINDOW_CONTINUATION) && !defined(WIDE_FULL_WINDOW_PERIOD)
#error WIDE_FULL_WINDOW_CONTINUATION requires WIDE_FULL_WINDOW_PERIOD
#endif
#if defined(WIDE_LATE_WINDOW_CONTINUATION) && !defined(WIDE_FULL_WINDOW_CONTINUATION)
#error WIDE_LATE_WINDOW_CONTINUATION requires WIDE_FULL_WINDOW_CONTINUATION
#endif
#if defined(WIDE_REFRESH_WINDOW_CONTINUATION) && !defined(WIDE_LATE_WINDOW_CONTINUATION)
#error WIDE_REFRESH_WINDOW_CONTINUATION requires WIDE_LATE_WINDOW_CONTINUATION
#endif
#if defined(WIDE_HALF_WINDOW_CONTINUATION) && !defined(WIDE_REFRESH_WINDOW_CONTINUATION)
#error WIDE_HALF_WINDOW_CONTINUATION requires WIDE_REFRESH_WINDOW_CONTINUATION
#endif
#if defined(WIDE_PACKED_WINDOW_CONTINUATION) && !defined(WIDE_HALF_WINDOW_CONTINUATION)
#error WIDE_PACKED_WINDOW_CONTINUATION requires WIDE_HALF_WINDOW_CONTINUATION
#endif
#if defined(WIDE_REPARTITION_WINDOW_CONTINUATION) && !defined(WIDE_PACKED_WINDOW_CONTINUATION)
#error WIDE_REPARTITION_WINDOW_CONTINUATION requires WIDE_PACKED_WINDOW_CONTINUATION
#endif
#if defined(WIDE_PACKED_WINDOW_ENTRY) && \
    (!defined(WIDE_FULL_WINDOW_PERIOD) || defined(WIDE_FULL_WINDOW_CONTINUATION))
#error WIDE_PACKED_WINDOW_ENTRY requires the full-window entry
#endif
#if defined(WIDE_CAPPED_WINDOW_ENTRY) && \
    (!defined(WIDE_PERSISTENT_WINDOW_PERIOD) || defined(WIDE_FULL_WINDOW_PERIOD))
#error WIDE_CAPPED_WINDOW_ENTRY requires the split-window entry
#endif

enum { CACHE_SLOTS = 256 };
typedef struct {
    uint32_t tags[CACHE_SLOTS];
    uint32_t results[CACHE_SLOTS];
} tangent_cache;

typedef struct {
    uint32_t left_tag, right, result;
} row_entry;
typedef struct {
    row_entry slots[CACHE_SLOTS];
} row_cache;

typedef struct {
    coordinate p;
#ifdef WIDE_RECIPROCAL
    product inverse, limit;
#endif
} divisor;

static inline divisor prepare_divisor(coordinate p) {
    divisor d = {.p = p};
#ifdef WIDE_RECIPROCAL
    d.inverse = 1;
    for (unsigned i = 0; i < 7; ++i)
        d.inverse *= 2 - p * d.inverse;
    d.limit = (((product)1 << 127) - 1) / p;
#endif
    return d;
}

static inline bool divisible(signed_product n, const divisor *d) {
#ifdef WIDE_RECIPROCAL
    return (product)n * d->inverse + d->limit <= 2 * d->limit;
#else
    return n % (signed_product)d->p == 0;
#endif
}

/* A certificate residual divided by p fits in signed 65 bits.
 * Its proposed quotient times p is below 2^127 in magnitude.
 * A congruence modulo 2^128 then proves equality with the bounded residual. */
static inline bool bounded_divisible(signed_product n, const divisor *d) {
#ifdef WIDE_RECIPROCAL
    coordinate high = (coordinate)(((product)n * d->inverse) >> 64);
    return high + UINT64_C(1) <= UINT64_C(1);
#else
    return divisible(n, d);
#endif
}

#ifdef WIDE_RECIPROCAL_TEST
/* Test both signs without converting an out-of-range unsigned integer. */
bool test_wide_divisibility(uint64_t high, uint64_t low, bool negative, uint64_t p) {
    if (high >= (UINT64_C(1) << 63) || p <= 3 || !(p & 1) || p >= FIELD_LIMIT)
        return false;
    signed_product n = (signed_product)((product)high << 64 | low);
    divisor d = prepare_divisor(p);
    return divisible(negative ? -n : n, &d);
}
#endif

static inline uint32_t read_word(const uint8_t *src) {
    return (uint32_t)src[0] | (uint32_t)src[1] << 8 |
           (uint32_t)src[2] << 16 | (uint32_t)src[3] << 24;
}

#ifdef WIDE_ROW_CACHE
static inline row_entry *row_slot(row_cache *cache, uint32_t left, uint32_t right,
                                  uint32_t result) {
    uint32_t hash = (left * UINT32_C(0x9e3779b1)) ^ (right * UINT32_C(0x85ebca77)) ^
                    (result * UINT32_C(0xc2b2ae3d));
    return &cache->slots[hash >> 24];
}

static inline bool row_hit(const row_entry *entry, uint32_t left, uint32_t right,
                           uint32_t result) {
    return entry->left_tag == left + 1 && entry->right == right && entry->result == result;
}

#ifdef WIDE_ADAPTIVE_ROW_CACHE
/* This scan selects a strategy only. All probe entries are cleared before replay. */
static bool should_cache(row_cache *sample, const uint8_t *batch, size_t bytes,
                         uint32_t points) {
    enum { PROBE_ROWS = 64 };
    if (bytes < HEADER_BYTES)
        return false;
    uint32_t rows = read_word(batch + ID_BYTES);
    if (rows < 16 || rows > (bytes - HEADER_BYTES) / ROW_BYTES)
        return false;
    unsigned limit = rows < PROBE_ROWS ? rows : PROBE_ROWS;
    unsigned hits = 0;
    const uint8_t *row = batch + HEADER_BYTES;
    for (unsigned i = 0; i < limit; ++i, row += ROW_BYTES) {
        uint32_t left = read_word(row), right = read_word(row + 4), result = read_word(row + 8);
        if (left >= points || right >= points || result >= points)
            return false;
        row_entry *slot = row_slot(sample, left, right, result);
        hits += row_hit(slot, left, right, result);
        if (hits >= limit / 8)
            return true;
        *slot = (row_entry){left + 1, right, result};
    }
    return false;
}
#endif
#endif

static inline coordinate read_coordinate(const uint8_t *src) {
#if defined(WIDE_IN_WINDOW_PERIOD) && defined(__BYTE_ORDER__) && \
    __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    coordinate value;
    memcpy(&value, src, sizeof(value));
    return value;
#elif defined(WIDE_FIELDS)
    return (coordinate)read_word(src) | (coordinate)read_word(src + 4) << 32;
#else
    return read_word(src);
#endif
}

static inline point read_point(const uint8_t *table, uint32_t index) {
    const uint8_t *src = table + (size_t)index * POINT_BYTES;
    return (point){read_coordinate(src), read_coordinate(src + sizeof(coordinate))};
}

static inline bool infinity(point q) {
    return q.x == INFINITY_COORDINATE;
}

static inline bool equal(point u, point v) {
    return u.x == v.x && u.y == v.y;
}

static inline bool on_curve(point q, const divisor *d) {
    if (infinity(q))
        return q.y == INFINITY_COORDINATE;
    coordinate p = d->p;
    product x = q.x, y = q.y;
    if (x >= p || y >= p)
        return false;
    product left = y * y;
    product right = (x * x % p + 2) * x + 3;
#ifdef WIDE_MEMBERSHIP
    /* For canonical coordinates both sides fit in signed 128 bits. */
    return bounded_divisible((signed_product)left - (signed_product)right, d);
#else
    return left % p == right % p;
#endif
}

#ifdef WIDE_MEMBERSHIP_TEST
bool test_wide_membership(uint64_t x, uint64_t y, uint64_t p) {
    if (p <= 3 || !(p & 1) || p >= FIELD_LIMIT)
        return false;
    divisor d = prepare_divisor(p);
    return on_curve((point){x, y}, &d);
}
#endif

#ifdef WIDE_EXCEPTIONAL
/* The caller supplies a sum below 2p. */
static inline product reduce_pair(product sum, coordinate p) {
    return sum >= p ? sum - p : sum;
}

static inline product difference(coordinate left, coordinate right, coordinate p) {
    return left >= right ? left - right : (product)p + left - right;
}

#else
static inline product residue(signed_product n, coordinate p) {
    signed_product r = n % (signed_product)p;
    return (product)(r < 0 ? r + p : r);
}
#endif

static inline bool exceptional(point u, point v, point w, const divisor *field,
                               tangent_cache *cache, uint32_t index, uint32_t result) {
    coordinate p = field->p;
    if (infinity(u))
        return equal(v, w);
    if (infinity(v))
        return equal(u, w);
#ifdef WIDE_EXCEPTIONAL
    product ordinates = (product)u.y + v.y;
    bool vertical = ordinates == 0 || ordinates == p;
#else
    bool vertical = u.x == v.x && ((product)u.y + v.y) % p == 0;
#endif
    if (u.x == v.x && vertical)
        return infinity(w);
    if (infinity(w))
        return false;
#ifdef WIDE_EXCEPTIONAL
#ifdef WIDE_TANGENT_CACHE
    unsigned slot = index % CACHE_SLOTS;
    /* Every validated index is at most UINT32_MAX - 1. A cache hit is the
     * same already-verified doubling in this immutable point table. */
    uint32_t tag = index + 1;
    if (u.x == v.x && cache->tags[slot] == tag && cache->results[slot] == result)
        return true;
#else
    (void)cache;
    (void)index;
    (void)result;
#endif
    product n, d;
    if (u.x == v.x) {
        n = (3 * (product)u.x * u.x + 2) % p;
        d = reduce_pair(2 * (product)u.y, p);
    } else {
        n = difference(v.y, u.y, p);
        d = difference(v.x, u.x, p);
    }
    product sum = reduce_pair(reduce_pair((product)u.x + v.x, p) + w.x, p);
    product d_squared = d * d % p;
    signed_product x_residual = (signed_product)(n * n) - (signed_product)(sum * d_squared);
    if (!bounded_divisible(x_residual, field))
        return false;
    product y_left = reduce_pair((product)u.y + w.y, p) * d;
    product y_right = n * difference(u.x, w.x, p);
    if (!bounded_divisible((signed_product)y_left - (signed_product)y_right, field))
        return false;
#ifdef WIDE_TANGENT_CACHE
    if (u.x == v.x) {
        cache->results[slot] = result;
        cache->tags[slot] = tag;
    }
#endif
    return true;
#else
    (void)cache;
    (void)index;
    (void)result;
    product n, d;
    if (u.x == v.x) {
        n = (3 * (product)u.x * u.x + 2) % p;
        d = 2 * (product)u.y % p;
    } else {
        n = residue((signed_product)v.y - u.y, p);
        d = residue((signed_product)v.x - u.x, p);
    }
    product sum = ((product)u.x + v.x + w.x) % p;
    return n * n % p == sum * (d * d % p) % p &&
           (((product)u.y + w.y) % p) * d % p ==
               n * residue((signed_product)u.x - w.x, p) % p;
#endif
}

static inline bool relation(point u, point v, point w, const divisor *d,
                            tangent_cache *cache, uint32_t index, uint32_t result) {
    if (infinity(u) || infinity(v) || infinity(w) ||
        u.x == v.x || u.x == w.x || v.x == w.x)
        return exceptional(u, v, w, d, cache, index, result);
    /* Twice the signed area in a (p-1) by 2(p-1) rectangle. */
    /* Canonical coordinates are below 2^63, so differences fit in int64_t. */
    int64_t dy = (int64_t)v.y - (int64_t)u.y;
    int64_t dx = (int64_t)w.x - (int64_t)u.x;
    int64_t base_x = (int64_t)v.x - (int64_t)u.x;
    coordinate sum_y = w.y + u.y;
    signed_product determinant = (signed_product)dy * dx + (signed_product)sum_y * base_x;
    return bounded_divisible(determinant, d);
}

#ifdef WIDE_RECORD_ROW_CACHE
enum { PREFIX_ROWS = 4, MAX_RECORD_PERIOD = 256, MAX_PACKED_PERIOD = 263 };
enum { LAST_ANCHOR_ROW = 12 };
enum { MIN_EARLIER_WINDOW_ROWS = MAX_PACKED_PERIOD + 1 };
enum { COMPACT_EARLIER_ANCHOR_ROW = 18, COMPACT_THIRD_ANCHOR_ROW = 22 };
enum { MIN_CORROBORATED_ROWS = MAX_PACKED_PERIOD + 2 * (LAST_ANCHOR_ROW + PREFIX_ROWS) };

static inline bool repeated_prefix_at(const uint8_t *data, uint32_t rows, unsigned stride) {
    return rows >= stride + PREFIX_ROWS &&
           memcmp(data, data + stride * ROW_BYTES, PREFIX_ROWS * ROW_BYTES) == 0;
}

static unsigned repeated_record_stride(const uint8_t *data, uint32_t rows) {
    for (unsigned stride = 16; stride <= MAX_RECORD_PERIOD; stride *= 2) {
        if (repeated_prefix_at(data, rows, stride))
            return stride;
    }
    return 0;
}

#ifdef WIDE_SCAN_PERIOD
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
static unsigned scan_stride_up_to(const uint8_t *data, uint32_t rows, unsigned limit) {
#else
static unsigned scanned_record_stride(const uint8_t *data, uint32_t rows) {
#endif
    enum { MIN_SCAN_STRIDE = 8, MAX_ANCHOR_MATCHES = 32 };
    if (rows < MIN_SCAN_STRIDE + PREFIX_ROWS)
        return 0;
    unsigned last = rows - PREFIX_ROWS;
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    if (last > limit)
        last = limit;
#else
    if (last > MAX_RECORD_PERIOD)
        last = MAX_RECORD_PERIOD;
#endif
    uint32_t anchor = read_word(data);
    unsigned matches = 0;
    for (unsigned stride = MIN_SCAN_STRIDE; stride <= last; ++stride) {
        const uint8_t *candidate = data + stride * ROW_BYTES;
        if (read_word(candidate) != anchor)
            continue;
        if (memcmp(data, candidate, PREFIX_ROWS * ROW_BYTES) == 0)
            return stride;
        if (++matches == MAX_ANCHOR_MATCHES)
            break;
    }
    return 0;
}

#ifdef WIDE_PACKED_WINDOW_CONTINUATION
static inline unsigned scanned_record_stride(const uint8_t *data, uint32_t rows) {
    return scan_stride_up_to(data, rows, MAX_RECORD_PERIOD);
}
#endif

#ifndef WIDE_IN_WINDOW_PERIOD
/* The probe reads framed row bytes only and never contributes verified entries. */
static unsigned discover_stride(const uint8_t *batch, size_t bytes, uint32_t certificates) {
    if (!batch || !certificates)
        return 0;
    uint32_t middle = certificates / 2;
    if (middle >= 64)
        middle = 0;
    for (uint32_t i = 0; i <= middle; ++i) {
        if (bytes < HEADER_BYTES)
            return 0;
        uint32_t rows = read_word(batch + ID_BYTES);
        if (!rows || rows > (bytes - HEADER_BYTES) / ROW_BYTES)
            return 0;
        batch += HEADER_BYTES;
        if (i == 0 || i == middle) {
            unsigned fixed = repeated_record_stride(batch, rows);
            if (fixed) {
#ifdef WIDE_SEGMENT_REUSE
                return fixed;
#else
                return 0;
#endif
            }
            unsigned stride = scanned_record_stride(batch, rows);
            if (stride)
                return stride;
        }
        batch += (size_t)rows * ROW_BYTES;
        bytes -= HEADER_BYTES + (size_t)rows * ROW_BYTES;
    }
    return 0;
}
#endif
#endif
#endif

#if defined(WIDE_ADAPTIVE_ROW_CACHE) || defined(WIDE_RECORD_ROW_CACHE)
/* Specialize the row loop for a known null or non-null cache pointer. */
__attribute__((always_inline))
#endif
static inline bool replay_certificate(const uint8_t *table, uint32_t points,
                                      const uint8_t *batch, uint32_t rows,
                                      const divisor *d, const point *decoded,
                                      tangent_cache *cache, row_cache *verified) {
#ifndef WIDE_ROW_CACHE
    (void)verified;
#endif
    for (uint32_t i = 0; i < rows; ++i, batch += ROW_BYTES) {
        uint32_t left = read_word(batch), right = read_word(batch + 4), sum = read_word(batch + 8);
        if (left >= points || right >= points || sum >= points)
            return false;
#ifdef WIDE_ROW_CACHE
        row_entry *slot = verified ? row_slot(verified, left, right, sum) : NULL;
        if (slot && row_hit(slot, left, right, sum))
            continue;
#endif
        point u = decoded ? decoded[left] : read_point(table, left);
        point v = decoded ? decoded[right] : read_point(table, right);
        point w = decoded ? decoded[sum] : read_point(table, sum);
        if (!relation(u, v, w, d, cache, left, sum))
            return false;
#ifdef WIDE_ROW_CACHE
        if (slot)
            *slot = (row_entry){left + 1, right, sum};
#endif
    }
    return true;
}

#ifdef WIDE_SEGMENT_REUSE
static inline bool replay_changed_segments(
    const uint8_t *table, uint32_t points, const uint8_t *verified_block,
    const uint8_t *block, uint32_t rows, const divisor *d, const point *decoded,
    tangent_cache *cache, row_cache *verified) {
    enum { SEGMENT_ROWS = 8 };
    bool changed = false;
    while (rows) {
        uint32_t count = rows < SEGMENT_ROWS ? rows : SEGMENT_ROWS;
        size_t bytes = (size_t)count * ROW_BYTES;
        if (memcmp(verified_block, block, bytes) != 0) {
            /* Recheck the entire suffix when differences are no longer sparse. */
            if (changed)
                return replay_certificate(table, points, block, rows, d, decoded, cache, verified);
            if (!replay_certificate(table, points, block, count, d, decoded, cache, verified))
                return false;
            changed = true;
        }
        rows -= count;
        verified_block += bytes;
        block += bytes;
    }
    return true;
}
#endif

#ifdef WIDE_RECORD_ROW_CACHE
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
static __attribute__((cold, noinline, section(".period_tie_text"))) bool replay_repeated_seed(
    const uint8_t *table, uint32_t points, const uint8_t *seed, unsigned period,
    const divisor *d, tangent_cache *cache, row_cache *verified);
#endif

static inline __attribute__((always_inline)) bool replay_record_stride(
    const uint8_t *table, uint32_t points, const uint8_t *record, uint32_t rows,
    const divisor *d, const point *decoded, tangent_cache *cache, row_cache *verified,
    unsigned stride) {
    bool accepted;
    if (stride) {
        /* Only equality with the verified first block can reuse its decisions. */
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        /* A distinct leading row can still precede a run within the prefix. */
        if (!decoded && stride >= PREFIX_ROWS &&
            memcmp(record + ROW_BYTES, record + 2 * ROW_BYTES,
                   (PREFIX_ROWS - 2) * ROW_BYTES) == 0)
            accepted = replay_repeated_seed(table, points, record, stride, d, cache, verified);
        else
#endif
            accepted = replay_certificate(table, points, record, stride, d, decoded, cache, verified);
        for (uint32_t offset = stride; accepted && offset < rows;) {
            uint32_t length = rows - offset < stride ? rows - offset : stride;
            const uint8_t *block = record + (size_t)offset * ROW_BYTES;
            if (memcmp(record, block, (size_t)length * ROW_BYTES) != 0) {
#ifdef WIDE_SEGMENT_REUSE
                accepted = replay_changed_segments(table, points, record, block, length,
                                                   d, decoded, cache, verified);
#else
                accepted = replay_certificate(table, points, block, length, d, decoded, cache, verified);
#endif
            }
            offset += length;
        }
    } else {
        accepted = replay_certificate(table, points, record, rows, d, decoded, cache, NULL);
    }
    return accepted;
}

static inline __attribute__((always_inline)) bool replay_record(
    const uint8_t *table, uint32_t points, const uint8_t *record, uint32_t rows,
    const divisor *d, const point *decoded, tangent_cache *cache, row_cache *verified,
    unsigned learned_stride) {
    unsigned stride = repeated_record_stride(record, rows);
#ifdef WIDE_SCAN_PERIOD
    if (!stride && learned_stride && repeated_prefix_at(record, rows, learned_stride))
        stride = learned_stride;
#else
    (void)learned_stride;
#endif
    return replay_record_stride(table, points, record, rows, d, decoded, cache, verified, stride);
}
#endif

#if defined(WIDE_ADAPTIVE_ROW_CACHE) || defined(WIDE_SCAN_PERIOD)
__attribute__((always_inline))
#endif
static inline bool replay_rows(const uint8_t *table, uint32_t points,
                               const uint8_t *batch, size_t batch_bytes, uint32_t cert_count,
                               const uint8_t *id, const divisor *d, const point *decoded,
                               row_cache *verified, unsigned learned_stride) {
#ifdef WIDE_TANGENT_CACHE
    tangent_cache scratch;
    memset(scratch.tags, 0, sizeof(scratch.tags));
    tangent_cache *cache = &scratch;
#else
    tangent_cache *cache = NULL;
#endif
#ifndef WIDE_SCAN_PERIOD
    (void)learned_stride;
#endif
    for (uint32_t cert = 0; cert < cert_count; ++cert) {
        if (batch_bytes < HEADER_BYTES || memcmp(batch, id, ID_BYTES) != 0)
            return false;
        uint32_t rows = read_word(batch + ID_BYTES);
        if (!rows || rows > (batch_bytes - HEADER_BYTES) / ROW_BYTES)
            return false;
        batch += HEADER_BYTES;
        batch_bytes -= HEADER_BYTES + (size_t)rows * ROW_BYTES;
#ifdef WIDE_RECORD_ROW_CACHE
        bool accepted = replay_record(table, points, batch, rows, d, decoded, cache, verified,
                                      learned_stride);
#else
        bool accepted = replay_certificate(table, points, batch, rows, d, decoded, cache, verified);
#endif
        if (!accepted)
            return false;
        batch += (size_t)rows * ROW_BYTES;
    }
    return batch_bytes == 0;
}

static inline bool valid_table_shape(const uint8_t *table, size_t bytes, coordinate p) {
    return table && bytes && bytes % POINT_BYTES == 0 && bytes / POINT_BYTES <= UINT32_MAX &&
           p > 3 && (p & 1) && p < FIELD_LIMIT;
}

static inline bool validate_points(const uint8_t *table, uint32_t points,
                                   const divisor *d, point *decoded) {
    for (uint32_t i = 0; i < points; ++i) {
        point q = read_point(table, i);
        if (!on_curve(q, d))
            return false;
        if (decoded)
            decoded[i] = q;
    }
    return true;
}

#ifdef WIDE_SCAN_PERIOD
__attribute__((always_inline))
#endif
static inline bool replay(const uint8_t *table, size_t table_bytes,
                          const uint8_t *batch, size_t batch_bytes, uint32_t cert_count,
                          const uint8_t *id, coordinate p, point *decoded, unsigned learned_stride) {
    if (!batch || !id || !cert_count || !valid_table_shape(table, table_bytes, p))
        return false;
    uint32_t points = (uint32_t)(table_bytes / POINT_BYTES);
    if (decoded && points > DECODED_CAPACITY)
        return false;
    divisor d = prepare_divisor(p);
    if (!validate_points(table, points, &d, decoded))
        return false;
#ifdef WIDE_ROW_CACHE
    row_cache verified = {0};
#ifdef WIDE_ADAPTIVE_ROW_CACHE
    if (!should_cache(&verified, batch, batch_bytes, points))
        return replay_rows(table, points, batch, batch_bytes, cert_count, id, &d, decoded, NULL, learned_stride);
    /* A probe entry is never a verified result. */
    memset(&verified, 0, sizeof(verified));
#endif
    return replay_rows(table, points, batch, batch_bytes, cert_count, id, &d, decoded, &verified, learned_stride);
#else
    return replay_rows(table, points, batch, batch_bytes, cert_count, id, &d, decoded, NULL, learned_stride);
#endif
}

#ifdef WIDE_STREAM_REPLAY
enum { STREAM_MAX_ROWS = 512 };

static ssize_t read_retry(int fd, uint8_t *dest, size_t bytes) {
    ssize_t count;
    do {
        count = read(fd, dest, bytes);
    } while (count < 0 && errno == EINTR);
    return count;
}

#ifndef WIDE_IN_WINDOW_PERIOD
static bool read_exact(int fd, uint8_t *dest, size_t bytes, size_t chunk_cap) {
    while (bytes) {
        size_t requested = chunk_cap && chunk_cap < bytes ? chunk_cap : bytes;
        ssize_t count = read_retry(fd, dest, requested);
        if (count <= 0)
            return false;
        bytes -= (size_t)count;
        dest += count;
    }
    return true;
}

#endif

static inline uint32_t stream_rows(const uint8_t *header, const uint8_t *id) {
    uint32_t rows = read_word(header + ID_BYTES);
    return rows <= STREAM_MAX_ROWS && memcmp(header, id, ID_BYTES) == 0 ? rows : 0;
}

static inline __attribute__((always_inline)) unsigned record_stride_hint(
    const uint8_t *body, uint32_t rows) {
    unsigned fixed = repeated_record_stride(body, rows);
    return fixed ? fixed : scanned_record_stride(body, rows);
}

static inline unsigned stream_stride(unsigned stride, uint32_t cert, uint32_t middle,
                                     const uint8_t *body, uint32_t rows) {
    /* A stream can only learn a batch hint once that record arrives. */
    if (stride || (cert != 0 && (middle >= 64 || cert != middle)))
        return stride;
    return record_stride_hint(body, rows);
}

#ifndef WIDE_IN_WINDOW_PERIOD
/* A blocking descriptor at the start of a complete certificate stream.
 * The caller owns the descriptor. A nonzero chunk cap is for split-read tests. */
bool verify_stream(const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
                   const uint8_t *id, coordinate p, size_t chunk_cap) {
    if (!id || !cert_count || fd < 0 || !valid_table_shape(table, table_bytes, p))
        return false;
    uint32_t points = (uint32_t)(table_bytes / POINT_BYTES);
    divisor d = prepare_divisor(p);
    if (!validate_points(table, points, &d, NULL))
        return false;

    uint8_t buffer[STREAM_MAX_ROWS * ROW_BYTES + HEADER_BYTES];
    const uint8_t *header = buffer;
    tangent_cache tangents;
    memset(tangents.tags, 0, sizeof(tangents.tags));
    row_cache verified = {0};
    if (!read_exact(fd, buffer, HEADER_BYTES, chunk_cap))
        return false;

    unsigned stride = 0;
    uint32_t middle = cert_count / 2;
    for (uint32_t cert = 0; cert < cert_count; ++cert) {
        uint32_t rows = stream_rows(header, id);
        if (!rows)
            return false;
        size_t body_bytes = (size_t)rows * ROW_BYTES;
        size_t next_header = cert + 1 < cert_count ? HEADER_BYTES : 0;
        /* Reuse the header storage for rows and read the next header with the body. */
        if (!read_exact(fd, buffer, body_bytes + next_header, chunk_cap))
            return false;
        stride = stream_stride(stride, cert, middle, buffer, rows);
        if (!replay_record(table, points, buffer, rows, &d, NULL, &tangents, &verified, stride))
            return false;
        header = buffer + body_bytes;
    }
    return read_retry(fd, buffer, 1) == 0;
}

#endif

#ifdef WIDE_STREAM_READ_AHEAD
enum { WINDOW_BYTES = 4 * (HEADER_BYTES + STREAM_MAX_ROWS * ROW_BYTES) };
#ifdef WIDE_PERSISTENT_WINDOW_PERIOD
enum {
    RETAINED_PERIOD_BYTES = MAX_RECORD_PERIOD * ROW_BYTES,
    WINDOW_INPUT_BYTES = WINDOW_BYTES - 2 * RETAINED_PERIOD_BYTES
};
_Static_assert(WINDOW_INPUT_BYTES >= STREAM_MAX_ROWS * ROW_BYTES,
               "the input span must fit a complete record body");
#else
enum { WINDOW_INPUT_BYTES = WINDOW_BYTES };
#endif

typedef struct {
    uint8_t data[WINDOW_BYTES];
    size_t start, end;
    uint64_t refills;
#ifdef WIDE_IN_WINDOW_PERIOD
    uint64_t rotation_retry_refill;
#endif
} stream_window;

/* The next pull can move these bytes. Consume a header or verify a body first. */
#ifdef WIDE_FULL_WINDOW_PERIOD
static inline __attribute__((always_inline)) const uint8_t *pull_window_capacity(
    stream_window *window, int fd, size_t bytes, size_t chunk_cap, size_t capacity) {
#else
static const uint8_t *pull_window(stream_window *window, int fd, size_t bytes, size_t chunk_cap) {
#endif
    if (bytes > window->end - window->start) {
        size_t remaining = window->end - window->start;
        if (remaining)
            memmove(window->data, window->data + window->start, remaining);
        ++window->refills;
        window->start = 0;
        window->end = remaining;
        while (window->end < bytes) {
#ifdef WIDE_FULL_WINDOW_PERIOD
            size_t space = capacity - window->end;
#else
            size_t space = WINDOW_INPUT_BYTES - window->end;
#endif
            if (chunk_cap && space > chunk_cap)
                space = chunk_cap;
            ssize_t count = read_retry(fd, window->data + window->end, space);
            if (count <= 0)
                return NULL;
            window->end += (size_t)count;
        }
    }
    const uint8_t *result = window->data + window->start;
    window->start += bytes;
    return result;
}

#ifdef WIDE_FULL_WINDOW_PERIOD
static const uint8_t *pull_window(stream_window *window, int fd, size_t bytes, size_t chunk_cap) {
    return pull_window_capacity(window, fd, bytes, chunk_cap, WINDOW_BYTES);
}
#endif

static inline bool matches_rotation(const uint8_t *reference, const uint8_t *body,
                                    unsigned period, unsigned shift) {
    size_t tail_bytes = (period - shift) * ROW_BYTES;
    return memcmp(body, reference + shift * ROW_BYTES, tail_bytes) == 0 &&
           memcmp(body + tail_bytes, reference, shift * ROW_BYTES) == 0;
}

/* The reference may have any shape after its first verified period. */
static __attribute__((noinline)) bool matches_rotated_rows(
    const uint8_t *reference, const uint8_t *body, uint32_t rows, unsigned period,
    unsigned prediction, unsigned *matched_shift, uint32_t *bad_block) {
    uint32_t anchor = read_word(body);
    unsigned anchor_matches = 0;
    unsigned shift = prediction;
    if (!matches_rotation(reference, body, period, shift)) {
        for (shift = 0; shift < period; ++shift) {
            if (read_word(reference + shift * ROW_BYTES) != anchor)
                continue;
            if (matches_rotation(reference, body, period, shift))
                break;
            if (++anchor_matches == 32)
                return false;
        }
        if (shift == period)
            return false;
    }
    *matched_shift = shift;
    for (uint32_t offset = period; offset < rows; offset += period) {
        uint32_t count = rows - offset < period ? rows - offset : period;
        if (memcmp(body, body + offset * ROW_BYTES, count * ROW_BYTES) != 0) {
            if (bad_block)
                *bad_block = offset;
            return false;
        }
    }
    return true;
}

static bool matches_rotated_prefix(const uint8_t *reference, const uint8_t *body,
                                   unsigned period, unsigned shift) {
    unsigned tail = period - shift;
    unsigned count = tail < PREFIX_ROWS ? tail : PREFIX_ROWS;
    return memcmp(body, reference + shift * ROW_BYTES, count * ROW_BYTES) == 0 &&
           memcmp(body + count * ROW_BYTES, reference, (PREFIX_ROWS - count) * ROW_BYTES) == 0;
}

static unsigned sparse_rotation_shift(const uint8_t *reference, const uint8_t *body,
                                      unsigned period, unsigned prediction) {
    if (matches_rotated_prefix(reference, body, period, prediction))
        return prediction;
    uint32_t anchor = read_word(body);
    unsigned anchor_matches = 0;
    for (unsigned shift = 0; shift < period; ++shift) {
        if (read_word(reference + shift * ROW_BYTES) != anchor)
            continue;
        if (matches_rotated_prefix(reference, body, period, shift))
            return shift;
        if (++anchor_matches == 32)
            break;
    }
    return period;
}

static inline bool matches_rotated_pair(const uint8_t *reference, const uint8_t *pair,
                                        unsigned period, unsigned offset) {
    const uint8_t *first = reference + offset * ROW_BYTES;
    if (offset + 1 < period)
        return memcmp(pair, first, 2 * ROW_BYTES) == 0;
    return memcmp(pair, first, ROW_BYTES) == 0 &&
           memcmp(pair + ROW_BYTES, reference, ROW_BYTES) == 0;
}

/* Either disjoint pair can propose a shift. Replay still proves the full body. */
static unsigned prefix_recovery_shift(const uint8_t *reference, const uint8_t *body,
                                      unsigned period, unsigned prediction) {
    const uint8_t *last_pair = body + 2 * ROW_BYTES;
    unsigned second = prediction + 2;
    if (second >= period)
        second -= period;
    if (matches_rotated_pair(reference, body, period, prediction) ||
        matches_rotated_pair(reference, last_pair, period, second))
        return prediction;

    size_t anchor_word = 0;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    /* Long retained periods scan for a complete pair within one rotation. */
    if (period > MAX_RECORD_PERIOD)
        anchor_word = sizeof(uint32_t);
#endif
    uint32_t first_anchor = read_word(body + anchor_word);
    uint32_t last_anchor = read_word(last_pair + anchor_word);
    unsigned anchor_matches = 0;
    for (unsigned offset = 0; offset < period; ++offset) {
        const uint8_t *row = reference + offset * ROW_BYTES;
        uint32_t anchor = read_word(row + anchor_word);
        bool first_match = anchor == first_anchor && (!anchor_word || !memcmp(row, body, ROW_BYTES));
        bool last_match = anchor == last_anchor && (!anchor_word || !memcmp(row, last_pair, ROW_BYTES));
        if (!first_match && !last_match)
            continue;
        if (first_match && matches_rotated_pair(reference, body, period, offset))
            return offset;
        if (last_match && matches_rotated_pair(reference, last_pair, period, offset))
            return offset >= 2 ? offset - 2 : period - 2 + offset;
        if (!anchor_word && ++anchor_matches == 32)
            break;
    }
    return period;
}

/* A pair beyond the four-row prefix can still match after both earlier pairs fail. */
static unsigned single_pair_shift(const uint8_t *reference, const uint8_t *body,
                                  unsigned period, unsigned prediction, unsigned row_index) {
    const uint8_t *pair = body + row_index * ROW_BYTES;
    unsigned predicted_offset = prediction + row_index;
    if (predicted_offset >= period)
        predicted_offset -= period;
    if (matches_rotated_pair(reference, pair, period, predicted_offset))
        return prediction;

    size_t anchor_word = 0;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    if (period > MAX_RECORD_PERIOD)
        anchor_word = sizeof(uint32_t);
#endif
    uint32_t anchor = read_word(pair + anchor_word);
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    if (anchor_word && row_index < PREFIX_ROWS && (uint8_t)anchor) {
        const uint8_t *end = reference + period * ROW_BYTES;
        const uint8_t *next = reference + anchor_word;
        while (next < end) {
            const uint8_t *found = memchr(next, (uint8_t)anchor, (size_t)(end - next));
            if (!found)
                break;
            size_t distance = (size_t)(found - reference) - anchor_word;
            if (distance % ROW_BYTES == 0) {
                unsigned offset = (unsigned)(distance / ROW_BYTES);
                if (matches_rotated_pair(reference, pair, period, offset))
                    return offset >= row_index ? offset - row_index : period - row_index + offset;
            }
            next = found + 1;
        }
        return period;
    }
#endif
    unsigned anchor_matches = 0;
    for (unsigned offset = 0; offset < period; ++offset) {
        const uint8_t *row = reference + offset * ROW_BYTES;
        if (read_word(row + anchor_word) != anchor || (anchor_word && memcmp(row, pair, ROW_BYTES)))
            continue;
        if (matches_rotated_pair(reference, pair, period, offset))
            return offset >= row_index ? offset - row_index : period - row_index + offset;
        if (!anchor_word && ++anchor_matches == 32)
            break;
    }
    return period;
}

/* The span differs. The search proves all rows before the returned index. */
static uint32_t first_changed_row(const uint8_t *reference, const uint8_t *body,
                                  uint32_t rows) {
    uint32_t first = 0, end = rows;
    while (end - first > 4) {
        uint32_t middle = first + (end - first) / 2;
        if (memcmp(reference + first * ROW_BYTES, body + first * ROW_BYTES,
                   (middle - first) * ROW_BYTES) == 0)
            first = middle;
        else
            end = middle;
    }
    while (end - first > 1 &&
           memcmp(reference + first * ROW_BYTES, body + first * ROW_BYTES, ROW_BYTES) == 0)
        ++first;
    return first;
}

typedef enum {
    WINDOW_READ_AHEAD,
    WINDOW_IDENTICAL_REUSE,
    WINDOW_ROTATED_REUSE,
    WINDOW_SPARSE_REUSE,
    WINDOW_PREFIX_RECOVERY,
    WINDOW_TWO_CHANGE_REUSE,
    WINDOW_THREE_PAIR_REUSE,
    WINDOW_LATE_REFERENCE_REUSE,
    WINDOW_VERIFIED_SEED_REUSE,
    WINDOW_AGREEING_PERIOD_REUSE,
    WINDOW_ADAPTIVE_PERIOD_REUSE,
#ifdef WIDE_IN_WINDOW_PERIOD
    WINDOW_IN_WINDOW_PERIOD_REUSE
#endif
} window_mode;

enum { ROTATED_REFRESH_CHANGE_BUDGET = 2 };

#ifdef WIDE_HALF_WINDOW_CONTINUATION
enum { ALIGNED_CHANGE_BUDGET = 4 };
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
/* Three changed seed rows can each differ in both copies of the retained seed. */
enum { LONG_REPLAY_CHANGE_BUDGET = ALIGNED_CHANGE_BUDGET + 3 };
#endif
#endif

static inline bool replay_sparse_spans_with_hints(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *reference, const uint8_t *body, uint32_t rows,
    unsigned period, unsigned phase, uint32_t offset, unsigned budget, uint32_t *hints) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    const uint8_t *changed[LONG_REPLAY_CHANGE_BUDGET];
#elif defined(WIDE_HALF_WINDOW_CONTINUATION)
    const uint8_t *changed[ALIGNED_CHANGE_BUDGET];
#else
    const uint8_t *changed[2];
#endif
    unsigned changes = 0;
    while (offset < rows) {
        uint32_t count = period - phase;
        if (count > rows - offset)
            count = rows - offset;
        const uint8_t *expected = reference + phase * ROW_BYTES;
        const uint8_t *span = body + offset * ROW_BYTES;
        uint32_t search = 0;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        if (period > MAX_RECORD_PERIOD && rows < MIN_CORROBORATED_ROWS && offset &&
            memcmp(expected, span, count * ROW_BYTES) != 0) {
            for (uint32_t row = 0; row < count; ++row) {
                const uint8_t *actual = span + row * ROW_BYTES;
                if (memcmp(expected + row * ROW_BYTES, actual, ROW_BYTES) == 0)
                    continue;
                if (changes == budget)
                    return false;
                if (hints && offset == period && changes < 2)
                    hints[changes] = row;
                changed[changes++] = actual;
            }
            search = count;
        }
#endif
        while (search < count &&
               memcmp(expected + search * ROW_BYTES, span + search * ROW_BYTES,
                      (count - search) * ROW_BYTES) != 0) {
            if (changes == budget)
                return false;
            if (memcmp(expected + search * ROW_BYTES, span + search * ROW_BYTES, ROW_BYTES) == 0)
                search += 1 + first_changed_row(expected + (search + 1) * ROW_BYTES,
                                                span + (search + 1) * ROW_BYTES, count - search - 1);
            if (hints && offset == period && changes < 2)
                hints[changes] = search;
            changed[changes++] = span + search * ROW_BYTES;
            ++search;
        }
        offset += count;
        phase = 0;
    }
    for (unsigned index = 0; index < changes; ++index) {
        if (!replay_certificate(table, points, changed[index], 1, d, NULL, cache, verified))
            return false;
    }
    return true;
}

static inline bool replay_sparse_spans(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *reference, const uint8_t *body, uint32_t rows,
    unsigned period, unsigned phase, uint32_t offset, unsigned budget) {
    return replay_sparse_spans_with_hints(table, points, d, cache, verified, reference, body, rows,
                                          period, phase, offset, budget, NULL);
}

static __attribute__((noinline)) bool replay_sparse_rotation(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *reference, const uint8_t *body, uint32_t rows,
    unsigned period, unsigned prediction, unsigned *matched_shift, uint32_t bad_block,
    window_mode mode) {
    unsigned phase = 0;
    if (bad_block) {
        /* The exact comparison proved the first period and all earlier blocks. */
        reference = body;
    } else {
        *matched_shift = sparse_rotation_shift(reference, body, period, prediction);
        if (mode >= WINDOW_PREFIX_RECOVERY && *matched_shift == period)
            *matched_shift = prefix_recovery_shift(reference, body, period, prediction);
        if (mode >= WINDOW_THREE_PAIR_REUSE && *matched_shift == period)
            *matched_shift = single_pair_shift(reference, body, period, prediction, PREFIX_ROWS);
        if (*matched_shift == period)
            return false;
        phase = *matched_shift;
    }
    unsigned budget = mode >= WINDOW_TWO_CHANGE_REUSE ? 2 : 1;
    return replay_sparse_spans(table, points, d, cache, verified, reference, body, rows,
                               period, phase, bad_block, budget);
}

static __attribute__((noinline)) bool replay_window_seed(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, unsigned period,
    unsigned candidate_offset) {
    const uint8_t *reference = body + candidate_offset * ROW_BYTES;
    /* The hinted period is usable only after every row in it passes. */
    return replay_certificate(table, points, reference, period, d, NULL, cache, verified) &&
           replay_sparse_spans(table, points, d, cache, verified, reference, body, rows,
                               period, 0, 0, 2);
}

static inline unsigned seed_reference_offset(const uint8_t *body, uint32_t rows,
                                             unsigned period, window_mode mode) {
    if (rows < 2 * period)
        return 0;
    if (mode >= WINDOW_AGREEING_PERIOD_REUSE && rows >= 4 * period) {
        size_t bytes = (size_t)period * ROW_BYTES;
        const uint8_t *second = body + bytes;
        const uint8_t *third = second + bytes;
        const uint8_t *fourth = third + bytes;
        /* Agreement only selects which whole period to verify first. */
        if (memcmp(second, third, bytes) != 0 && memcmp(third, fourth, bytes) == 0)
            return 2 * period;
    }
    return period;
}

static __attribute__((noinline)) unsigned replay_replacement_seed(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, unsigned stride,
    unsigned *candidate_offset) {
    if (rows <= PREFIX_ROWS)
        return 0;
    unsigned replacement = record_stride_hint(body + PREFIX_ROWS * ROW_BYTES,
                                               rows - PREFIX_ROWS);
    if (!replacement || replacement == stride)
        return 0;
    unsigned offset = seed_reference_offset(body, rows, replacement, WINDOW_ADAPTIVE_PERIOD_REUSE);
    if (!offset || !replay_window_seed(table, points, d, cache, verified,
                                       body, rows, replacement, offset))
        return 0;
    *candidate_offset = offset;
    return replacement;
}

#ifdef WIDE_IN_WINDOW_PERIOD
typedef struct {
    unsigned period, offset;
} verified_seed;

static __attribute__((noinline)) verified_seed replay_in_window_seed(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, unsigned stride,
    stream_window *window) {
    verified_seed seed = {0};
    if (window->rotation_retry_refill != window->refills) {
        window->rotation_retry_refill = window->refills;
        seed.period = replay_replacement_seed(table, points, d, cache, verified,
                                              body, rows, stride, &seed.offset);
    }
    return seed;
}

#endif

#if defined(WIDE_DUAL_WINDOW_PERIOD) || defined(WIDE_CAPPED_WINDOW_ENTRY)
typedef struct {
    const uint8_t *reference;
    uint64_t refill;
    uint32_t rows;
    unsigned period, shift, step;
} saved_period;
#endif

#ifdef WIDE_DUAL_WINDOW_PERIOD
static __attribute__((noinline)) bool replay_saved_period(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, saved_period *saved) {
    unsigned period = saved->period;
    unsigned prediction = saved->shift + saved->step;
    if (prediction >= period)
        prediction -= period;
    unsigned matched_shift;
    uint32_t bad_block = 0;
    if (!matches_rotated_rows(saved->reference, body, rows, period, prediction,
                              &matched_shift, &bad_block) &&
        !replay_sparse_rotation(table, points, d, cache, verified, saved->reference,
                                body, rows, period, prediction, &matched_shift,
                                bad_block, WINDOW_IN_WINDOW_PERIOD_REUSE))
        return false;
    saved->step = matched_shift >= saved->shift ? matched_shift - saved->shift :
                  period - saved->shift + matched_shift;
    saved->shift = matched_shift;
    return true;
}
#endif

#if defined(WIDE_PERSISTENT_WINDOW_PERIOD) && \
    (!defined(WIDE_FULL_WINDOW_PERIOD) || defined(WIDE_FULL_WINDOW_CONTINUATION))
typedef struct {
    unsigned period, shift, step;
#ifdef WIDE_HALF_WINDOW_CONTINUATION
    bool aligned_seed;
#endif
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    unsigned reserve_offset;
#endif
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    uint64_t anchor_bits;
    uint32_t record_rows, record_hints[2];
    bool adjacent_equal;
#endif
} retained_period;

typedef struct {
    retained_period slots[2];
    unsigned recent;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    unsigned input_capacity;
#endif
} retained_periods;

static inline uint8_t *retained_bytes(stream_window *window, unsigned slot) {
    return window->data + WINDOW_INPUT_BYTES + slot * RETAINED_PERIOD_BYTES;
}

#ifdef WIDE_FULL_WINDOW_PERIOD
static inline __attribute__((always_inline)) void store_retained_period(
    stream_window *window, retained_periods *retained, const uint8_t *reference, unsigned period) {
#else
static __attribute__((noinline)) void retain_verified_period(
    stream_window *window, retained_periods *retained, const uint8_t *reference, unsigned period) {
    if (period > RETAINED_PERIOD_BYTES / ROW_BYTES)
        return;
#endif
    unsigned slot = retained->slots[retained->recent].period == period ?
                    retained->recent : retained->recent ^ 1;
    /* The reference comes from a proven seed in the disjoint input span. */
    memcpy(retained_bytes(window, slot), reference, (size_t)period * ROW_BYTES);
    retained->slots[slot] = (retained_period){.period = period};
    retained->recent = slot;
}

#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
enum { SEPARATING_ROW = PREFIX_ROWS + 2, LATER_ROW = 8 };

static inline uint64_t retained_anchor_bit(const uint8_t *row) {
    return UINT64_C(1) << (read_word(row + sizeof(uint32_t)) & 63);
}

static inline unsigned pair_shift_at(
    const uint8_t *reference, const uint8_t *body, unsigned period, unsigned failed_shift,
    unsigned row_index) {
    const uint8_t *separator = body + row_index * ROW_BYTES;
    unsigned failed_offset = failed_shift + row_index;
    if (failed_offset >= period)
        failed_offset -= period;
    /* A match at the failed phase rules out a different unique match. */
    if (matches_rotated_pair(reference, separator, period, failed_offset))
        return failed_shift;
    uint32_t anchor = read_word(separator + sizeof(uint32_t));
    unsigned match = period;
    for (unsigned offset = 0; offset < period; ++offset) {
        const uint8_t *row = reference + offset * ROW_BYTES;
        if (read_word(row + sizeof(uint32_t)) != anchor ||
            !matches_rotated_pair(reference, separator, period, offset))
            continue;
        if (match != period)
            return period + 1;
        match = offset >= row_index ? offset - row_index : period - row_index + offset;
    }
    return match;
}

static __attribute__((noinline)) unsigned separating_pair_shift(
    const uint8_t *reference, const uint8_t *body, unsigned period, unsigned failed_shift) {
    return pair_shift_at(reference, body, period, failed_shift, SEPARATING_ROW);
}

static __attribute__((cold, noinline)) unsigned later_pair_shift(
    const uint8_t *reference, const uint8_t *body, unsigned period, unsigned failed_shift,
    unsigned row_index) {
    return pair_shift_at(reference, body, period, failed_shift, row_index);
}

static __attribute__((cold, noinline)) bool retry_retained_phase(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *reference, const uint8_t *body, uint32_t rows,
    unsigned period, unsigned prediction, unsigned budget, unsigned *shift) {
    /* The first two pairs can agree at the wrong phase. Try one disjoint pair. */
    unsigned alternative = single_pair_shift(reference, body, period, prediction, PREFIX_ROWS);
    /* A tied phase can still leave a unique pair just past the three early pairs. */
    if (alternative == *shift) {
        alternative = separating_pair_shift(reference, body, period, *shift);
        /* Advance to another pair only if this pair still has a possible match. */
        if (alternative > period || alternative == *shift)
            alternative = later_pair_shift(reference, body, period, *shift, LATER_ROW);
        if (alternative > period || alternative == *shift)
            alternative = later_pair_shift(reference, body, period, *shift, LAST_ANCHOR_ROW);
    }
    if (alternative >= period || alternative == *shift)
        return false;
    *shift = alternative;
    return replay_sparse_spans(table, points, d, cache, verified, reference, body,
                               rows, period, alternative, 0, budget);
}
#endif

#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
/* A hint skips neither equality checks nor arithmetic on changed rows. */
static bool replay_compact_body(const uint8_t *table, uint32_t points, const divisor *d,
                                tangent_cache *cache, row_cache *verified, const uint8_t *reference,
                                const uint8_t *body, uint32_t rows, uint32_t hints[2]) {
    uint32_t start = 0;
    for (unsigned i = 0; i < 2 && hints[i] < rows; ++i) {
        uint32_t end = hints[i];
        if (memcmp(reference + start * ROW_BYTES, body + start * ROW_BYTES,
                   (end - start) * ROW_BYTES))
            goto rediscover;
        start = end + 1;
    }
    if (memcmp(reference + start * ROW_BYTES, body + start * ROW_BYTES,
               (rows - start) * ROW_BYTES))
        goto rediscover;
    goto verify;

rediscover:
    start = 0;
    for (unsigned i = 0; i < 2; ++i) {
        if (memcmp(reference + start * ROW_BYTES, body + start * ROW_BYTES,
                   (rows - start) * ROW_BYTES) == 0) {
            hints[i] = rows;
            if (i == 0)
                hints[1] = rows;
            goto verify;
        }
        uint32_t differed = start + first_changed_row(reference + start * ROW_BYTES,
                                                      body + start * ROW_BYTES, rows - start);
        hints[i] = differed;
        start = differed + 1;
    }
    if (memcmp(reference + start * ROW_BYTES, body + start * ROW_BYTES,
               (rows - start) * ROW_BYTES))
        return false;

verify:
    for (unsigned i = 0; i < 2 && hints[i] < rows; ++i) {
        const uint8_t *row = body + hints[i] * ROW_BYTES;
        if (memcmp(reference + hints[i] * ROW_BYTES, row, ROW_BYTES) &&
            !replay_certificate(table, points, row, 1, d, NULL, cache, verified))
            return false;
    }
    return true;
}
static inline bool matches_retained_prefix_263(
    const uint8_t *reference, const uint8_t *body, unsigned phase) {
    unsigned first_rows = 263 - phase;
    if (first_rows > 257)
        first_rows = 257;
    return memcmp(body, reference + phase * ROW_BYTES, first_rows * ROW_BYTES) == 0 &&
           memcmp(body + first_rows * ROW_BYTES, reference, (257 - first_rows) * ROW_BYTES) == 0;
}

enum {
    JOINT_WITNESS_ROW = 20, THIRD_WITNESS_ROW = 45, FOURTH_WITNESS_ROW = 70,
    FIFTH_WITNESS_ROW = 96, SIXTH_WITNESS_ROW = 110, TAIL_WITNESS_ROW = 243,
    FINAL_WITNESS_ROW = 256
};

static inline __attribute__((always_inline)) bool matches_retained_windows_263(
    const uint8_t *reference, const uint8_t *body, unsigned offset) {
    enum { PERIOD = 263 };
    unsigned later_offset = offset + JOINT_WITNESS_ROW - SEPARATING_ROW;
    if (later_offset >= PERIOD)
        later_offset -= PERIOD;
    unsigned third_offset = offset + THIRD_WITNESS_ROW - SEPARATING_ROW;
    if (third_offset >= PERIOD)
        third_offset -= PERIOD;
    unsigned fourth_offset = offset + FOURTH_WITNESS_ROW - SEPARATING_ROW;
    if (fourth_offset >= PERIOD)
        fourth_offset -= PERIOD;
    unsigned fifth_offset = offset + FIFTH_WITNESS_ROW - SEPARATING_ROW;
    if (fifth_offset >= PERIOD)
        fifth_offset -= PERIOD;
    unsigned sixth_offset = offset + SIXTH_WITNESS_ROW - SEPARATING_ROW;
    if (sixth_offset >= PERIOD)
        sixth_offset -= PERIOD;
    unsigned tail_offset = offset + TAIL_WITNESS_ROW - SEPARATING_ROW;
    if (tail_offset >= PERIOD)
        tail_offset -= PERIOD;
    unsigned final_offset = offset + FINAL_WITNESS_ROW - SEPARATING_ROW;
    if (final_offset >= PERIOD)
        final_offset -= PERIOD;
    return memcmp(reference + final_offset * ROW_BYTES, body + FINAL_WITNESS_ROW * ROW_BYTES, ROW_BYTES) == 0 &&
           matches_rotated_prefix(reference, body + SEPARATING_ROW * ROW_BYTES, PERIOD, offset) &&
           matches_rotated_prefix(reference, body + JOINT_WITNESS_ROW * ROW_BYTES, PERIOD, later_offset) &&
           matches_rotated_prefix(reference, body + THIRD_WITNESS_ROW * ROW_BYTES, PERIOD, third_offset) &&
           matches_rotated_prefix(reference, body + FOURTH_WITNESS_ROW * ROW_BYTES, PERIOD, fourth_offset) &&
           matches_rotated_prefix(reference, body + FIFTH_WITNESS_ROW * ROW_BYTES, PERIOD, fifth_offset) &&
           matches_rotated_prefix(reference, body + SIXTH_WITNESS_ROW * ROW_BYTES, PERIOD, sixth_offset) &&
           memcmp(reference + tail_offset * ROW_BYTES, body + TAIL_WITNESS_ROW * ROW_BYTES, ROW_BYTES) == 0;
}

static inline __attribute__((always_inline)) const uint8_t *next_retained_anchor_263(
    const uint8_t *row, const uint8_t *end, uint32_t anchor) {
    while (row != end && read_word(row + sizeof(uint32_t)) != anchor)
        row += ROW_BYTES;
    return row;
}

static const unsigned retained_interior_rows_263[] = {133, 162, 192, 224};

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned
resolve_third_retained_phase_263(const uint8_t *reference, const uint8_t *body,
                                unsigned failed_phase, unsigned first, unsigned second,
                                unsigned third_offset, uint32_t anchor) {
    enum { PERIOD = 263 };
    const uint8_t *end = reference + PERIOD * ROW_BYTES;
    const uint8_t *suffix = reference + (third_offset + 1) * ROW_BYTES;
    /* The prefix through the third match has already been scanned. */
    for (const uint8_t *row = next_retained_anchor_263(suffix, end, anchor);
         row != end; row = next_retained_anchor_263(row + ROW_BYTES, end, anchor)) {
        unsigned offset = (unsigned)(row - reference) / ROW_BYTES;
        if (matches_retained_windows_263(reference, body, offset))
            return PERIOD;
    }

    unsigned third = third_offset >= SEPARATING_ROW ? third_offset - SEPARATING_ROW :
                                                     PERIOD - SEPARATING_ROW + third_offset;
    unsigned phases[] = {first, second, third};
    size_t count = sizeof(phases) / sizeof(phases[0]);
    for (size_t i = 0; i < sizeof(retained_interior_rows_263) / sizeof(retained_interior_rows_263[0]); ++i) {
        unsigned index = retained_interior_rows_263[i];
        const uint8_t *witness = body + index * ROW_BYTES;
        size_t kept = 0;
        for (size_t candidate = 0; candidate < count; ++candidate) {
            unsigned phase = phases[candidate];
            unsigned seed_index = (phase + index) % PERIOD;
            if (memcmp(reference + seed_index * ROW_BYTES, witness, ROW_BYTES) == 0)
                phases[kept++] = phase;
        }
        if (kept <= 1)
            return kept == 1 && phases[0] != failed_phase ? phases[0] : PERIOD;
        count = kept;
    }
    return PERIOD;
}

static inline unsigned separating_window_shift_263(
    const uint8_t *reference, const uint8_t *body, unsigned failed_phase) {
    enum { PERIOD = 263 };
    uint32_t anchor = read_word(body + SEPARATING_ROW * ROW_BYTES + sizeof(uint32_t));
    unsigned first = PERIOD, second = PERIOD;
    const uint8_t *end = reference + PERIOD * ROW_BYTES;
    for (const uint8_t *row = next_retained_anchor_263(reference, end, anchor);
         row != end; row = next_retained_anchor_263(row + ROW_BYTES, end, anchor)) {
        unsigned offset = (unsigned)(row - reference) / ROW_BYTES;
        if (!matches_retained_windows_263(reference, body, offset))
            continue;
        if (second != PERIOD)
            return resolve_third_retained_phase_263(reference, body, failed_phase,
                                                    first, second, offset, anchor);
        unsigned phase = offset >= SEPARATING_ROW ? offset - SEPARATING_ROW :
                                                    PERIOD - SEPARATING_ROW + offset;
        if (first == PERIOD)
            first = phase;
        else
            second = phase;
    }
    if (second == PERIOD)
        return first == failed_phase ? PERIOD : first;

    /* The existing two-phase path only needs the same four witnesses. */
    for (size_t i = 0; i < sizeof(retained_interior_rows_263) / sizeof(retained_interior_rows_263[0]); ++i) {
        unsigned index = retained_interior_rows_263[i];
        unsigned left = (first + index) % PERIOD;
        unsigned right = (second + index) % PERIOD;
        const uint8_t *witness = body + index * ROW_BYTES;
        bool left_matches = memcmp(reference + left * ROW_BYTES, witness, ROW_BYTES) == 0;
        bool right_matches = memcmp(reference + right * ROW_BYTES, witness, ROW_BYTES) == 0;
        if (!left_matches && !right_matches)
            return PERIOD;
        if (left_matches != right_matches) {
            unsigned winner = left_matches ? first : second;
            return winner == failed_phase ? PERIOD : winner;
        }
    }
    return PERIOD;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) bool
replay_retained_prefix_263(const uint8_t *reference, const uint8_t *body, unsigned prediction) {
    enum { PERIOD = 263 };
    unsigned phase = prefix_recovery_shift(reference, body, PERIOD, prediction);
    if (phase == PERIOD)
        return false;
    if (matches_retained_prefix_263(reference, body, phase))
        return true;

    /* A unique different phase may be nominated. Both full spans must agree. */
    unsigned alternative = separating_window_shift_263(reference, body, phase);
    return alternative < PERIOD && matches_retained_prefix_263(reference, body, alternative);
}

static inline bool replay_reserved_compact(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, const uint8_t *reserve,
    retained_periods *retained, unsigned slot) {
    retained_period *candidate = &retained->slots[slot];
    if (rows != candidate->record_rows)
        return false;
    const uint8_t *reference = reserve + candidate->reserve_offset;
    if (memcmp(reference, body, 2 * ROW_BYTES) ||
        !replay_compact_body(table, points, d, cache, verified, reference, body,
                             rows, candidate->record_hints))
        return false;
    candidate->step = candidate->shift ? candidate->period - candidate->shift : 0;
    candidate->shift = 0;
    retained->recent = slot;
    return true;
}
#endif

static __attribute__((noinline)) bool replay_retained_period(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, stream_window *window,
    retained_periods *retained) {
    /* Alternation favors the other slot. The phase and order are only hints. */
    unsigned first_slot = retained->recent ^ 1;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    const uint8_t *base = window->data + retained->input_capacity;
    if (rows < MIN_CORROBORATED_ROWS &&
        (replay_reserved_compact(table, points, d, cache, verified, body, rows, base,
                                 retained, retained->recent) ||
         replay_reserved_compact(table, points, d, cache, verified, body, rows, base,
                                 retained, first_slot)))
        return true;
    /* Try the short seed first in a mixed pair. Its anchor mask can rule it out. */
    const retained_period *recent = &retained->slots[retained->recent];
    const retained_period *other = &retained->slots[first_slot];
    if (recent->period && recent->period <= MAX_RECORD_PERIOD && other->period > MAX_RECORD_PERIOD)
        first_slot = retained->recent;
    if (rows < MIN_CORROBORATED_ROWS && rows >= recent->period && rows >= other->period &&
        recent->period > MAX_RECORD_PERIOD && other->period > MAX_RECORD_PERIOD &&
        recent->period != other->period) {
        /* An exact pair at the current phase can avoid a search in the wrong long slot. */
        if (matches_rotated_pair(base + recent->reserve_offset, body, recent->period, recent->shift) &&
            !matches_rotated_pair(base + other->reserve_offset, body, other->period, other->shift))
            first_slot = retained->recent;
    }
#endif
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        unsigned slot = first_slot ^ attempt;
        retained_period *candidate = &retained->slots[slot];
        unsigned period = candidate->period;
        if (!period || rows < period) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
            if (rows == 257 && period == 263 &&
                replay_retained_prefix_263(base + candidate->reserve_offset, body, candidate->shift))
                return true;
#endif
            continue;
        }
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        const uint8_t *reference = window->data + retained->input_capacity + candidate->reserve_offset;
        /* The three initial searches need an exact first row from some retained pair. */
        if (candidate->anchor_bits &&
            !(candidate->anchor_bits & (retained_anchor_bit(body) |
                                        retained_anchor_bit(body + 2 * ROW_BYTES) |
                                        retained_anchor_bit(body + PREFIX_ROWS * ROW_BYTES))))
            continue;
#elif defined(WIDE_PACKED_WINDOW_CONTINUATION)
        const uint8_t *reference = window->data + WINDOW_INPUT_BYTES + candidate->reserve_offset;
#else
        const uint8_t *reference = retained_bytes(window, slot);
#endif
        unsigned prediction = candidate->shift + candidate->step;
        if (prediction >= period)
            prediction -= period;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        /* Equal adjacent rows cannot match a seed with no equal cyclic pair. */
        unsigned pairs = 7;
        if (candidate->record_rows && !candidate->adjacent_equal) {
            pairs = (memcmp(body, body + ROW_BYTES, ROW_BYTES) != 0) |
                    (memcmp(body + 2 * ROW_BYTES, body + 3 * ROW_BYTES, ROW_BYTES) != 0) << 1 |
                    (memcmp(body + PREFIX_ROWS * ROW_BYTES,
                            body + (PREFIX_ROWS + 1) * ROW_BYTES, ROW_BYTES) != 0) << 2;
            if (pairs != 7) {
                /* Each disjoint equal pair needs a change at every cyclic phase. */
                unsigned equal_pairs = 0;
                for (unsigned row = 0; row < 32; row += 2) {
                    const uint8_t *pair = body + row * ROW_BYTES;
                    equal_pairs += memcmp(pair, pair + ROW_BYTES, ROW_BYTES) == 0;
                }
                if (equal_pairs > LONG_REPLAY_CHANGE_BUDGET)
                    continue;
            }
        }
        unsigned shift = period;
        if ((pairs & 3) == 3)
            shift = prefix_recovery_shift(reference, body, period, prediction);
        else if (pairs & 3)
            shift = single_pair_shift(reference, body, period, prediction, pairs & 1 ? 0 : 2);
        bool prefix_found = shift != period;
        if (!prefix_found && (pairs & 4))
            shift = single_pair_shift(reference, body, period, prediction, PREFIX_ROWS);
#else
        unsigned shift = prefix_recovery_shift(reference, body, period, prediction);
        if (shift == period)
            shift = single_pair_shift(reference, body, period, prediction, PREFIX_ROWS);
#endif
        unsigned budget = 2;
#ifdef WIDE_HALF_WINDOW_CONTINUATION
        if (candidate->aligned_seed) {
            budget = ALIGNED_CHANGE_BUDGET;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
            if (period > MAX_RECORD_PERIOD)
                budget = LONG_REPLAY_CHANGE_BUDGET;
#endif
        }
#endif
        if (shift == period ||
            !replay_sparse_spans(table, points, d, cache, verified, reference, body, rows,
                                 period, shift, 0, budget)) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
            if (period <= MAX_RECORD_PERIOD || !prefix_found ||
                !retry_retained_phase(table, points, d, cache, verified, reference, body,
                                      rows, period, prediction, budget, &shift))
                continue;
#else
            continue;
#endif
        }
        candidate->step = shift >= candidate->shift ? shift - candidate->shift :
                          period - candidate->shift + shift;
        candidate->shift = shift;
        retained->recent = slot;
        return true;
    }
    return false;
}
#endif

#if defined(WIDE_FULL_WINDOW_PERIOD) || defined(WIDE_CAPPED_WINDOW_ENTRY)
typedef enum { RETENTION_SKIPPED, RETENTION_ACCEPTED, RETENTION_REJECTED } retention_result;
#endif

#ifdef WIDE_CAPPED_WINDOW_ENTRY
typedef enum { CAPPED_DISCOVERY_OFF, CAPPED_DISCOVERY_WARM, CAPPED_DISCOVERY_BOOTSTRAP } capped_discovery;
#endif

#if defined(WIDE_CAPPED_WINDOW_ENTRY) || defined(WIDE_PACKED_WINDOW_ENTRY)
extern __attribute__((cold)) unsigned refine_long_bootstrap_hint(
    const uint8_t *, uint32_t, unsigned);
extern __attribute__((cold)) retention_result replay_long_continuation(
    const uint8_t *, uint32_t, const divisor *, tangent_cache *, row_cache *,
    const uint8_t *, uint32_t, unsigned, stream_window *, int, size_t, uint32_t,
    const uint8_t *, saved_period);
#endif

#if defined(WIDE_CAPPED_WINDOW_ENTRY) || defined(WIDE_PACKED_WINDOW_ENTRY) || \
    defined(WIDE_REPARTITION_WINDOW_CONTINUATION)
static unsigned long_period_hint(const uint8_t *body, uint32_t rows) {
    const uint8_t *probe = body + PREFIX_ROWS * ROW_BYTES;
    uint32_t probe_rows = rows - PREFIX_ROWS;
    uint32_t anchor = read_word(probe);
    for (unsigned period = MAX_RECORD_PERIOD + 1; period <= MAX_PACKED_PERIOD; ++period)
        if (probe_rows >= period + PREFIX_ROWS &&
            read_word(probe + period * ROW_BYTES) == anchor &&
            repeated_prefix_at(probe, probe_rows, period))
            return period;
    return 0;
}
#endif

#if defined(WIDE_CAPPED_WINDOW_ENTRY) || defined(WIDE_PACKED_WINDOW_ENTRY)
static inline unsigned bootstrap_long_period_hint(const uint8_t *body, uint32_t rows) {
    unsigned period = long_period_hint(body, rows);
    /* The shorter overlap can nominate the cold seed for a full proof. */
    if (!period && rows >= MIN_EARLIER_WINDOW_ROWS && rows < 263 + 2 * PREFIX_ROWS) {
        unsigned overlap = rows - 263;
        unsigned offset = overlap > PREFIX_ROWS ? overlap - PREFIX_ROWS : 0;
        unsigned count = overlap - offset;
        if (!memcmp(body + offset * ROW_BYTES, body + (263 + offset) * ROW_BYTES, count * ROW_BYTES))
            return 263;
        if (rows == MIN_EARLIER_WINDOW_ROWS) {
            /* With a partial first prefix, require the exact two leading changes before nominating 257. */
            const uint8_t *tail = body + 257 * ROW_BYTES;
            if (!memcmp(body + PREFIX_ROWS * ROW_BYTES, tail + PREFIX_ROWS * ROW_BYTES,
                        (PREFIX_ROWS - 1) * ROW_BYTES) &&
                memcmp(body, tail, ROW_BYTES) &&
                !memcmp(body + ROW_BYTES, tail + ROW_BYTES, ROW_BYTES) &&
                memcmp(body + 2 * ROW_BYTES, tail + 2 * ROW_BYTES, ROW_BYTES) &&
                !memcmp(body + 3 * ROW_BYTES, tail + 3 * ROW_BYTES, ROW_BYTES))
                return 257;
        }
    }
    return period;
}
#endif

#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
static inline unsigned next_long_period_hint(const uint8_t *body, uint32_t rows,
                                              unsigned first, unsigned excluded) {
    const uint8_t *probe = body + PREFIX_ROWS * ROW_BYTES;
    uint32_t probe_rows = rows - PREFIX_ROWS;
    uint32_t anchor = read_word(probe);
    for (unsigned period = first; period <= MAX_PACKED_PERIOD; ++period)
        if (period != excluded && probe_rows >= period + PREFIX_ROWS &&
            read_word(probe + period * ROW_BYTES) == anchor &&
            repeated_prefix_at(probe, probe_rows, period))
            return period;
    return 0;
}

static inline bool matches_late_recurrence(const uint8_t *body, uint32_t rows,
                                            unsigned period, unsigned middle, unsigned end) {
    return repeated_prefix_at(body + middle * ROW_BYTES, rows - middle, period) &&
           repeated_prefix_at(body + end * ROW_BYTES, rows - end, period);
}

/* Keep the extra tie searches separate from the ordinary verifier text. */
enum { AMBIGUOUS_WITNESS = MAX_PACKED_PERIOD + 1 };

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned period_at_witness(
    const uint8_t *body, uint32_t rows, unsigned preferred, unsigned first, unsigned second,
    unsigned witness) {
    unsigned overlap = rows - MAX_PACKED_PERIOD;
    unsigned middle = overlap / 2;
    unsigned end = overlap - PREFIX_ROWS;
    const uint8_t *probe = body + witness * ROW_BYTES;
    unsigned match = repeated_prefix_at(probe, rows - witness, first) ? first : 0;
    for (unsigned period = second; period;
         period = next_long_period_hint(body, rows, period + 1, preferred)) {
        if (!repeated_prefix_at(probe, rows - witness, period) ||
            (period != second && !matches_late_recurrence(body, rows, period, middle, end)))
            continue;
        if (match)
            return AMBIGUOUS_WITNESS;
        match = period;
    }
    return match;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) bool aligned_overlap_fits(
    const uint8_t *body, uint32_t rows, unsigned period) {
    const uint8_t *tail = body + period * ROW_BYTES;
    uint32_t remaining = rows - period;
    for (unsigned changes = 0; memcmp(body, tail, remaining * ROW_BYTES); ++changes) {
        /* The differing suffix supplies the next mismatch. */
        if (changes == ALIGNED_CHANGE_BUDGET)
            return false;
        uint32_t through = 1;
        if (!memcmp(body, tail, ROW_BYTES))
            through += first_changed_row(body + ROW_BYTES, tail + ROW_BYTES, remaining - 1) + 1;
        body += through * ROW_BYTES;
        tail += through * ROW_BYTES;
        remaining -= through;
    }
    return true;
}

static inline unsigned compact_overlap_changes(const uint8_t *body, uint32_t rows, unsigned period) {
    const uint8_t *tail = body + period * ROW_BYTES;
    unsigned changes = 0;
    for (uint32_t row = period; row < rows; ++row) {
        changes += memcmp(body, tail, ROW_BYTES) != 0;
        body += ROW_BYTES;
        tail += ROW_BYTES;
    }
    return changes;
}

static inline unsigned compact_held_changes(const uint8_t *body, uint32_t rows,
                                            unsigned held, unsigned rival, unsigned rival_changes) {
    if (rival) {
        unsigned earlier = held < rival ? held : rival;
        unsigned later = held < rival ? rival : held;
        if (!memcmp(body, body + (later - earlier) * ROW_BYTES, (rows - later) * ROW_BYTES)) {
            unsigned leading = compact_overlap_changes(body, later, earlier);
            return held == earlier ? rival_changes + leading : rival_changes - leading;
        }
    }
    return compact_overlap_changes(body, rows, held);
}

static inline unsigned compact_overlap_plan(const uint8_t *body, uint32_t rows,
                                            unsigned period, uint32_t *offsets) {
    const uint8_t *tail = body + period * ROW_BYTES;
    unsigned changes = 0;
    *offsets = 0;
    for (unsigned row = 0; row < rows - period; ++row) {
        if (!memcmp(body + row * ROW_BYTES, tail + row * ROW_BYTES, ROW_BYTES))
            continue;
        if (changes == ALIGNED_CHANGE_BUDGET)
            return changes + 1;
        *offsets |= (uint32_t)row << (changes * 8);
        ++changes;
    }
    return changes;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) bool
rotated_proof_seed_fits(const uint8_t *body, uint32_t rows, unsigned period) {
    unsigned seed_row = period + PREFIX_ROWS;
    if (rows < seed_row + period)
        return false;

    const uint8_t *seed = body + seed_row * ROW_BYTES;
    unsigned changes = 0;
    unsigned phase = period - PREFIX_ROWS;
    for (uint32_t offset = 0; offset < rows; phase = 0) {
        uint32_t count = period - phase;
        if (count > rows - offset)
            count = rows - offset;
        const uint8_t *expected = seed + phase * ROW_BYTES;
        const uint8_t *span = body + offset * ROW_BYTES;
        for (uint32_t start = 0;
             expected != span && start < count &&
             memcmp(expected + start * ROW_BYTES, span + start * ROW_BYTES,
                    (count - start) * ROW_BYTES);
             ++start) {
            if (changes == ROTATED_REFRESH_CHANGE_BUDGET)
                return false;
            ++changes;
            start += first_changed_row(expected + start * ROW_BYTES, span + start * ROW_BYTES,
                                       count - start);
        }
        offset += count;
    }
    return true;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned resolve_tied_overlaps(
    const uint8_t *body, uint32_t rows, unsigned first, unsigned later) {
    bool first_fits = aligned_overlap_fits(body, rows, first);
    bool later_fits = aligned_overlap_fits(body, rows, later);
    return first_fits && !later_fits ? first : later;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned recover_intervening_overlap(
    const uint8_t *body, uint32_t rows, unsigned nominee, unsigned alternate) {
    return !aligned_overlap_fits(body, rows, nominee) && aligned_overlap_fits(body, rows, alternate)
               ? alternate : nominee;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned recover_shared_rescue_overlap(
    const uint8_t *body, uint32_t rows, unsigned preferred, unsigned first, unsigned second,
    unsigned match) {
    if (aligned_overlap_fits(body, rows, match))
        return match;

    unsigned overlap = rows - MAX_PACKED_PERIOD;
    unsigned replacement = 0;
    for (unsigned period = first; period;
         period = period == first ? second : next_long_period_hint(body, rows, period + 1, preferred)) {
        if (period == match ||
            (period != first && period != second &&
             !matches_late_recurrence(body, rows, period, overlap / 2, overlap - PREFIX_ROWS)) ||
            !aligned_overlap_fits(body, rows, period))
            continue;
        if (replacement)
            return match;
        replacement = period;
    }
    return replacement ? replacement : match;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned distinguish_tied_periods(
    const uint8_t *body, uint32_t rows, unsigned preferred, unsigned first, unsigned second) {
    /* Leave both existing late windows intact and sample between them. */
    unsigned overlap = rows - MAX_PACKED_PERIOD;
    unsigned witness = overlap * 3 / 4;
    unsigned match = period_at_witness(body, rows, preferred, first, second, witness);
    bool earlier_unique = match && match != AMBIGUOUS_WITNESS;
    unsigned fallback = earlier_unique ? match : preferred;

    /* A unique later match can supersede an earlier nomination. */
    unsigned rescue = overlap * 7 / 8;
    if (rescue + 2 * PREFIX_ROWS > overlap)
        return recover_shared_rescue_overlap(body, rows, preferred, first, second, fallback);
    if (earlier_unique && repeated_prefix_at(body + rescue * ROW_BYTES, rows - rescue, match))
        return recover_shared_rescue_overlap(body, rows, preferred, first, second, match);
    unsigned later = period_at_witness(body, rows, preferred, first, second, rescue);
    if (!later || later == AMBIGUOUS_WITNESS)
        return recover_shared_rescue_overlap(body, rows, preferred, first, second, fallback);
    if (!earlier_unique) {
        unsigned nomination = match == AMBIGUOUS_WITNESS ? preferred : later;
        /* The preferred period keeps its nomination if both overlaps fit. */
        if (nomination != later && aligned_overlap_fits(body, rows, later))
            return aligned_overlap_fits(body, rows, nomination) ? nomination : later;
        return recover_shared_rescue_overlap(body, rows, preferred, first, second, nomination);
    }

    /* The agreement check above guarantees distinct nominations here. */
    unsigned deciding = overlap * 13 / 16;
    if (deciding < witness + PREFIX_ROWS || deciding + PREFIX_ROWS > rescue)
        return recover_intervening_overlap(body, rows, later, match);
    const uint8_t *probe = body + deciding * ROW_BYTES;
    bool early_matches = repeated_prefix_at(probe, rows - deciding, match);
    bool late_matches = repeated_prefix_at(probe, rows - deciding, later);
    if (early_matches != late_matches)
        return early_matches ? recover_intervening_overlap(body, rows, match, later)
                             : recover_intervening_overlap(body, rows, later, match);

    /* Both matches and neither match leave the nominations unresolved. */
    unsigned extra = overlap * 11 / 16;
    if (extra < overlap / 2 + PREFIX_ROWS || extra + PREFIX_ROWS > witness)
        return later;
    probe = body + extra * ROW_BYTES;
    early_matches = repeated_prefix_at(probe, rows - extra, match);
    late_matches = repeated_prefix_at(probe, rows - extra, later);
    if (early_matches != late_matches)
        return early_matches ? recover_intervening_overlap(body, rows, match, later)
                             : recover_intervening_overlap(body, rows, later, match);

    /* Shared matches and shared misses contribute no vote. */
    enum { SCAN_WINDOWS = 3, SCAN_STRIDE = 3 * PREFIX_ROWS };
    unsigned first_scan = overlap / 2 + SCAN_STRIDE;
    unsigned last_scan = overlap / 2 + SCAN_WINDOWS * SCAN_STRIDE;
    if (last_scan + PREFIX_ROWS > extra)
        return recover_intervening_overlap(body, rows, later, match);
    int early_margin = 0;
    unsigned early_windows = 0, exclusive_windows = 0;
    for (unsigned window = 0; window < SCAN_WINDOWS; ++window) {
        unsigned row = first_scan + window * SCAN_STRIDE;
        probe = body + row * ROW_BYTES;
        early_matches = repeated_prefix_at(probe, rows - row, match);
        late_matches = repeated_prefix_at(probe, rows - row, later);
        early_margin += (int)early_matches - (int)late_matches;
        early_windows |= (unsigned)early_matches << window;
        exclusive_windows += early_matches != late_matches;
    }
    if (early_margin > 0)
        return resolve_tied_overlaps(body, rows, later, match);
    if (early_margin <= -2 || early_margin == 0 ||
        (early_margin == -1 && exclusive_windows == 1))
        return resolve_tied_overlaps(body, rows, match, later);
    if (early_margin != -1 || exclusive_windows != SCAN_WINDOWS)
        return later;
    if (last_scan + 2 * PREFIX_ROWS > extra)
        return recover_intervening_overlap(body, rows, later, match);

    /* Extend only a two-to-one vote for the later nomination. */
    int extended_margin = 0;
    unsigned surviving_windows = 0;
    for (unsigned window = 0; window < SCAN_WINDOWS; ++window) {
        unsigned row = first_scan + window * SCAN_STRIDE + PREFIX_ROWS;
        bool early_vote = (early_windows & (1U << window)) != 0;
        bool extends = repeated_prefix_at(body + row * ROW_BYTES, rows - row,
                                          early_vote ? match : later);
        extended_margin += early_vote ? (int)extends : -(int)extends;
        surviving_windows |= (unsigned)extends << window;
    }

    /* Compare exact overlaps when the later vote wins or neither vote survives. */
    if (extended_margin < 0 || !surviving_windows)
        return resolve_tied_overlaps(body, rows, match, later);
    if (extended_margin > 0)
        return match;

    /* A nonempty tie has exactly one surviving vote for each nominee. */
    enum { CONTINUATION_ROWS = 2 };
    if (last_scan + 2 * PREFIX_ROWS + CONTINUATION_ROWS > extra)
        return recover_intervening_overlap(body, rows, later, match);

    int continued_margin = 0;
    for (unsigned window = 0; window < SCAN_WINDOWS; ++window) {
        unsigned bit = 1U << window;
        if (!(surviving_windows & bit))
            continue;
        unsigned row = first_scan + window * SCAN_STRIDE + 2 * PREFIX_ROWS;
        bool early_vote = (early_windows & bit) != 0;
        unsigned period = early_vote ? match : later;
        probe = body + row * ROW_BYTES;
        bool continues = memcmp(probe, probe + period * ROW_BYTES,
                                CONTINUATION_ROWS * ROW_BYTES) == 0;
        continued_margin += early_vote ? (int)continues : -(int)continues;
    }
    if (continued_margin > 0)
        return match;
    /* A sole later vote also needs the exact overlap comparison. */
    return resolve_tied_overlaps(body, rows, match, later);
}

static inline bool short_proof_seed_fits(const uint8_t *body, uint32_t rows, unsigned shorter) {
    /* For near-limit strides the two or three copies share the second as their reference. */
    if (shorter >= MAX_RECORD_PERIOD - 1)
        return rows >= 2 * shorter && aligned_overlap_fits(body, rows, shorter);
    return rotated_proof_seed_fits(body, rows, shorter);
}

static inline bool compact_short_proof_fits(const uint8_t *body, unsigned rows, unsigned shorter) {
    unsigned seed_row = shorter + PREFIX_ROWS;
    unsigned tail_row = seed_row + shorter;
    if (shorter < MAX_RECORD_PERIOD - 1 && rows > tail_row) {
        const uint8_t *seed = body + seed_row * ROW_BYTES;
        const uint8_t *tail = body + tail_row * ROW_BYTES;
        unsigned changes = 0;
        for (unsigned row = 0; row < 8 && row < shorter && row < rows - tail_row; ++row) {
            changes += memcmp(seed + row * ROW_BYTES, tail + row * ROW_BYTES, ROW_BYTES) != 0;
            if (changes > ROTATED_REFRESH_CHANGE_BUDGET)
                return false;
        }
    }
    return short_proof_seed_fits(body, rows, shorter);
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned partial_second_window_period(
    const uint8_t *body, uint32_t rows, unsigned shorter, uint32_t *changed_tail) {
    const uint8_t *first = body + PREFIX_ROWS * ROW_BYTES;
    unsigned first_rows = rows - PREFIX_ROWS;
    const uint8_t *second = body + LAST_ANCHOR_ROW * ROW_BYTES;
    unsigned second_rows = rows - LAST_ANCHOR_ROW;
    /* The caller bounds the longer second window to one to three visible rows. */
    if (!repeated_prefix_at(first, first_rows, 257) ||
        !repeated_prefix_at(first, first_rows, 263) ||
        repeated_prefix_at(second, second_rows, 257) ||
        !memcmp(second, second + 263 * ROW_BYTES, (second_rows - 263) * ROW_BYTES))
        return 0;

    unsigned offset = rows - 263 - PREFIX_ROWS - 1;
    const uint8_t *predecessor = body + offset * ROW_BYTES;
    bool matches_257 = repeated_prefix_at(predecessor, rows - offset, 257);
    bool matches_263 = repeated_prefix_at(predecessor, rows - offset, 263);
    if (matches_257 == matches_263 || next_long_period_hint(body, rows, 258, 263) ||
        compact_short_proof_fits(body, rows, shorter))
        return 0;

    unsigned winner = matches_257 ? 257 : 263;
    unsigned rival = matches_257 ? 263 : 257;
    uint32_t offsets;
    if (compact_overlap_plan(body, rows, winner, &offsets) != ALIGNED_CHANGE_BUDGET ||
        compact_held_changes(body, rows, rival, winner, ALIGNED_CHANGE_BUDGET) !=
            ALIGNED_CHANGE_BUDGET)
        return 0;
    *changed_tail = offsets;
    return winner;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) bool earlier_windows_support_257(
    const uint8_t *body, uint32_t rows, unsigned shorter, uint32_t *changed_tail) {
    if (rows <= 259) {
        enum { SHORT_STRIDE = 128 };
        /* The one or two visible rows cover the entire stride-257 overlap. */
        if (shorter != SHORT_STRIDE || memcmp(body, body + 257 * ROW_BYTES, (rows - 257) * ROW_BYTES))
            return false;

        /* The final 128 rows are the seed, so only its preceding rows can differ. */
        unsigned seed_row = rows - SHORT_STRIDE;
        const uint8_t *seed = body + seed_row * ROW_BYTES;
        unsigned changes = 0;
        for (unsigned row = 0; row < seed_row; ++row) {
            unsigned phase = (row + 2 * SHORT_STRIDE - seed_row) % SHORT_STRIDE;
            changes += memcmp(body + row * ROW_BYTES, seed + phase * ROW_BYTES, ROW_BYTES) != 0;
            if (changes > ROTATED_REFRESH_CHANGE_BUDGET) {
                *changed_tail = 0;
                return true;
            }
        }
        return false;
    }
    if (rows <= 263) {
        /* At 260 the three visible offset-0 rows cover the entire overlap. */
        if ((rows <= 262 && shorter != 128) || shorter > MAX_RECORD_PERIOD ||
            memcmp(body, body + 257 * ROW_BYTES, (rows - 257) * ROW_BYTES) ||
            compact_short_proof_fits(body, rows, shorter))
            return false;
        *changed_tail = 0;
        return true;
    }
    const uint8_t *first = body + PREFIX_ROWS * ROW_BYTES;
    unsigned first_rows = rows - PREFIX_ROWS;
    const uint8_t *second = body + LAST_ANCHOR_ROW * ROW_BYTES;
    unsigned longer_first_visible = first_rows > 263 ? first_rows - 263 : 0;
    unsigned shorter_second_visible = rows > 257 + LAST_ANCHOR_ROW ? rows - 257 - LAST_ANCHOR_ROW : 0;
    if (longer_first_visible > PREFIX_ROWS)
        longer_first_visible = PREFIX_ROWS;
    if (shorter_second_visible > PREFIX_ROWS)
        shorter_second_visible = PREFIX_ROWS;
    unsigned shorter_first_visible = first_rows - 257;
    if (shorter_first_visible > PREFIX_ROWS)
        shorter_first_visible = PREFIX_ROWS;
    if (memcmp(first, first + 257 * ROW_BYTES, shorter_first_visible * ROW_BYTES) ||
        (longer_first_visible &&
         memcmp(first, first + 263 * ROW_BYTES, longer_first_visible * ROW_BYTES)) ||
        (shorter_second_visible &&
         !memcmp(second, second + 257 * ROW_BYTES, shorter_second_visible * ROW_BYTES)) ||
        !repeated_prefix_at(body, rows, 257) || repeated_prefix_at(body, rows, 263))
        return false;

    unsigned offset = first_rows > 263 ? first_rows - 263 : 0;
    /* At length 271 the latest common window is the shared first prefix. */
    if (offset == PREFIX_ROWS)
        --offset;
    const uint8_t *predecessor = body + offset * ROW_BYTES;
    if ((offset && (!repeated_prefix_at(predecessor, rows - offset, 257) ||
                    repeated_prefix_at(predecessor, rows - offset, 263))) ||
        next_long_period_hint(body, rows, 258, 263) || compact_short_proof_fits(body, rows, shorter))
        return false;

    uint32_t offsets;
    /* The offset-0 and first-prefix windows certify all seven comparisons at 264. */
    unsigned shorter_budget = first_rows - 257 - shorter_first_visible;
    if (shorter_budget > ALIGNED_CHANGE_BUDGET)
        shorter_budget = ALIGNED_CHANGE_BUDGET;
    /* At lengths 264–267 the change count covers the entire stride-263 overlap. */
    unsigned longer_budget = rows - 263;
    if (longer_budget > ALIGNED_CHANGE_BUDGET)
        longer_budget = ALIGNED_CHANGE_BUDGET;
    if (compact_overlap_plan(body, rows, 257, &offsets) != shorter_budget ||
        compact_overlap_changes(body, rows, 263) != longer_budget)
        return false;
    *changed_tail = offsets;
    return true;
}

static inline bool corroborated_short_proof_fits(const uint8_t *body, uint32_t rows, unsigned shorter) {
    /* Sample the same two windows inside the overlap of every supported long stride. */
    if (!shorter)
        return false;
    unsigned overlap = rows - MAX_PACKED_PERIOD;
    return matches_late_recurrence(body, rows, shorter, overlap / 2, overlap - PREFIX_ROWS) &&
           short_proof_seed_fits(body, rows, shorter);
}

static __attribute__((cold, noinline)) unsigned distinguish_long_periods(
    const uint8_t *body, uint32_t rows, unsigned preferred, unsigned rival, unsigned shorter) {
    if (rows < MIN_CORROBORATED_ROWS)
        return preferred;
    unsigned overlap = rows - MAX_PACKED_PERIOD;
    unsigned middle = overlap / 2;
    unsigned end = overlap - PREFIX_ROWS;
    if (corroborated_short_proof_fits(body, rows, shorter))
        return shorter;
    unsigned match = matches_late_recurrence(body, rows, preferred, middle, end) ? preferred : 0;
    for (unsigned period = rival; period;
         period = next_long_period_hint(body, rows, period + 1, preferred)) {
        if (!matches_late_recurrence(body, rows, period, middle, end))
            continue;
        if (match)
            return distinguish_tied_periods(body, rows, preferred, match, period);
        match = period;
    }
    return match ? match : preferred;
}

static __attribute__((cold, noinline)) unsigned check_later_long_periods(
    const uint8_t *body, uint32_t rows, unsigned first) {
    unsigned rival = next_long_period_hint(body, rows, first + 1, 0);
    return rival ? distinguish_long_periods(body, rows, first, rival, 0) : first;
}

unsigned refine_long_bootstrap_hint(const uint8_t *body, uint32_t rows, unsigned first) {
    return check_later_long_periods(body, rows, first);
}
#endif

#ifdef WIDE_PACKED_WINDOW_ENTRY
static inline bool bootstrap_fits(const stream_window *window, uint32_t rows) {
    /* Leave room for the largest period the scan can propose before spending this refill. */
    unsigned longest = rows - 2 * PREFIX_ROWS;
    if ((rows >= MIN_EARLIER_WINDOW_ROWS && rows < 263 + 2 * PREFIX_ROWS) || longest > MAX_PACKED_PERIOD)
        longest = MAX_PACKED_PERIOD;
    return window->end - window->start + longest * ROW_BYTES <= WINDOW_INPUT_BYTES;
}
#endif

#ifdef WIDE_FULL_WINDOW_PERIOD

#ifdef WIDE_PACKED_WINDOW_ENTRY
typedef retention_result (*window_continuation)(
    const uint8_t *, uint32_t, const divisor *, tangent_cache *, row_cache *, stream_window *,
    int, uint32_t, const uint8_t *, saved_period, saved_period);
extern __attribute__((cold)) retention_result replay_packed_full_continuation(
    const uint8_t *, uint32_t, const divisor *, tangent_cache *, row_cache *, stream_window *,
    int, uint32_t, const uint8_t *, saved_period, saved_period);
extern __attribute__((cold)) retention_result replay_repartitioned_full_continuation(
    const uint8_t *, uint32_t, const divisor *, tangent_cache *, row_cache *, stream_window *,
    int, uint32_t, const uint8_t *, saved_period, saved_period);
#endif

extern __attribute__((cold)) retention_result replay_full_continuation(
    const uint8_t *, uint32_t, const divisor *, tangent_cache *, row_cache *, stream_window *,
    int, uint32_t, const uint8_t *, saved_period, saved_period);
#ifdef WIDE_FULL_WINDOW_CONTINUATION
#ifdef WIDE_LATE_WINDOW_CONTINUATION
typedef enum { RETAIN_OLDER_FIRST, RETAIN_NEWER_FIRST, RETAIN_COPY_CONFLICT } retained_copy_order;

static inline bool spans_overlap(size_t left, size_t left_bytes, size_t right, size_t right_bytes) {
    return left < right + right_bytes && right < left + left_bytes;
}

static retained_copy_order order_retained_copies(size_t older, size_t older_bytes,
                                                 size_t newer, size_t newer_bytes) {
    if (!older_bytes || older_bytes > RETAINED_PERIOD_BYTES ||
        !newer_bytes || newer_bytes > RETAINED_PERIOD_BYTES ||
        older > WINDOW_BYTES - older_bytes || newer > WINDOW_BYTES - newer_bytes)
        return RETAIN_COPY_CONFLICT;

    /* The first destination must leave the second source intact. */
    if (!spans_overlap(WINDOW_INPUT_BYTES, older_bytes, newer, newer_bytes))
        return RETAIN_OLDER_FIRST;
    if (!spans_overlap(WINDOW_INPUT_BYTES + RETAINED_PERIOD_BYTES, newer_bytes,
                       older, older_bytes))
        return RETAIN_NEWER_FIRST;
    return RETAIN_COPY_CONFLICT;
}
#endif

#ifdef WIDE_REFRESH_WINDOW_CONTINUATION
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
enum { MIN_WINDOW_INPUT_BYTES = WINDOW_BYTES - 2 * (MIN_CORROBORATED_ROWS - 1) * ROW_BYTES };
_Static_assert(MIN_WINDOW_INPUT_BYTES >= STREAM_MAX_ROWS * ROW_BYTES,
               "the repartitioned input span must fit a complete record body");

static __attribute__((cold, noinline, section(".period_tie_text"))) bool replay_repeated_seed(
    const uint8_t *table, uint32_t points, const uint8_t *seed, unsigned period,
    const divisor *d, tangent_cache *cache, row_cache *verified) {
    enum { MAX_RUNS = 16 };
    for (unsigned runs = 0; runs < MAX_RUNS && period > 1; ++runs) {
        if (!replay_certificate(table, points, seed, 1, d, NULL, cache, verified))
            return false;
        const uint8_t *next = seed + ROW_BYTES;
        if (memcmp(seed, next, (period - 1) * ROW_BYTES) == 0)
            return true;
        /* Every equal adjacent pair extends the already verified run. */
        unsigned count = 1;
        if (!memcmp(seed, next, ROW_BYTES))
            count += first_changed_row(next, next + ROW_BYTES, period - 2) + 1;
        seed += count * ROW_BYTES;
        period -= count;
    }
    return replay_certificate(table, points, seed, period, d, NULL, cache, verified);
}

static bool replay_compact_prefix(const uint8_t *table, uint32_t points, const uint8_t *seed,
                                  unsigned rows, const divisor *d, tangent_cache *cache,
                                  row_cache *verified, bool latest_window, bool disjoint_windows) {
    enum { BLOCK = 263 - 257 };
    unsigned displaced = 0;
    if (latest_window && rows >= 3 * BLOCK) {
        if (!memcmp(seed, seed + BLOCK * ROW_BYTES, BLOCK * ROW_BYTES) &&
            !memcmp(seed + ROW_BYTES, seed + (2 * BLOCK + 1) * ROW_BYTES, (BLOCK - 1) * ROW_BYTES))
            displaced = 2 * BLOCK;
        else if (disjoint_windows && !memcmp(seed, seed + 2 * BLOCK * ROW_BYTES, BLOCK * ROW_BYTES) &&
                 !memcmp(seed, seed + BLOCK * ROW_BYTES, 2 * ROW_BYTES) &&
                 !memcmp(seed + 3 * ROW_BYTES, seed + (BLOCK + 3) * ROW_BYTES, (BLOCK - 3) * ROW_BYTES))
            displaced = BLOCK + 2;
    }
    if (displaced) {
        /* The first block and the one displaced row cover all three blocks. */
        if (!replay_certificate(table, points, seed, BLOCK, d, NULL, cache, verified) ||
            !replay_certificate(table, points, seed + displaced * ROW_BYTES, 1,
                                d, NULL, cache, verified))
            return false;
        unsigned checked = 3 * BLOCK;
        for (; rows - checked >= BLOCK &&
               !memcmp(seed, seed + checked * ROW_BYTES, BLOCK * ROW_BYTES); checked += BLOCK)
            continue;
        return checked == rows || replay_repeated_seed(table, points, seed + checked * ROW_BYTES,
                                                       rows - checked, d, cache, verified);
    }
    for (unsigned block = 2; block <= 8 && 3 * block <= rows; ++block) {
        if (memcmp(seed, seed + block * ROW_BYTES, 2 * block * ROW_BYTES))
            continue;
        if (!replay_certificate(table, points, seed, block, d, NULL, cache, verified))
            return false;
        uint32_t checked = 3 * block;
        uint32_t remaining = rows - checked;
        const uint8_t *prefix = seed + (checked - block) * ROW_BYTES;
        const uint8_t *tail = seed + checked * ROW_BYTES;
        if (!memcmp(prefix, tail, remaining * ROW_BYTES))
            return true;
        checked += first_changed_row(prefix, tail, remaining);
        return replay_repeated_seed(table, points, seed + checked * ROW_BYTES,
                                    rows - checked, d, cache, verified);
    }
    return replay_repeated_seed(table, points, seed, rows, d, cache, verified);
}

static bool replay_compact_seed(const uint8_t *table, uint32_t points, const uint8_t *seed,
                                unsigned period, const divisor *d, tangent_cache *cache,
                                row_cache *verified, uint32_t hints[2], bool latest_window,
                                bool disjoint_windows) {
    if (latest_window && period == 263 &&
        !memcmp(seed, seed + 257 * ROW_BYTES, (263 - 257) * ROW_BYTES)) {
        /* The six terminal seed rows are exact copies of the checked prefix. */
        period = 257;
    }
    unsigned stride = repeated_record_stride(seed + PREFIX_ROWS * ROW_BYTES, period - PREFIX_ROWS);
    if (stride) {
        if (!replay_compact_prefix(table, points, seed, stride, d, cache, verified, latest_window,
                                   disjoint_windows))
            return false;
        if (replay_sparse_spans_with_hints(table, points, d, cache, verified, seed, seed, period,
                                           stride, 0, stride, LONG_REPLAY_CHANGE_BUDGET, hints))
            return true;
    }
    return replay_repeated_seed(table, points, seed, period, d, cache, verified);
}

/* Decline replacement on an exact rotation or exhaustion of the full-comparison budget. */
static bool distinct_retained_seed(const uint8_t *reference, const uint8_t *seed,
                                   unsigned period) {
    uint32_t anchor = read_word(seed + sizeof(uint32_t));
    unsigned anchor_matches = 0;
    for (unsigned shift = 0; shift < period; ++shift) {
        const uint8_t *row = reference + shift * ROW_BYTES;
        if (read_word(row + sizeof(uint32_t)) != anchor ||
            !matches_rotated_pair(reference, seed, period, shift))
            continue;
        unsigned separator = shift + PREFIX_ROWS;
        if (separator >= period)
            separator -= period;
        if (!matches_rotated_pair(reference, seed + PREFIX_ROWS * ROW_BYTES, period, separator))
            continue;
        separator = shift + SEPARATING_ROW;
        if (separator >= period)
            separator -= period;
        if (memcmp(reference + separator * ROW_BYTES, seed + SEPARATING_ROW * ROW_BYTES, ROW_BYTES))
            continue;
        /* The first candidate retains the direct proof path. Filter repeated candidates. */
        if (anchor_matches) {
            unsigned neighbor = separator + 1 < period ? separator + 1 : 0;
            if (memcmp(reference + neighbor * ROW_BYTES,
                       seed + (SEPARATING_ROW + 1) * ROW_BYTES, ROW_BYTES))
                continue;
            unsigned later = neighbor + 1 < period ? neighbor + 1 : 0;
            if (!matches_rotated_pair(reference, seed + LATER_ROW * ROW_BYTES, period, later))
                continue;
            later += LAST_ANCHOR_ROW - LATER_ROW;
            if (later >= period)
                later -= period;
            if (!matches_rotated_pair(reference, seed + LAST_ANCHOR_ROW * ROW_BYTES, period, later))
                continue;
        }
        if (matches_rotation(reference, seed, period, shift) || ++anchor_matches == 32)
            return false;
    }
    return true;
}
#endif

static inline __attribute__((always_inline)) bool prove_retained_period(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, stream_window *window,
    retained_periods *retained, unsigned period, uint32_t changed_tail) {
    bool same_period = period == retained->slots[0].period || period == retained->slots[1].period;
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    unsigned keep = retained->recent;
    unsigned keep_bytes = retained->slots[keep].period * ROW_BYTES;
    unsigned new_bytes = period * ROW_BYTES;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    if (retained->slots[keep].record_rows)
        keep_bytes = retained->slots[keep].record_rows * ROW_BYTES;
    /* A compact aligned reference can share its reserved seed with the checked tail. */
    unsigned record_rows = 0;
    uint32_t record_hints[2] = {rows, rows};
    if ((!keep_bytes || retained->slots[keep].period > MAX_RECORD_PERIOD) &&
        period > MAX_RECORD_PERIOD && rows >= period && rows < MIN_CORROBORATED_ROWS) {
        record_rows = rows;
        new_bytes = rows * ROW_BYTES;
    }
    if (period <= PREFIX_ROWS || (period <= MAX_RECORD_PERIOD && same_period))
#else
    if (period <= PREFIX_ROWS || new_bytes + keep_bytes > WINDOW_BYTES - WINDOW_INPUT_BYTES ||
        same_period)
#endif
#else
    if (period <= PREFIX_ROWS || period > MAX_RECORD_PERIOD || same_period)
#endif
        return false;

    /* Start beyond both possibly changed prefixes. The full seed wraps within the record. */
    unsigned offset = period + PREFIX_ROWS;
    unsigned phase = period - PREFIX_ROWS;
    unsigned budget = ROTATED_REFRESH_CHANGE_BUDGET;
#ifdef WIDE_HALF_WINDOW_CONTINUATION
    bool aligned = period >= MAX_RECORD_PERIOD - 1 && rows < offset + period;
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    if (period > MAX_RECORD_PERIOD) {
        /* Only the first complete period fits. Check any leading changes exactly. */
        aligned = true;
        offset = 0;
        phase = 0;
        budget = ALIGNED_CHANGE_BUDGET;
    } else
#endif
    if (aligned) {
        /* The second complete period can contain a changed leading row. */
        offset = period;
        phase = 0;
        budget = ALIGNED_CHANGE_BUDGET;
    }
#endif
    if (rows < offset + period)
        return false;
    const uint8_t *reference = body + offset * ROW_BYTES;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    unsigned capacity = retained->input_capacity;
    unsigned limit = WINDOW_BYTES - keep_bytes - new_bytes;
    if (capacity > limit)
        capacity = limit;
    size_t unread = window->end - window->start;
    bool compact = window->end > capacity;
    if (capacity < MIN_WINDOW_INPUT_BYTES || (compact && new_bytes + unread > capacity))
        return false;
    if (same_period) {
        const uint8_t *reserve = window->data + retained->input_capacity;
        for (unsigned slot = 0; slot < 2; ++slot) {
            retained_period candidate = retained->slots[slot];
            bool distinct_pair = candidate.record_rows && !candidate.adjacent_equal &&
                (!memcmp(reference, reference + ROW_BYTES, ROW_BYTES) ||
                 !memcmp(reference + 2 * ROW_BYTES, reference + 3 * ROW_BYTES, ROW_BYTES));
            if (candidate.period == period && !distinct_pair &&
                !distinct_retained_seed(reserve + candidate.reserve_offset, reference, period))
                return false;
        }
    }
#endif
    bool seed_verified;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    bool latest_window = changed_tail != UINT32_MAX && rows < 263 + COMPACT_EARLIER_ANCHOR_ROW + PREFIX_ROWS;
    bool disjoint_windows = latest_window && rows <= 263 + LAST_ANCHOR_ROW;
    if (period > MAX_RECORD_PERIOD && rows < MIN_CORROBORATED_ROWS &&
        (!memcmp(reference, reference + ROW_BYTES, ROW_BYTES) ||
         !memcmp(reference + ROW_BYTES, reference + 2 * ROW_BYTES, ROW_BYTES)))
        seed_verified = replay_compact_seed(table, points, reference, period, d, cache, verified, record_hints,
                                           latest_window, disjoint_windows);
    else if ((period > MAX_RECORD_PERIOD || keep_bytes > RETAINED_PERIOD_BYTES) &&
             memcmp(reference, reference + ROW_BYTES, (PREFIX_ROWS - 1) * ROW_BYTES) == 0)
        seed_verified = replay_repeated_seed(table, points, reference, period, d, cache, verified);
    else if (period > MAX_RECORD_PERIOD && rows < MIN_CORROBORATED_ROWS && !keep_bytes)
        seed_verified = replay_certificate(table, points, reference, period, d, NULL, cache, NULL);
    else
#endif
        seed_verified = replay_certificate(table, points, reference, period, d, NULL, cache, verified);
    /* A verified aligned seed already covers its leading period. */
    unsigned checked_rows = reference == body && !phase ? period : 0;
    if (!seed_verified)
        return false;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    if (changed_tail != UINT32_MAX) {
        /* The offsets are increasing. Zero can occur first, before a nonzero offset. */
        const uint8_t *checked_anchor = reference + LAST_ANCHOR_ROW * ROW_BYTES;
        const uint8_t *checked_tail = NULL;
        bool partial_second = rows < 263 + LAST_ANCHOR_ROW + PREFIX_ROWS;
        for (; changed_tail; changed_tail >>= 8) {
            const uint8_t *row = body + (period + (changed_tail & UINT8_MAX)) * ROW_BYTES;
            if ((latest_window && !memcmp(row, checked_anchor, ROW_BYTES)) ||
                (checked_tail && !memcmp(row, checked_tail, ROW_BYTES)))
                continue;
            if (!replay_certificate(table, points, row, 1, d, NULL, cache, verified))
                return false;
            /* Only exact copies can reuse this changed row's arithmetic check. */
            if (partial_second)
                checked_tail = row;
        }
    } else
#else
    (void)changed_tail;
#endif
    if (!replay_sparse_spans(table, points, d, cache, verified, reference, body, rows,
                             period, phase, checked_rows, budget)) {
        return false;
    }

#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    /* Move the kept block before its old bytes can be overwritten by the new one. */
    unsigned slot = keep ^ 1;
    unsigned keep_offset = keep ? new_bytes : 0;
    unsigned new_offset = slot ? keep_bytes : 0;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    /* The seed is wholly consumed. Preserve it before moving the unread suffix. */
    if (compact) {
        memmove(window->data, reference, new_bytes);
        memmove(window->data + new_bytes, window->data + window->start, unread);
        reference = window->data;
        window->start = new_bytes;
        window->end = new_bytes + unread;
    }
    uint8_t *old_reserve = window->data + retained->input_capacity;
    uint8_t *reserve = window->data + capacity;
    /* The second slot ends at the fixed edge of the staging buffer. */
    keep_offset = keep ? WINDOW_BYTES - capacity - keep_bytes : 0;
    new_offset = slot ? WINDOW_BYTES - capacity - new_bytes : 0;
    const uint8_t *old_seed = old_reserve + retained->slots[keep].reserve_offset;
    if (keep_bytes && reserve + keep_offset != old_seed)
        memmove(reserve + keep_offset, old_seed, keep_bytes);
    retained->input_capacity = capacity;
#else
    uint8_t *reserve = window->data + WINDOW_INPUT_BYTES;
    memmove(reserve + keep_offset, reserve + retained->slots[keep].reserve_offset, keep_bytes);
#endif
    memcpy(reserve + new_offset, reference, new_bytes);
    retained->slots[keep].reserve_offset = keep_offset;
    retained->slots[slot] = (retained_period){.period = period, .shift = phase,
                                            .aligned_seed = aligned, .reserve_offset = new_offset};
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    retained->slots[slot].record_rows = record_rows;
    retained->slots[slot].record_hints[0] = record_hints[0];
    retained->slots[slot].record_hints[1] = record_hints[1];
    if (period > MAX_RECORD_PERIOD || keep_bytes > RETAINED_PERIOD_BYTES) {
        const uint8_t *seed = reserve + new_offset;
        uint64_t anchor_bits = 0;
        uint64_t previous_bit = retained_anchor_bit(seed + (period - 1) * ROW_BYTES);
        const uint8_t *previous = seed + (period - 1) * ROW_BYTES;
        bool adjacent_equal = false;
        for (unsigned row = 0; row < period; ++row) {
            const uint8_t *current = seed + row * ROW_BYTES;
            uint64_t bit = retained_anchor_bit(current);
            if (bit == previous_bit && !adjacent_equal)
                adjacent_equal = !memcmp(previous, current, ROW_BYTES);
            anchor_bits |= bit;
            previous = current;
            previous_bit = bit;
        }
        retained->slots[slot].anchor_bits = anchor_bits;
        retained->slots[slot].adjacent_equal = adjacent_equal;
    }
#endif
    retained->recent = slot;
#else
    /* The checked seed is in the input span. Replace only the least recently matched slot. */
    store_retained_period(window, retained, reference, period);
    retained->slots[retained->recent].shift = phase;
#ifdef WIDE_HALF_WINDOW_CONTINUATION
    retained->slots[retained->recent].aligned_seed = aligned;
#endif
#endif
    return true;
}

#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
static __attribute__((cold, noinline)) unsigned corroborate_long_period(
    const uint8_t *body, uint32_t rows, unsigned period, unsigned held_period,
    uint32_t *changed_tail) {
    if (!period) {
        unsigned first = long_period_hint(body, rows);
        return first && first < MAX_PACKED_PERIOD ? check_later_long_periods(body, rows, first) : first;
    }
    if (rows > 263 + LAST_ANCHOR_ROW && rows < 263 + LAST_ANCHOR_ROW + PREFIX_ROWS &&
        (held_period == 257 || held_period == 263) && period <= (rows - PREFIX_ROWS) / 2) {
        unsigned winner = partial_second_window_period(body, rows, period, changed_tail);
        if (winner)
            return winner;
    }
    /* Below 260 the complete short seed starts before the usual prefix offset. */
    if (rows >= 258 && rows <= 263 + LAST_ANCHOR_ROW &&
        (held_period == 257 || held_period == 263) && period <= (rows - PREFIX_ROWS + 2 * (rows <= 259)) / 2 &&
        earlier_windows_support_257(body, rows, period, changed_tail))
        return 257;
    if (period <= MAX_RECORD_PERIOD && rows >= held_period + LAST_ANCHOR_ROW + PREFIX_ROWS &&
        repeated_prefix_at(body + PREFIX_ROWS * ROW_BYTES, rows - PREFIX_ROWS, held_period)) {
        const uint8_t *second_anchor = body + LAST_ANCHOR_ROW * ROW_BYTES;
        unsigned second_rows = rows - LAST_ANCHOR_ROW;
        bool held_corroborates = repeated_prefix_at(second_anchor, second_rows, held_period);
        if (!held_corroborates && rows >= MIN_CORROBORATED_ROWS)
            return period;
        unsigned rival = next_long_period_hint(body, rows, MAX_RECORD_PERIOD + 1, held_period);
        if (!held_corroborates) {
            if (!rival || compact_short_proof_fits(body, rows, period))
                return period;
            bool corroborated = false;
            bool complete = true;
            unsigned fit = 0;
            unsigned fit_changes = 0;
            uint32_t fit_offsets = 0;
            for (; rival; rival = next_long_period_hint(body, rows, rival + 1, held_period)) {
                if (second_rows < rival + PREFIX_ROWS)
                    complete = false;
                bool matches_second = repeated_prefix_at(second_anchor, second_rows, rival);
                if (matches_second)
                    corroborated = true;
                else if (corroborated || fit == AMBIGUOUS_WITNESS)
                    continue;
                uint32_t offsets = 0;
                unsigned changes = matches_second ? compact_overlap_changes(body, rows, rival) :
                                   compact_overlap_plan(body, rows, rival, &offsets);
                if (changes > ALIGNED_CHANGE_BUDGET)
                    continue;
                if (matches_second)
                    return rival;
                fit = fit ? AMBIGUOUS_WITNESS : rival;
                fit_changes = changes;
                fit_offsets = offsets;
            }
            if (corroborated || fit == AMBIGUOUS_WITNESS)
                return period;
            unsigned held_changes = compact_held_changes(body, rows, held_period, fit, fit_changes);
            if (fit) {
                if (held_changes > ALIGNED_CHANGE_BUDGET)
                    return second_rows >= fit + PREFIX_ROWS ? fit : period;
                unsigned anchor_row = COMPACT_THIRD_ANCHOR_ROW;
                /* Keep complete offset-22 evidence authoritative. */
                if (rows < 263 + COMPACT_THIRD_ANCHOR_ROW + PREFIX_ROWS &&
                    ((held_period == 257 && fit == 263) || (held_period == 263 && fit == 257))) {
                    if (rows < 263 + LAST_ANCHOR_ROW + PREFIX_ROWS)
                        return period;
                    unsigned latest = rows - 263 - PREFIX_ROWS;
                    /* At the boundary, the latest window is the second miss. */
                    if (latest == LAST_ANCHOR_ROW)
                        anchor_row = LAST_ANCHOR_ROW - 1;
                    else
                        anchor_row = latest < COMPACT_EARLIER_ANCHOR_ROW ? latest : COMPACT_EARLIER_ANCHOR_ROW;
                }
                const uint8_t *third_anchor = body + anchor_row * ROW_BYTES;
                unsigned third_rows = rows - anchor_row;
                if (complete && held_changes == ALIGNED_CHANGE_BUDGET &&
                    fit_changes == ALIGNED_CHANGE_BUDGET &&
                    third_rows >= held_period + PREFIX_ROWS && third_rows >= fit + PREFIX_ROWS) {
                    bool rival_matches = repeated_prefix_at(third_anchor, third_rows, fit);
                    bool held_matches = repeated_prefix_at(third_anchor, third_rows, held_period);
                    if (rival_matches && !held_matches) {
                        *changed_tail = fit_offsets;
                        return fit;
                    }
                    if (held_matches && !rival_matches) {
                        uint32_t held_offsets;
                        if (compact_overlap_plan(body, rows, held_period, &held_offsets) ==
                            ALIGNED_CHANGE_BUDGET) {
                            *changed_tail = held_offsets;
                            return held_period;
                        }
                    }
                }
                return period;
            }
            /* Keep the short nomination if any second window is incomplete. */
            return complete && held_changes <= ALIGNED_CHANGE_BUDGET ? held_period : period;
        }
        if (rival && rows >= MIN_CORROBORATED_ROWS)
            return distinguish_long_periods(body, rows, held_period, rival, period);
        /* Without late rival witnesses, compare proof budgets directly. */
        if (aligned_overlap_fits(body, rows, held_period))
            return held_period;
        for (; rival; rival = next_long_period_hint(body, rows, rival + 1, held_period))
            if (aligned_overlap_fits(body, rows, rival))
                return rival;
        return corroborated_short_proof_fits(body, rows, period) ? period : held_period;
    }
    if (period <= MAX_RECORD_PERIOD || period == MAX_PACKED_PERIOD)
        return period;
    return check_later_long_periods(body, rows, period);
}
#endif

static __attribute__((noinline)) bool refresh_retained_period(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, stream_window *window,
    retained_periods *retained) {
    if (rows <= PREFIX_ROWS)
        return false;
    const uint8_t *probe = body + PREFIX_ROWS * ROW_BYTES;
    uint32_t probe_rows = rows - PREFIX_ROWS;
    uint32_t changed_tail = UINT32_MAX;
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    unsigned fixed = repeated_record_stride(probe, probe_rows);
    unsigned period = fixed ? fixed : scan_stride_up_to(probe, probe_rows, MAX_PACKED_PERIOD);
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    /* A short repeated prefix can hide a recurrence of the retained long period. */
    unsigned held_period = retained->slots[retained->recent].period;
    if (held_period > MAX_RECORD_PERIOD)
        period = corroborate_long_period(body, rows, period, held_period, &changed_tail);
#endif
#else
    unsigned period = record_stride_hint(probe, probe_rows);
#endif
    return prove_retained_period(table, points, d, cache, verified, body, rows, window, retained, period, changed_tail);
}
#endif

static inline __attribute__((always_inline)) retention_result replay_retained_window(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, stream_window *window, int fd, size_t chunk_cap, uint32_t remaining,
    const uint8_t *id, unsigned fallback_stride, retained_periods *retained
#ifdef WIDE_REFRESH_WINDOW_CONTINUATION
    , uint64_t refresh_refill
#endif
) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    verified_seed compact = {0};
    const uint8_t *last_compact_body = NULL;
    uint32_t last_compact_rows = 0;
    uint64_t last_compact_refill = 0;
    uint32_t compact_hints[2] = {UINT32_MAX, UINT32_MAX};
#endif
    for (; remaining; --remaining) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        uint32_t compact_rows = retained->slots[0].record_rows;
        if (compact_rows && compact_rows == retained->slots[1].record_rows) {
            const uint8_t *reserve = window->data + retained->input_capacity;
            size_t frame_bytes = HEADER_BYTES + compact_rows * ROW_BYTES;
            while (remaining && window->end - window->start >= frame_bytes) {
                const uint8_t *frame = window->data + window->start;
                if (stream_rows(frame, id) != compact_rows)
                    break;
                const uint8_t *record = frame + HEADER_BYTES;
                if (!replay_reserved_compact(table, points, d, cache, verified, record,
                                             compact_rows, reserve, retained, retained->recent) &&
                    !replay_reserved_compact(table, points, d, cache, verified, record,
                                             compact_rows, reserve, retained, retained->recent ^ 1))
                    break;
                window->start += frame_bytes;
                --remaining;
            }
            if (!remaining)
                break;
        }
        unsigned capacity = retained->input_capacity;
        /* Leave room for an aligned rival on the first refill after compact bootstrap. */
        if (retained->slots[retained->recent].record_rows &&
            !retained->slots[retained->recent ^ 1].period)
            capacity = MIN_WINDOW_INPUT_BYTES;
#else
        unsigned capacity = WINDOW_INPUT_BYTES;
#endif
        const uint8_t *header = pull_window_capacity(window, fd, HEADER_BYTES, chunk_cap, capacity);
        if (!header)
            return RETENTION_REJECTED;
        uint32_t rows = stream_rows(header, id);
        if (!rows)
            return RETENTION_REJECTED;
        const uint8_t *body = pull_window_capacity(window, fd, (size_t)rows * ROW_BYTES,
                                                   chunk_cap, capacity);
        if (!body)
            return RETENTION_REJECTED;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        if (rows == last_compact_rows && window->refills == last_compact_refill &&
            replay_compact_body(table, points, d, cache, verified, last_compact_body,
                                body, rows, compact_hints))
            continue;
        /* A compact record can use exact block replay while refresh is unavailable. */
        unsigned recent = retained->recent;
        if (rows > PREFIX_ROWS && rows < MIN_CORROBORATED_ROWS &&
            refresh_refill == window->refills &&
            retained->slots[recent].period > MAX_RECORD_PERIOD &&
            !retained->slots[recent ^ 1].period) {
            unsigned stride = repeated_record_stride(body + PREFIX_ROWS * ROW_BYTES,
                                                     rows - PREFIX_ROWS);
            if (stride) {
                bool copied = stride == compact.period &&
                    replay_sparse_spans(table, points, d, cache, verified,
                                        window->data + compact.offset, body, rows,
                                        stride, 0, 0, ROTATED_REFRESH_CHANGE_BUDGET);
                if (!copied) {
                    if (!replay_record_stride(table, points, body, rows, d, NULL, cache, verified, stride))
                        return RETENTION_REJECTED;
                    /* This second copy was checked by the exact replay in the current refill. */
                    if (rows >= 2 * stride)
                        compact = (verified_seed){stride, (unsigned)(body - window->data) + stride * ROW_BYTES};
                }
                last_compact_body = body;
                last_compact_rows = rows;
                last_compact_refill = window->refills;
                compact_hints[0] = compact_hints[1] = rows;
                continue;
            }
        }
#endif
        if (replay_retained_period(table, points, d, cache, verified, body, rows, window, retained)) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
            /* Reuse only complete bodies verified in the current input span. */
            const retained_period *slots = retained->slots;
            if (!slots[retained->recent].record_rows && rows < MIN_CORROBORATED_ROWS &&
                slots[0].period > MAX_RECORD_PERIOD && slots[1].period > MAX_RECORD_PERIOD &&
                slots[0].period != slots[1].period) {
                last_compact_body = body;
                last_compact_rows = rows;
                last_compact_refill = window->refills;
                compact_hints[0] = compact_hints[1] = rows;
            }
#endif
            continue;
        }
#ifdef WIDE_REFRESH_WINDOW_CONTINUATION
        if (refresh_refill != window->refills) {
            refresh_refill = window->refills;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
            compact.period = 0;
            last_compact_rows = 0;
            size_t end_before_refresh = window->end;
#endif
            if (refresh_retained_period(table, points, d, cache, verified, body, rows, window, retained)) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
                const retained_period *slots = retained->slots;
                if (!slots[retained->recent].record_rows &&
                    end_before_refresh <= retained->input_capacity && rows < MIN_CORROBORATED_ROWS && slots[0].period > MAX_RECORD_PERIOD &&
                    slots[1].period > MAX_RECORD_PERIOD && slots[0].period != slots[1].period) {
                    last_compact_body = body;
                    last_compact_rows = rows;
                    last_compact_refill = window->refills;
                    compact_hints[0] = compact_hints[1] = rows;
                }
#endif
                continue;
            }
        }
#endif
        if (!replay_record(table, points, body, rows, d, NULL, cache, verified, fallback_stride))
            return RETENTION_REJECTED;
    }
    return window->start == window->end && read_retry(fd, window->data, 1) == 0 ?
           RETENTION_ACCEPTED : RETENTION_REJECTED;
}

#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
retention_result replay_long_continuation(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, unsigned period,
    stream_window *window, int fd, size_t chunk_cap, uint32_t remaining, const uint8_t *id,
    saved_period kept) {
    retained_periods retained = {.input_capacity = WINDOW_INPUT_BYTES};
    retained.slots[0] = (retained_period){
        .period = kept.period, .shift = kept.shift, .step = kept.step,
        .reserve_offset = kept.period ?
            (unsigned)(kept.reference - (window->data + WINDOW_INPUT_BYTES)) : 0
    };
    if (!prove_retained_period(table, points, d, cache, verified, body, rows, window, &retained, period, UINT32_MAX))
        return RETENTION_SKIPPED;
    /* Only the retained proofs survive the handoff. Old in-window references are abandoned. */
    return replay_retained_window(table, points, d, cache, verified, window, fd, chunk_cap, remaining,
                                  id, kept.period, &retained, window->refills);
}

#endif

retention_result replay_full_continuation(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, stream_window *window, int fd, uint32_t remaining, const uint8_t *id,
    saved_period older, saved_period newer) {
#ifdef WIDE_LATE_WINDOW_CONTINUATION
    if (window->end != WINDOW_BYTES)
        return RETENTION_SKIPPED;
    retained_copy_order first = order_retained_copies(
        (size_t)(older.reference - window->data), (size_t)older.period * ROW_BYTES,
        (size_t)(newer.reference - window->data), (size_t)newer.period * ROW_BYTES);
    if (first == RETAIN_COPY_CONFLICT)
        return RETENTION_SKIPPED;
#else
    size_t older_end = (size_t)(older.reference - window->data) + older.period * ROW_BYTES;
    size_t newer_end = (size_t)(newer.reference - window->data) + newer.period * ROW_BYTES;
    if (window->end != WINDOW_BYTES || older_end > WINDOW_INPUT_BYTES ||
        newer_end > WINDOW_INPUT_BYTES)
        return RETENTION_SKIPPED;
#endif

    /* Require the unread suffix to end on a record boundary. */
    uint32_t after_window = remaining;
    size_t cursor = window->start;
    while (cursor < window->end && after_window) {
        size_t available = window->end - cursor;
        if (available < HEADER_BYTES)
            return RETENTION_SKIPPED;
        uint32_t rows = stream_rows(window->data + cursor, id);
        size_t bytes = (size_t)rows * ROW_BYTES;
        if (!rows || bytes > available - HEADER_BYTES)
            return RETENTION_SKIPPED;
        cursor += HEADER_BYTES + bytes;
        --after_window;
    }
    if (cursor != window->end || !after_window)
        return RETENTION_SKIPPED;

    saved_period staged[2] = {older, newer};
    unsigned recent = 1;
    while (remaining != after_window) {
        const uint8_t *header = window->data + window->start;
        uint32_t rows = read_word(header + ID_BYTES);
        const uint8_t *body = header + HEADER_BYTES;
        window->start += HEADER_BYTES + (size_t)rows * ROW_BYTES;
        unsigned other = recent ^ 1;
        if (rows >= staged[other].period &&
            replay_saved_period(table, points, d, cache, verified, body, rows, &staged[other]))
            recent = other;
        else if (!(rows >= staged[recent].period &&
                   replay_saved_period(table, points, d, cache, verified, body, rows, &staged[recent])) &&
                 !replay_record(table, points, body, rows, d, NULL, cache, verified, newer.period))
            return RETENTION_REJECTED;
        --remaining;
    }

#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    retained_periods retained = {.input_capacity = WINDOW_INPUT_BYTES};
#else
    retained_periods retained = {0};
#endif
#ifdef WIDE_LATE_WINDOW_CONTINUATION
    /* The full input span is consumed. Each move may overlap its own source. */
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        unsigned slot = first ^ attempt;
        saved_period proved = staged[slot];
        memmove(retained_bytes(window, slot), proved.reference, (size_t)proved.period * ROW_BYTES);
        retained.slots[slot] = (retained_period){.period = proved.period, .shift = proved.shift,
                                                  .step = proved.step};
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
        retained.slots[slot].reserve_offset = slot * RETAINED_PERIOD_BYTES;
#endif
    }
    retained.recent = recent;
#else
    /* The full input span is consumed. Both source blocks end below both destinations. */
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        saved_period proved = staged[recent ^ (attempt == 0)];
        store_retained_period(window, &retained, proved.reference, proved.period);
        retained.slots[retained.recent] = (retained_period){proved.period, proved.shift, proved.step};
    }
#endif
    window->start = window->end = 0;
    return replay_retained_window(table, points, d, cache, verified, window, fd, 0, remaining,
                                  id, newer.period, &retained
#ifdef WIDE_REFRESH_WINDOW_CONTINUATION
                                  , 0
#endif
    );
}
#endif
#endif

static inline __attribute__((always_inline)) bool replay_window(
    const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
    const uint8_t *id, coordinate p, size_t chunk_cap, window_mode mode
#ifdef WIDE_PACKED_WINDOW_ENTRY
    , window_continuation continuation, bool bootstrap
#endif
#ifdef WIDE_CAPPED_WINDOW_ENTRY
    , capped_discovery discovery
#endif
) {
    if (!id || !cert_count || fd < 0 || !valid_table_shape(table, table_bytes, p))
        return false;
    uint32_t points = (uint32_t)(table_bytes / POINT_BYTES);
    divisor d = prepare_divisor(p);
    if (!validate_points(table, points, &d, NULL))
        return false;

    stream_window window;
    window.start = window.end = 0;
    window.refills = 0;
#ifdef WIDE_IN_WINDOW_PERIOD
    window.rotation_retry_refill = 0;
#endif
    const uint8_t *reference = NULL;
    uint32_t reference_rows = 0;
    uint64_t reference_refills = 0;
    unsigned reference_offset = 0;
    uint64_t rotation_miss_refill = 0;
    unsigned previous_shift = 0, step = 0;
    tangent_cache tangents;
    memset(tangents.tags, 0, sizeof(tangents.tags));
    row_cache verified = {0};
    unsigned stride = 0;
    bool learned_after_prefix = false;
#ifdef WIDE_DUAL_WINDOW_PERIOD
    saved_period saved = {0};
#endif
#if defined(WIDE_PERSISTENT_WINDOW_PERIOD) && !defined(WIDE_FULL_WINDOW_PERIOD)
    retained_periods retained = {0};
#endif
#if defined(WIDE_CAPPED_WINDOW_ENTRY) || defined(WIDE_PACKED_WINDOW_ENTRY)
    uint64_t long_retry_refill = 0;
#endif
    uint32_t middle = cert_count / 2;
    for (uint32_t cert = 0; cert < cert_count; ++cert) {
        size_t header_cap = chunk_cap;
#if defined(WIDE_PACKED_WINDOW_ENTRY) || defined(WIDE_CAPPED_WINDOW_ENTRY)
        /* Stage up to three maximum-size compact frames before the next proof. */
        enum { COMPACT_BOOTSTRAP_BYTES = 3 * (HEADER_BYTES + (MIN_CORROBORATED_ROWS - 1) * ROW_BYTES) };
        if (window.refills == 0 &&
#ifdef WIDE_PACKED_WINDOW_ENTRY
            bootstrap &&
#else
            discovery == CAPPED_DISCOVERY_BOOTSTRAP &&
#endif
            (!header_cap || header_cap > WINDOW_BYTES / 2 + HEADER_BYTES))
            header_cap = COMPACT_BOOTSTRAP_BYTES;
#endif
        const uint8_t *header = pull_window(&window, fd, HEADER_BYTES, header_cap);
        if (!header)
            return false;
        uint32_t rows = stream_rows(header, id);
        if (!rows)
            return false;
#if defined(WIDE_PACKED_WINDOW_ENTRY) || defined(WIDE_CAPPED_WINDOW_ENTRY)
        /* Keep the normal warm window for streams outside compact bootstrap. */
        if (header_cap != chunk_cap && window.end == header_cap &&
            (rows < MIN_EARLIER_WINDOW_ROWS || rows >= MIN_CORROBORATED_ROWS)) {
            size_t limit = chunk_cap ? chunk_cap : WINDOW_BYTES;
            ssize_t count = read_retry(fd, window.data + window.end, limit - window.end);
            if (count > 0)
                window.end += (size_t)count;
        }
#endif
        size_t body_bytes = (size_t)rows * ROW_BYTES;
        const uint8_t *body = pull_window(&window, fd, body_bytes, chunk_cap);
        if (!body)
            return false;
#ifdef WIDE_PACKED_WINDOW_ENTRY
        if (bootstrap && rows >= MIN_EARLIER_WINDOW_ROWS &&
            long_retry_refill != window.refills && bootstrap_fits(&window, rows)) {
            long_retry_refill = window.refills;
            unsigned period = bootstrap_long_period_hint(body, rows);
            if (period) {
                if (period < MAX_PACKED_PERIOD)
                    period = refine_long_bootstrap_hint(body, rows, period);
                retention_result result = replay_long_continuation(
                    table, points, &d, &tangents, &verified, body, rows, period, &window,
                    fd, 0, cert_count - cert - 1, id, (saved_period){0});
                if (result != RETENTION_SKIPPED)
                    return result == RETENTION_ACCEPTED;
            }
        }
#endif
#if defined(WIDE_PERSISTENT_WINDOW_PERIOD) && !defined(WIDE_FULL_WINDOW_PERIOD)
        if (retained.slots[retained.recent].period &&
            replay_retained_period(table, points, &d, &tangents, &verified, body, rows,
                                   &window, &retained))
            continue;
#ifdef WIDE_CAPPED_WINDOW_ENTRY
        if (discovery != CAPPED_DISCOVERY_OFF &&
            (discovery == CAPPED_DISCOVERY_BOOTSTRAP || retained.slots[retained.recent].period) &&
            rows >= MIN_EARLIER_WINDOW_ROWS && long_retry_refill != window.refills) {
            long_retry_refill = window.refills;
            unsigned period = bootstrap_long_period_hint(body, rows);
            if (period) {
                if (period < MAX_PACKED_PERIOD)
                    period = refine_long_bootstrap_hint(body, rows, period);
                retained_period seed = retained.slots[retained.recent];
                saved_period kept = {.period = seed.period, .shift = seed.shift, .step = seed.step};
                if (seed.period)
                    kept.reference = retained_bytes(&window, retained.recent);
                retention_result result = replay_long_continuation(
                    table, points, &d, &tangents, &verified, body, rows, period, &window,
                    fd, chunk_cap, cert_count - cert - 1, id, kept);
                if (result != RETENTION_SKIPPED)
                    return result == RETENTION_ACCEPTED;
            }
        }
#endif
#endif
#ifdef WIDE_IN_WINDOW_PERIOD
        unsigned candidate_offset;
#endif
        /* A refill can overwrite the reference even if its address is unchanged. */
        if (mode >= WINDOW_IDENTICAL_REUSE && rows == reference_rows &&
            window.refills == reference_refills &&
            memcmp(reference, body, body_bytes) == 0)
            continue;
        if (mode >= WINDOW_ROTATED_REUSE && stride && rows >= stride &&
            reference_rows >= reference_offset + stride &&
            window.refills == reference_refills && window.refills != rotation_miss_refill) {
            const uint8_t *rotation_reference = reference + reference_offset * ROW_BYTES;
            unsigned prediction = previous_shift + step;
            if (prediction >= stride)
                prediction -= stride;
            unsigned matched_shift;
            uint32_t bad_block = 0;
            if (matches_rotated_rows(rotation_reference, body, rows, stride, prediction, &matched_shift,
                                     mode >= WINDOW_SPARSE_REUSE ? &bad_block : NULL) ||
                (mode >= WINDOW_SPARSE_REUSE &&
                 replay_sparse_rotation(table, points, &d, &tangents, &verified,
                                        rotation_reference, body, rows, stride, prediction,
                                        &matched_shift, bad_block, mode))) {
                step = matched_shift >= previous_shift ? matched_shift - previous_shift :
                       stride - previous_shift + matched_shift;
                previous_shift = matched_shift;
                continue;
            }
#ifdef WIDE_DUAL_WINDOW_PERIOD
            if (saved.refill == window.refills && rows == saved.rows &&
                replay_saved_period(table, points, &d, &tangents, &verified, body, rows, &saved))
                continue;
#endif
#ifdef WIDE_IN_WINDOW_PERIOD
            if (learned_after_prefix) {
                verified_seed seed = replay_in_window_seed(
                    table, points, &d, &tangents, &verified, body, rows, stride, &window);
                if (seed.period) {
#ifdef WIDE_FULL_WINDOW_PERIOD
                    if (reference_offset) {
                        /* The older period is inside an already verified record. */
                        saved_period older = {rotation_reference, window.refills, rows,
                                              stride, previous_shift, step};
                        saved_period newer = {body + seed.offset * ROW_BYTES, window.refills, rows,
                                              seed.period, 0, 0};
#ifdef WIDE_PACKED_WINDOW_ENTRY
                        retention_result result = continuation(
#else
                        retention_result result = replay_full_continuation(
#endif
                            table, points, &d, &tangents, &verified, &window, fd,
                            cert_count - cert - 1, id, older, newer);
                        if (result != RETENTION_SKIPPED)
                            return result == RETENTION_ACCEPTED;
                    }
#elif defined(WIDE_PERSISTENT_WINDOW_PERIOD)
                    retain_verified_period(&window, &retained, body + seed.offset * ROW_BYTES,
                                           seed.period);
#endif
#ifdef WIDE_DUAL_WINDOW_PERIOD
                    saved = (saved_period){rotation_reference, window.refills, rows,
                                           stride, previous_shift, step};
#endif
                    stride = seed.period;
                    candidate_offset = seed.offset;
                    step = 0;
                    goto retain_reference;
                }
            }
#endif
            /* Avoid repeated scans of unrelated records within one refill interval. */
            rotation_miss_refill = window.refills;
        }
        stride = stream_stride(stride, cert, middle, body, rows);
        if (mode >= WINDOW_LATE_REFERENCE_REUSE && !stride && rows > PREFIX_ROWS) {
            stride = stream_stride(0, cert, middle, body + PREFIX_ROWS * ROW_BYTES,
                                   rows - PREFIX_ROWS);
            learned_after_prefix = stride != 0;
        }
#ifndef WIDE_IN_WINDOW_PERIOD
        unsigned candidate_offset;
#endif
        candidate_offset = learned_after_prefix ? seed_reference_offset(body, rows, stride, mode) : 0;
        bool fresh_seed = mode >= WINDOW_VERIFIED_SEED_REUSE && candidate_offset &&
                          reference_refills != window.refills;
        bool replayed_seed = fresh_seed &&
                             replay_window_seed(table, points, &d, &tangents, &verified,
                                                body, rows, stride, candidate_offset);
        if (mode >= WINDOW_ADAPTIVE_PERIOD_REUSE && fresh_seed && !replayed_seed) {
            unsigned replacement = replay_replacement_seed(table, points, &d, &tangents, &verified,
                                                          body, rows, stride, &candidate_offset);
            if (replacement) {
                stride = replacement;
                step = 0;
                replayed_seed = true;
            }
        }
#if defined(WIDE_PERSISTENT_WINDOW_PERIOD) && !defined(WIDE_FULL_WINDOW_PERIOD)
        if (replayed_seed)
            retain_verified_period(&window, &retained, body + candidate_offset * ROW_BYTES,
                                   stride);
#endif
        if (!replayed_seed &&
            !replay_record(table, points, body, rows, &d, NULL, &tangents, &verified, stride))
            return false;
#ifdef WIDE_IN_WINDOW_PERIOD
    retain_reference:
#endif
        if (mode >= WINDOW_IDENTICAL_REUSE) {
            reference = body;
            reference_rows = rows;
            reference_refills = window.refills;
            /* Whole-record matching still uses body. A later complete period
             * is available for rotation only after replay proves its rows. */
            reference_offset = candidate_offset;
            /* The offset is relative to this body. The increment is just a hint. */
            previous_shift = 0;
        }
    }
    return window.start == window.end && read_retry(fd, window.data, 1) == 0;
}

#ifndef WIDE_IN_WINDOW_PERIOD
bool verify_read_ahead(const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
                       const uint8_t *id, coordinate p, size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap, WINDOW_READ_AHEAD);
}

bool verify_window_reuse(const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
                         const uint8_t *id, coordinate p, size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap, WINDOW_IDENTICAL_REUSE);
}

bool verify_rotated_reuse(const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
                          const uint8_t *id, coordinate p, size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap, WINDOW_ROTATED_REUSE);
}

bool verify_sparse_rotated_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                 uint32_t cert_count, const uint8_t *id, coordinate p,
                                 size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap, WINDOW_SPARSE_REUSE);
}

bool verify_prefix_rotated_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                 uint32_t cert_count, const uint8_t *id, coordinate p,
                                 size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap, WINDOW_PREFIX_RECOVERY);
}

bool verify_two_change_reuse(const uint8_t *table, size_t table_bytes, int fd,
                             uint32_t cert_count, const uint8_t *id, coordinate p,
                             size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_TWO_CHANGE_REUSE);
}

bool verify_three_pair_reuse(const uint8_t *table, size_t table_bytes, int fd,
                             uint32_t cert_count, const uint8_t *id, coordinate p,
                             size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_THREE_PAIR_REUSE);
}

bool verify_late_reference_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                 uint32_t cert_count, const uint8_t *id, coordinate p,
                                 size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_LATE_REFERENCE_REUSE);
}

bool verify_seed_reuse(const uint8_t *table, size_t table_bytes, int fd,
                       uint32_t cert_count, const uint8_t *id, coordinate p, size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_VERIFIED_SEED_REUSE);
}

bool verify_agreeing_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                  uint32_t cert_count, const uint8_t *id, coordinate p,
                                  size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_AGREEING_PERIOD_REUSE);
}

bool verify_adaptive_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                  uint32_t cert_count, const uint8_t *id, coordinate p,
                                  size_t chunk_cap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_ADAPTIVE_PERIOD_REUSE);
}

#elif defined(WIDE_FULL_WINDOW_CONTINUATION)
/* The continuation is linked into the uncapped reader as its own object. */
#elif defined(WIDE_FULL_WINDOW_PERIOD)
extern bool verify_persistent_window_period_reuse(const uint8_t *, size_t, int, uint32_t,
                                                  const uint8_t *, coordinate, size_t);

#ifdef WIDE_PACKED_WINDOW_ENTRY
/* The control and packed verifier use the same code before the refill handoff. */
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((noclone))
#endif
static __attribute__((noinline)) bool replay_full_window(
    const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
    const uint8_t *id, coordinate p, window_continuation continuation, bool bootstrap) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, 0,
                         WINDOW_IN_WINDOW_PERIOD_REUSE, continuation, bootstrap);
}

bool verify_full_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                     uint32_t cert_count, const uint8_t *id, coordinate p,
                                     size_t chunk_cap) {
    if (chunk_cap)
        return verify_persistent_window_period_reuse(table, table_bytes, fd, cert_count, id, p,
                                                      chunk_cap);
    return replay_full_window(table, table_bytes, fd, cert_count, id, p, replay_full_continuation,
                              false);
}

bool verify_packed_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                       uint32_t cert_count, const uint8_t *id, coordinate p,
                                       size_t chunk_cap) {
    if (chunk_cap)
        return verify_persistent_window_period_reuse(table, table_bytes, fd, cert_count, id, p,
                                                      chunk_cap);
    return replay_full_window(table, table_bytes, fd, cert_count, id, p,
                              replay_packed_full_continuation, false);
}

bool verify_repartitioned_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                             uint32_t cert_count, const uint8_t *id, coordinate p,
                                             size_t chunk_cap) {
    if (chunk_cap)
        return verify_persistent_window_period_reuse(table, table_bytes, fd, cert_count, id, p,
                                                      chunk_cap);
    return replay_full_window(table, table_bytes, fd, cert_count, id, p,
                              replay_repartitioned_full_continuation, false);
}

extern bool verify_bootstrapped_long_window_period_reuse(const uint8_t *, size_t, int, uint32_t,
                                                         const uint8_t *, coordinate, size_t);

bool verify_full_bootstrap_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                        uint32_t cert_count, const uint8_t *id, coordinate p,
                                        size_t chunk_cap) {
    if (chunk_cap)
        return verify_bootstrapped_long_window_period_reuse(table, table_bytes, fd, cert_count, id,
                                                           p, chunk_cap);
    return replay_full_window(table, table_bytes, fd, cert_count, id, p,
                              replay_repartitioned_full_continuation, true);
}
#else
static __attribute__((noinline)) bool replay_full_window(
    const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
    const uint8_t *id, size_t chunk_cap, coordinate p) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_IN_WINDOW_PERIOD_REUSE);
}

bool verify_full_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                     uint32_t cert_count, const uint8_t *id, coordinate p,
                                     size_t chunk_cap) {
    if (chunk_cap)
        return verify_persistent_window_period_reuse(table, table_bytes, fd, cert_count, id, p,
                                                    chunk_cap);
    return replay_full_window(table, table_bytes, fd, cert_count, id, chunk_cap, p);
}
#endif
#elif defined(WIDE_PERSISTENT_WINDOW_PERIOD)
/* A separate entry keeps the split-read frame and smaller input span off the full-window path. */
extern bool verify_dual_window_period_reuse(const uint8_t *, size_t, int, uint32_t,
                                            const uint8_t *, coordinate, size_t);

#if defined(WIDE_CAPPED_WINDOW_ENTRY) && defined(__GNUC__) && !defined(__clang__)
__attribute__((noclone))
#endif
static __attribute__((noinline)) bool replay_split_window(
    const uint8_t *table, size_t table_bytes, int fd, uint32_t cert_count,
    const uint8_t *id, coordinate p, size_t chunk_cap
#ifdef WIDE_CAPPED_WINDOW_ENTRY
    , capped_discovery discovery
#endif
) {
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_IN_WINDOW_PERIOD_REUSE
#ifdef WIDE_CAPPED_WINDOW_ENTRY
                         , discovery
#endif
    );
}

bool verify_persistent_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                           uint32_t cert_count, const uint8_t *id, coordinate p,
                                           size_t chunk_cap) {
    if (!chunk_cap || chunk_cap > WINDOW_INPUT_BYTES)
        return verify_dual_window_period_reuse(table, table_bytes, fd, cert_count, id, p, chunk_cap);
    return replay_split_window(table, table_bytes, fd, cert_count, id, p, chunk_cap
#ifdef WIDE_CAPPED_WINDOW_ENTRY
                               , CAPPED_DISCOVERY_OFF
#endif
    );
}
#ifdef WIDE_CAPPED_WINDOW_ENTRY
extern bool verify_repartitioned_window_period_reuse(const uint8_t *, size_t, int, uint32_t,
                                                     const uint8_t *, coordinate, size_t);

bool verify_capped_long_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                           uint32_t cert_count, const uint8_t *id, coordinate p,
                                           size_t chunk_cap) {
    if (!chunk_cap || chunk_cap > WINDOW_INPUT_BYTES)
        return verify_repartitioned_window_period_reuse(table, table_bytes, fd, cert_count, id, p,
                                                       chunk_cap);
    return replay_split_window(table, table_bytes, fd, cert_count, id, p, chunk_cap, CAPPED_DISCOVERY_WARM);
}

bool verify_bootstrapped_long_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                                 uint32_t cert_count, const uint8_t *id, coordinate p,
                                                 size_t chunk_cap) {
    if (!chunk_cap || chunk_cap > WINDOW_INPUT_BYTES)
        return verify_repartitioned_window_period_reuse(table, table_bytes, fd, cert_count, id, p,
                                                       chunk_cap);
    return replay_split_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                               CAPPED_DISCOVERY_BOOTSTRAP);
}
#endif
#else
#ifdef WIDE_DUAL_WINDOW_PERIOD
bool verify_dual_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                     uint32_t cert_count, const uint8_t *id, coordinate p,
                                     size_t chunk_cap) {
#else
bool verify_in_window_period_reuse(const uint8_t *table, size_t table_bytes, int fd,
                                   uint32_t cert_count, const uint8_t *id, coordinate p,
                                   size_t chunk_cap) {
#endif
    return replay_window(table, table_bytes, fd, cert_count, id, p, chunk_cap,
                         WINDOW_IN_WINDOW_PERIOD_REUSE);
}
#endif
#endif
#endif

#ifndef WIDE_IN_WINDOW_PERIOD
#ifdef WIDE_SCAN_PERIOD
/* Built from this source without WIDE_SCAN_PERIOD for a matched hot path. */
extern bool verify_fixed_packed(const uint8_t *, size_t, const uint8_t *, size_t,
                                 uint32_t, const uint8_t *, coordinate);

static __attribute__((noinline)) bool replay_with_stride(
    const uint8_t *table, size_t table_bytes, const uint8_t *batch, size_t batch_bytes,
    uint32_t cert_count, const uint8_t *id, coordinate p, unsigned stride) {
    return replay(table, table_bytes, batch, batch_bytes, cert_count, id, p, NULL, stride);
}
#endif

bool verify_packed(const uint8_t *table, size_t table_bytes, const uint8_t *batch,
                   size_t batch_bytes, uint32_t cert_count, const uint8_t *id, coordinate p) {
#ifdef WIDE_SCAN_PERIOD
    unsigned stride = discover_stride(batch, batch_bytes, cert_count);
    if (stride)
        return replay_with_stride(table, table_bytes, batch, batch_bytes, cert_count, id, p, stride);
    return verify_fixed_packed(table, table_bytes, batch, batch_bytes, cert_count, id, p);
#else
    return replay(table, table_bytes, batch, batch_bytes, cert_count, id, p, NULL, 0);
#endif
}

bool verify_decoded(const uint8_t *table, size_t table_bytes, const uint8_t *batch,
                    size_t batch_bytes, uint32_t cert_count, const uint8_t *id, coordinate p) {
    point decoded[DECODED_CAPACITY];
    return replay(table, table_bytes, batch, batch_bytes, cert_count, id, p, decoded, 0);
}
#endif
