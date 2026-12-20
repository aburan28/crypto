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
    return divisible((signed_product)left - (signed_product)right, d);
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
    if (!divisible(x_residual, field))
        return false;
    product y_left = reduce_pair((product)u.y + w.y, p) * d;
    product y_right = n * difference(u.x, w.x, p);
    if (!divisible((signed_product)y_left - (signed_product)y_right, field))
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
    signed_product determinant =
        ((signed_product)v.y - u.y) * ((signed_product)w.x - u.x) +
        ((signed_product)w.y + u.y) * ((signed_product)v.x - u.x);
    return divisible(determinant, d);
}

#ifdef WIDE_RECORD_ROW_CACHE
enum { PREFIX_ROWS = 4, MAX_RECORD_PERIOD = 256 };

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
    bool accepted;
    if (stride) {
        /* Only equality with the verified first block can reuse its decisions. */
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
static unsigned third_pair_shift(const uint8_t *reference, const uint8_t *body,
                                 unsigned period, unsigned prediction) {
    const uint8_t *pair = body + PREFIX_ROWS * ROW_BYTES;
    unsigned predicted_offset = prediction + PREFIX_ROWS;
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
    unsigned anchor_matches = 0;
    for (unsigned offset = 0; offset < period; ++offset) {
        const uint8_t *row = reference + offset * ROW_BYTES;
        if (read_word(row + anchor_word) != anchor || (anchor_word && memcmp(row, pair, ROW_BYTES)))
            continue;
        if (matches_rotated_pair(reference, pair, period, offset))
            return offset >= PREFIX_ROWS ? offset - PREFIX_ROWS : period - PREFIX_ROWS + offset;
        if (!anchor_word && ++anchor_matches == 32)
            break;
    }
    return period;
}

/* The span differs. The search proves all rows before the returned index. */
static uint32_t first_changed_row(const uint8_t *reference, const uint8_t *body,
                                  uint32_t rows) {
    uint32_t first = 0, end = rows;
    while (end - first > 1) {
        uint32_t middle = first + (end - first) / 2;
        if (memcmp(reference + first * ROW_BYTES, body + first * ROW_BYTES,
                   (middle - first) * ROW_BYTES) == 0)
            first = middle;
        else
            end = middle;
    }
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

#ifdef WIDE_HALF_WINDOW_CONTINUATION
enum { ALIGNED_CHANGE_BUDGET = 4 };
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
enum { LONG_REPLAY_CHANGE_BUDGET = ALIGNED_CHANGE_BUDGET + 1 };
#endif
#endif

static inline bool replay_sparse_spans(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *reference, const uint8_t *body, uint32_t rows,
    unsigned period, unsigned phase, uint32_t offset, unsigned budget) {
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
        while (search < count &&
               memcmp(expected + search * ROW_BYTES, span + search * ROW_BYTES,
                      (count - search) * ROW_BYTES) != 0) {
            if (changes == budget)
                return false;
            search += first_changed_row(expected + search * ROW_BYTES,
                                        span + search * ROW_BYTES, count - search);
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
            *matched_shift = third_pair_shift(reference, body, period, prediction);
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
enum { SEPARATING_ROW = PREFIX_ROWS + 2, LATER_ROW = 8, LAST_ANCHOR_ROW = 12 };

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
    unsigned alternative = third_pair_shift(reference, body, period, prediction);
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

static __attribute__((noinline)) bool replay_retained_period(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, stream_window *window,
    retained_periods *retained) {
    /* Alternation favors the other slot. The phase and order are only hints. */
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        unsigned slot = retained->recent ^ (attempt == 0);
        retained_period *candidate = &retained->slots[slot];
        unsigned period = candidate->period;
        if (!period || rows < period)
            continue;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        const uint8_t *reference = window->data + retained->input_capacity + candidate->reserve_offset;
#elif defined(WIDE_PACKED_WINDOW_CONTINUATION)
        const uint8_t *reference = window->data + WINDOW_INPUT_BYTES + candidate->reserve_offset;
#else
        const uint8_t *reference = retained_bytes(window, slot);
#endif
        unsigned prediction = candidate->shift + candidate->step;
        if (prediction >= period)
            prediction -= period;
        unsigned shift = prefix_recovery_shift(reference, body, period, prediction);
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        bool prefix_found = shift != period;
#endif
        if (shift == period)
            shift = third_pair_shift(reference, body, period, prediction);
        unsigned budget = 2;
#ifdef WIDE_HALF_WINDOW_CONTINUATION
        if (candidate->aligned_seed) {
            budget = ALIGNED_CHANGE_BUDGET;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
            /* Replaying another record can also differ at the retained leading row. */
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

#if defined(WIDE_CAPPED_WINDOW_ENTRY) || defined(WIDE_PACKED_WINDOW_ENTRY) || \
    defined(WIDE_PACKED_WINDOW_CONTINUATION)
enum { MAX_PACKED_PERIOD = 263 };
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
        uint32_t through = first_changed_row(body, tail, remaining) + 1;
        body += through * ROW_BYTES;
        tail += through * ROW_BYTES;
        remaining -= through;
    }
    return true;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned resolve_tied_overlaps(
    const uint8_t *body, uint32_t rows, unsigned first, unsigned later) {
    bool first_fits = aligned_overlap_fits(body, rows, first);
    bool later_fits = aligned_overlap_fits(body, rows, later);
    return first_fits && !later_fits ? first : later;
}

static __attribute__((cold, noinline, section(".period_tie_text"))) unsigned distinguish_tied_periods(
    const uint8_t *body, uint32_t rows, unsigned preferred, unsigned first, unsigned second) {
    /* Leave both existing late windows intact and sample between them. */
    unsigned overlap = rows - MAX_PACKED_PERIOD;
    unsigned witness = overlap * 3 / 4;
    unsigned match = period_at_witness(body, rows, preferred, first, second, witness);
    if (match == AMBIGUOUS_WITNESS)
        return preferred;
    unsigned fallback = match ? match : preferred;

    /* A unique later match can supersede an earlier nomination. */
    unsigned rescue = overlap * 7 / 8;
    if (rescue + 2 * PREFIX_ROWS > overlap)
        return fallback;
    if (match && repeated_prefix_at(body + rescue * ROW_BYTES, rows - rescue, match))
        return match;
    unsigned later = period_at_witness(body, rows, preferred, first, second, rescue);
    if (!later || later == AMBIGUOUS_WITNESS)
        return fallback;
    if (!match)
        return later;

    /* The agreement check above guarantees distinct nominations here. */
    unsigned deciding = overlap * 13 / 16;
    if (deciding < witness + PREFIX_ROWS || deciding + PREFIX_ROWS > rescue)
        return later;
    const uint8_t *probe = body + deciding * ROW_BYTES;
    bool early_matches = repeated_prefix_at(probe, rows - deciding, match);
    bool late_matches = repeated_prefix_at(probe, rows - deciding, later);
    if (early_matches != late_matches)
        return early_matches ? match : later;

    /* Both matches and neither match leave the nominations unresolved. */
    unsigned extra = overlap * 11 / 16;
    if (extra < overlap / 2 + PREFIX_ROWS || extra + PREFIX_ROWS > witness)
        return later;
    probe = body + extra * ROW_BYTES;
    early_matches = repeated_prefix_at(probe, rows - extra, match);
    late_matches = repeated_prefix_at(probe, rows - extra, later);
    if (early_matches != late_matches)
        return early_matches ? match : later;

    /* Shared matches and shared misses contribute no vote. */
    enum { SCAN_WINDOWS = 3, SCAN_STRIDE = 3 * PREFIX_ROWS };
    unsigned first_scan = overlap / 2 + SCAN_STRIDE;
    unsigned last_scan = overlap / 2 + SCAN_WINDOWS * SCAN_STRIDE;
    if (last_scan + PREFIX_ROWS > extra)
        return later;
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
    if (early_margin != -1 || exclusive_windows != SCAN_WINDOWS ||
        last_scan + 2 * PREFIX_ROWS > extra)
        return early_margin > 0 ? match : later;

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

    if (extended_margin)
        return extended_margin > 0 ? match : later;
    if (!surviving_windows)
        return resolve_tied_overlaps(body, rows, match, later);

    /* A nonempty tie has exactly one surviving vote for each nominee. */
    enum { CONTINUATION_ROWS = 2 };
    if (last_scan + 2 * PREFIX_ROWS + CONTINUATION_ROWS > extra)
        return later;

    int continued_margin = 0;
    unsigned continued_count = 0;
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
        continued_count += continues;
    }
    if (continued_margin || !continued_count)
        return continued_margin > 0 ? match : later;
    return resolve_tied_overlaps(body, rows, match, later);
}

static __attribute__((cold, noinline)) unsigned distinguish_long_periods(
    const uint8_t *body, uint32_t rows, unsigned preferred, unsigned rival, unsigned shorter) {
    /* Sample the same two windows inside the overlap of every supported long stride. */
    enum { EARLY_RECURRENCE_END = 12 + PREFIX_ROWS };
    if (rows < MAX_PACKED_PERIOD + 2 * EARLY_RECURRENCE_END)
        return preferred;
    unsigned overlap = rows - MAX_PACKED_PERIOD;
    unsigned middle = overlap / 2;
    unsigned end = overlap - PREFIX_ROWS;
    if (shorter && matches_late_recurrence(body, rows, shorter, middle, end))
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
    if (longest > MAX_PACKED_PERIOD)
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
enum { MIN_WINDOW_INPUT_BYTES = WINDOW_BYTES - 2 * MAX_PACKED_PERIOD * ROW_BYTES };
_Static_assert(MIN_WINDOW_INPUT_BYTES >= STREAM_MAX_ROWS * ROW_BYTES,
               "the repartitioned input span must fit a complete record body");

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
    retained_periods *retained, unsigned period) {
    bool same_period = period == retained->slots[0].period || period == retained->slots[1].period;
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    unsigned keep = retained->recent;
    unsigned keep_bytes = retained->slots[keep].period * ROW_BYTES;
    unsigned new_bytes = period * ROW_BYTES;
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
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
    unsigned budget = 2;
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
            if (candidate.period == period &&
                !distinct_retained_seed(reserve + candidate.reserve_offset, reference, period))
                return false;
        }
    }
#endif
    if (!replay_certificate(table, points, reference, period, d, NULL, cache, verified) ||
        !replay_sparse_spans(table, points, d, cache, verified, reference, body, rows,
                             period, phase, 0, budget))
        return false;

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
    memmove(reserve + keep_offset, old_reserve + retained->slots[keep].reserve_offset, keep_bytes);
    retained->input_capacity = capacity;
#else
    uint8_t *reserve = window->data + WINDOW_INPUT_BYTES;
    memmove(reserve + keep_offset, reserve + retained->slots[keep].reserve_offset, keep_bytes);
#endif
    memcpy(reserve + new_offset, reference, new_bytes);
    retained->slots[keep].reserve_offset = keep_offset;
    retained->slots[slot] = (retained_period){.period = period, .shift = phase,
                                            .aligned_seed = aligned, .reserve_offset = new_offset};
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
    const uint8_t *body, uint32_t rows, unsigned period, unsigned held_period) {
    if (!period) {
        unsigned first = long_period_hint(body, rows);
        return first && first < MAX_PACKED_PERIOD ? check_later_long_periods(body, rows, first) : first;
    }
    if (period <= MAX_RECORD_PERIOD && rows >= held_period + LAST_ANCHOR_ROW + PREFIX_ROWS &&
        repeated_prefix_at(body + PREFIX_ROWS * ROW_BYTES, rows - PREFIX_ROWS, held_period) &&
        repeated_prefix_at(body + LAST_ANCHOR_ROW * ROW_BYTES, rows - LAST_ANCHOR_ROW, held_period)) {
        unsigned rival = next_long_period_hint(body, rows, MAX_RECORD_PERIOD + 1, held_period);
        return rival ? distinguish_long_periods(body, rows, held_period, rival, period) : held_period;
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
#ifdef WIDE_PACKED_WINDOW_CONTINUATION
    unsigned fixed = repeated_record_stride(probe, probe_rows);
    unsigned period = fixed ? fixed : scan_stride_up_to(probe, probe_rows, MAX_PACKED_PERIOD);
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    /* A short repeated prefix can hide a recurrence of the retained long period. */
    unsigned held_period = retained->slots[retained->recent].period;
    if (held_period > MAX_RECORD_PERIOD)
        period = corroborate_long_period(body, rows, period, held_period);
#endif
#else
    unsigned period = record_stride_hint(probe, probe_rows);
#endif
    return prove_retained_period(table, points, d, cache, verified, body, rows, window, retained, period);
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
    for (; remaining; --remaining) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
        unsigned capacity = retained->input_capacity;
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
        if (replay_retained_period(table, points, d, cache, verified, body, rows, window, retained))
            continue;
#ifdef WIDE_REFRESH_WINDOW_CONTINUATION
        if (refresh_refill != window->refills) {
            refresh_refill = window->refills;
            if (refresh_retained_period(table, points, d, cache, verified, body, rows, window, retained))
                continue;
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
    if (!prove_retained_period(table, points, d, cache, verified, body, rows, window, &retained, period))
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
        const uint8_t *header = pull_window(&window, fd, HEADER_BYTES, chunk_cap);
        if (!header)
            return false;
        uint32_t rows = stream_rows(header, id);
        if (!rows)
            return false;
        size_t body_bytes = (size_t)rows * ROW_BYTES;
        const uint8_t *body = pull_window(&window, fd, body_bytes, chunk_cap);
        if (!body)
            return false;
#ifdef WIDE_PACKED_WINDOW_ENTRY
        if (bootstrap && rows > MAX_RECORD_PERIOD + 2 * PREFIX_ROWS &&
            long_retry_refill != window.refills && bootstrap_fits(&window, rows)) {
            long_retry_refill = window.refills;
            unsigned period = long_period_hint(body, rows);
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
            rows > MAX_RECORD_PERIOD + 2 * PREFIX_ROWS && long_retry_refill != window.refills) {
            long_retry_refill = window.refills;
            unsigned period = long_period_hint(body, rows);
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
