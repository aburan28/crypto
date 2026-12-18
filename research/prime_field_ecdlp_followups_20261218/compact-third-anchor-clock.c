#define _POSIX_C_SOURCE 200809L
#include <fcntl.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <time.h>
#include <unistd.h>

typedef bool (*stream_verifier)(const uint8_t *, size_t, int, uint32_t,
                                const uint8_t *, uint64_t, size_t);

/* Time complete native decisions, including opening and closing each warm file. */
int64_t time_file_decisions(stream_verifier verify, const char *path,
                            const uint8_t *table, size_t table_bytes,
                            uint32_t certificates, const uint8_t *identity,
                            uint64_t prime, size_t cap, unsigned repetitions) {
    struct timespec before, after;
    if (clock_gettime(CLOCK_MONOTONIC, &before) != 0)
        return -1;
    for (unsigned decision = 0; decision < repetitions; ++decision) {
        int file = open(path, O_RDONLY | O_CLOEXEC);
        if (file == -1)
            return -1;
        bool accepted = verify(table, table_bytes, file, certificates, identity, prime, cap);
        int closed = close(file);
        if (!accepted || closed != 0)
            return -1;
    }
    if (clock_gettime(CLOCK_MONOTONIC, &after) != 0)
        return -1;
    return (after.tv_sec - before.tv_sec) * INT64_C(1000000000) + after.tv_nsec - before.tv_nsec;
}

/* Record adjacent, alternately ordered native measurements as paired groups. */
int time_paired_file_groups(stream_verifier baseline, stream_verifier candidate, const char *path,
                            const uint8_t *table, size_t table_bytes, uint32_t certificates,
                            const uint8_t *identity, uint64_t prime, size_t cap,
                            unsigned groups, unsigned repetitions, unsigned block_size,
                            int64_t *elapsed) {
    if (!block_size || repetitions % block_size)
        return -1;
    stream_verifier readers[] = {baseline, candidate};
    for (unsigned group = 0; group < groups; ++group) {
        int64_t *totals = elapsed + 2 * (size_t)group;
        totals[0] = totals[1] = 0;
        for (unsigned block = 0; block < repetitions / block_size; ++block) {
            unsigned first = (group + block) % 2;
            for (unsigned position = 0; position < 2; ++position) {
                unsigned index = first ^ position;
                int64_t duration = time_file_decisions(readers[index], path, table, table_bytes,
                                                        certificates, identity, prime, cap, block_size);
                if (duration <= 0)
                    return -1;
                totals[index] += duration;
            }
        }
    }
    return 0;
}
