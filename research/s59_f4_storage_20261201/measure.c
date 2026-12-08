#define _DEFAULT_SOURCE
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

static int64_t nanoseconds(struct timespec timestamp) {
    return (int64_t)timestamp.tv_sec * INT64_C(1000000000) + timestamp.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: measure OUTPUT PROGRAM [ARG ...]\n");
        return 2;
    }

    struct timespec start, end;
    if (clock_gettime(CLOCK_MONOTONIC, &start) < 0) {
        perror("clock_gettime");
        return 2;
    }
    pid_t pid = fork();
    if (pid == 0) {
        execv(argv[2], &argv[2]);
        perror("execv");
        _exit(127);
    }
    if (pid < 0) {
        perror("fork");
        return 2;
    }
    int status;
    struct rusage usage;
    while (wait4(pid, &status, 0, &usage) < 0) {
        if (errno != EINTR) {
            perror("wait4");
            return 2;
        }
    }
    if (clock_gettime(CLOCK_MONOTONIC, &end) < 0) {
        perror("clock_gettime");
        return 2;
    }

    FILE *output = fopen(argv[1], "w");
    if (output == NULL) {
        perror("fopen");
        return 2;
    }
    int exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
    fprintf(output, "%" PRId64 " %ld %d\n",
            nanoseconds(end) - nanoseconds(start), usage.ru_maxrss, exit_code);
    if (fclose(output) != 0) {
        perror("fclose");
        return 2;
    }
    return 0;
}
