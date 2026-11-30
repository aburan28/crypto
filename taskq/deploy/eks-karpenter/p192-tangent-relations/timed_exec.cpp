#include <chrono>
#include <cerrno>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sched.h>
#include <string>
#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace {
volatile sig_atomic_t child_pid = -1;

void forward_signal(int signal_number) {
    const pid_t pid = static_cast<pid_t>(child_pid);
    if (pid > 0) {
        (void)kill(pid, signal_number);
    }
}

std::string json_string(const std::string& value) {
    std::string output = "\"";
    constexpr char hex[] = "0123456789abcdef";
    for (const unsigned char c : value) {
        switch (c) {
        case '\"': output += "\\\""; break;
        case '\\': output += "\\\\"; break;
        case '\b': output += "\\b"; break;
        case '\f': output += "\\f"; break;
        case '\n': output += "\\n"; break;
        case '\r': output += "\\r"; break;
        case '\t': output += "\\t"; break;
        default:
            if (c < 0x20U) {
                output += "\\u00";
                output += hex[c >> 4U];
                output += hex[c & 0x0fU];
            } else {
                output += static_cast<char>(c);
            }
        }
    }
    output += '\"';
    return output;
}

double timeval_seconds(const timeval& value) {
    return static_cast<double>(value.tv_sec) + static_cast<double>(value.tv_usec) / 1'000'000.0;
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: timed-exec COST.json LIMIT_SECONDS COMMAND [ARG ...]\n";
        return 2;
    }
    char* end = nullptr;
    const long limit_seconds = std::strtol(argv[2], &end, 10);
    if (end == argv[2] || *end != '\0' || limit_seconds < 1 || limit_seconds > 7200) {
        std::cerr << "invalid limit\n";
        return 2;
    }

    cpu_set_t allowed;
    CPU_ZERO(&allowed);
    if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0) {
        std::cerr << "sched_getaffinity: " << std::strerror(errno) << '\n';
        return 2;
    }
    int selected_cpu = -1;
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
        if (CPU_ISSET(cpu, &allowed)) {
            selected_cpu = cpu;
            break;
        }
    }
    if (selected_cpu < 0) {
        std::cerr << "empty CPU affinity\n";
        return 2;
    }

    const auto started = std::chrono::steady_clock::now();
    const pid_t pid = fork();
    if (pid < 0) {
        std::cerr << "fork: " << std::strerror(errno) << '\n';
        return 2;
    }
    if (pid == 0) {
        rlimit address_space{};
        address_space.rlim_cur = 1024ULL * 1024ULL * 1024ULL;
        address_space.rlim_max = address_space.rlim_cur;
        if (setrlimit(RLIMIT_AS, &address_space) != 0) {
            _exit(126);
        }
        cpu_set_t one_cpu;
        CPU_ZERO(&one_cpu);
        CPU_SET(selected_cpu, &one_cpu);
        if (sched_setaffinity(0, sizeof(one_cpu), &one_cpu) != 0) {
            _exit(126);
        }
        execvp(argv[3], &argv[3]);
        _exit(127);
    }

    child_pid = pid;
    std::signal(SIGTERM, forward_signal);
    std::signal(SIGINT, forward_signal);
    int status = 0;
    rusage usage{};
    bool timed_out = false;
    while (true) {
        const pid_t waited = wait4(pid, &status, WNOHANG, &usage);
        if (waited == pid) {
            break;
        }
        if (waited < 0) {
            std::cerr << "wait4: " << std::strerror(errno) << '\n';
            return 2;
        }
        const auto elapsed = std::chrono::steady_clock::now() - started;
        if (elapsed >= std::chrono::seconds(limit_seconds)) {
            timed_out = true;
            (void)kill(pid, SIGKILL);
            if (wait4(pid, &status, 0, &usage) != pid) {
                std::cerr << "wait4 after timeout failed\n";
                return 2;
            }
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    child_pid = -1;
    const auto finished = std::chrono::steady_clock::now();
    const double wall = std::chrono::duration<double>(finished - started).count();
    int exit_code = 125;
    int signal_number = 0;
    if (timed_out) {
        exit_code = 124;
        signal_number = SIGKILL;
    } else if (WIFEXITED(status)) {
        exit_code = WEXITSTATUS(status);
    } else if (WIFSIGNALED(status)) {
        signal_number = WTERMSIG(status);
        exit_code = 128 + signal_number;
    }

    std::ofstream output(argv[1], std::ios::trunc);
    if (!output) {
        std::cerr << "cannot create cost record\n";
        return 2;
    }
    output << std::fixed << std::setprecision(9)
           << "{\"command\":[";
    for (int i = 3; i < argc; ++i) {
        if (i != 3) output << ',';
        output << json_string(argv[i]);
    }
    output << "],\"wall_seconds\":" << wall
           << ",\"user_seconds\":" << timeval_seconds(usage.ru_utime)
           << ",\"system_seconds\":" << timeval_seconds(usage.ru_stime)
           << ",\"max_rss_kib\":" << usage.ru_maxrss
           << ",\"selected_cpu\":" << selected_cpu
           << ",\"limit_seconds\":" << limit_seconds
           << ",\"timed_out\":" << (timed_out ? "true" : "false")
           << ",\"signal\":" << signal_number
           << ",\"exit_code\":" << exit_code << "}\n";
    output.close();
    if (!output) {
        std::cerr << "cannot finish cost record\n";
        return 2;
    }
    return exit_code;
}
