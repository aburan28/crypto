// Deterministic checks of seven-word chord ordering in small additive groups.
// Only the supplied alphabet, its group operation and the word are used.
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Word = std::vector<int>;
using Alphabet = std::array<int, 4>;

void require(bool condition, const char* message) {
    if (!condition) throw std::logic_error(message);
}

struct Trace {
    int opposite = 0, both_blocked = 0, equal = 0, twice = 0, wrap = 0;
    int pure_length = 0;
    int restarts() const { return opposite + both_blocked + equal + twice + wrap; }
};

struct Fixture {
    int r;
    Alphabet a;

    int mod(int x) const { return (x % r + r) % r; }
    int sum(const Word& w) const {
        int s = 0;
        for (int x : w) s = mod(s + x);
        return s;
    }
    bool member(int x) const {
        return std::find(a.begin(), a.end(), x) != a.end();
    }
    bool chord(int s, int x) const {
        return s != 0 && s != x && s != mod(-x);
    }
    bool legal(const Word& w) const {
        int s = 0;
        for (std::size_t i = 0; i < w.size(); ++i) {
            if (!member(w[i]) || (i && !chord(s, w[i]))) return false;
            s = mod(s + w[i]);
        }
        return s != 0;
    }
    static bool mixed(const Word& w) {
        return !w.empty() && std::any_of(w.begin(), w.end(),
                                          [&](int x) { return x != w.front(); });
    }

    Word pad(Word w) const {
        const int s = sum(w);
        for (int z : a) {
            if (!chord(s, z) || mod(s + 2*z) == 0) continue;
            while (w.size() < 7) {
                w.push_back(z);
                w.push_back(mod(-z));
            }
            return w;
        }
        throw std::logic_error("no padding letter");
    }

    Word pure(int x, int k) const {
        require(k >= 1 && k < r && k <= 5, "unexpected pure length");
        if (k == 1) return pad({x});
        for (int y : a) {
            if (!chord(x, y) || mod(2*x + y) == 0) continue;
            Word w{x, y, x, mod(-y)};
            w.insert(w.end(), k-2, x);
            return pad(w);
        }
        throw std::logic_error("no pure-word detour");
    }

    // Reduce a blocked prefix only. Its already peeled suffix is retained.
    Word shorten(const Word& prefix, Trace& trace) const {
        const int n = static_cast<int>(prefix.size()), u = sum(prefix);
        int x = prefix.front(), y = 0;
        for (int z : prefix) {
            if (z == x) continue;
            require(!y || y == z, "three labels cannot block");
            y = z;
        }
        require(y != 0, "blocked pure prefix");
        const int copies = std::count(prefix.begin(), prefix.end(), x);
        if (copies >= 2 && n-copies >= 2) {
            if (x != u) std::swap(x, y);
            require(x == u && mod(2*y) == u, "wrong simultaneous block");
            ++trace.both_blocked;
            return n % 2 ? Word{x} : Word{y, y};
        }
        if (copies == 1) std::swap(x, y);
        const int j = n-1;
        Word replacement{mod(-y)};
        if (u == x) {
            ++trace.equal;
            replacement.insert(replacement.end(), j-2, mod(-x));
        } else {
            require(u == mod(2*x) && j >= 3, "wrong majority block");
            ++trace.twice;
            if (j <= 4) replacement.insert(replacement.end(), 4-j, x);
            else replacement.insert(replacement.end(), j-4, mod(-x));
        }
        return replacement;
    }

    Word reorder(Word w, Trace& trace) const {
        const int target = sum(w);
        require(w.size() == 7 && mixed(w) && target, "expected mixed nonzero word");
        std::size_t previous = 9;
        for (;;) {
            require(w.size() < previous && w.size() % 2 && sum(w) == target,
                    "restart must shorten an odd word and preserve its sum");
            require(trace.restarts() <= 3, "too many restarts");
            for (int z : w) require(member(z), "replacement outside alphabet");
            previous = w.size();
            bool cancelled = false;
            for (auto i = w.begin(); i != w.end(); ++i) {
                const auto j = std::find(i+1, w.end(), mod(-*i));
                if (j == w.end()) continue;
                w.erase(j);
                w.erase(i);
                ++trace.opposite;
                cancelled = true;
                break;
            }
            if (cancelled) continue;
            if (!mixed(w)) {
                const int k = static_cast<int>(w.size()), x = w.front();
                require(k != r, "zero pure sum");
                if (k > r) {
                    ++trace.wrap;
                    w = k < 2*r ? Word(2*r-k, mod(-x)) : Word(k-2*r, x);
                    continue;
                }
                trace.pure_length = k;
                return pure(x, k);
            }
            Word peeled;
            while (w.size() > 2) {
                const int u = sum(w);
                bool found = false;
                for (std::size_t i = 0; i < w.size(); ++i) {
                    const int x = w[i];
                    if (u == x || u == mod(2*x)) continue;
                    Word rest = w;
                    rest.erase(rest.begin() + i);
                    if (!mixed(rest)) continue;
                    peeled.push_back(x);
                    w.swap(rest);
                    found = true;
                    break;
                }
                if (found) continue;
                const Word next = shorten(w, trace);
                require(next.size() < w.size() && (w.size()-next.size()) % 2 == 0
                        && sum(next) == u, "invalid prefix substitution");
                w = next;
                break;
            }
            const bool complete = w.size() == 2 && w.size() + peeled.size() == previous;
            w.insert(w.end(), peeled.rbegin(), peeled.rend());
            if (complete) return pad(w);
        }
    }

    void example(int y) const {
        Word input(6, 1);
        input.push_back(mod(y));
        require(member(input.back()), "example letter");
        std::sort(input.begin(), input.end());
        do {
            require(!legal(input), "example unexpectedly permits a permutation");
        } while (std::next_permutation(input.begin(), input.end()));
        Trace trace;
        const Word result = reorder(input, trace);
        require(result.size() == 7 && sum(result) == sum(input) && legal(result),
                "example replacement");
        if (y == -4) require(trace.twice > 0, "missing U=2X example");
        if (y == -5) require(trace.equal > 0, "missing U=X example");
        if (y == -1) require(trace.pure_length == 5, "missing pure collapse");
    }

    void check() const {
        for (int x : a) {
            require(x > 0 && x < r && member(mod(-x)), "invalid alphabet");
            require(std::count(a.begin(), a.end(), x) == 1, "duplicate letter");
        }
        int zero = 0, pure_nonzero = 0, checked = 0, legal_inputs = 0, longest = 0;
        Trace totals;
        std::array<int, 6> rebuilt{};
        constexpr int words = 1 << 14;  // 4^7 ordered words
        for (int code = 0; code < words; ++code) {
            Word input;
            for (int i = 0; i < 7; ++i) input.push_back(a[(code >> (2*i)) & 3]);
            const int target = sum(input);
            if (!target) { ++zero; continue; }
            if (!mixed(input)) { ++pure_nonzero; continue; }
            ++checked;
            legal_inputs += legal(input);
            Trace trace;
            const Word result = reorder(input, trace);
            require(result.size() == 7 && sum(result) == target && legal(result),
                    "bad chord witness");
            longest = std::max(longest, trace.restarts());
            totals.opposite += trace.opposite;
            totals.both_blocked += trace.both_blocked;
            totals.equal += trace.equal;
            totals.twice += trace.twice;
            totals.wrap += trace.wrap;
            ++rebuilt.at(trace.pure_length);
        }
        require(zero + pure_nonzero + checked == words && longest <= 3, "word census");
        std::cout << r << ',' << a[2] << ',' << words << ',' << zero << ','
                  << pure_nonzero << ',' << checked << ',' << legal_inputs << ','
                  << totals.opposite << ',' << totals.both_blocked << ','
                  << totals.equal << ',' << totals.twice << ',' << totals.wrap << ','
                  << rebuilt[1] << ',' << rebuilt[3] << ',' << rebuilt[5] << ','
                  << longest << '\n';
    }
};
} // namespace

int main() {
    std::cout << "prime,second_generator,words,zero_sum,pure_nonzero,mixed_nonzero_checked,"
                 "initially_legal,opposite_deletions,simultaneous_blocks,majority_equal,"
                 "majority_twice,pure_wraps,rebuilt_1,rebuilt_3,rebuilt_5,max_restarts\n";
    for (const auto& [r, y] : std::array<std::array<int, 2>, 5>{{
             {5, 2}, {7, 2}, {11, 2}, {61, 4}, {61, 5}}}) {
        const Fixture fixture{r, {1, r-1, y, r-y}};
        if (r == 61) {
            fixture.example(-y);
            fixture.example(-1);
        }
        fixture.check();
    }
}
