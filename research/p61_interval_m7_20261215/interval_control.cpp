// Exhaustive toy control for the interval x/sign interface, Kaarelson v2 §3.
// DFS and prefix DP share the affine point catalogue, chord arithmetic and
// label convention. The DP is an exact small-field reference, not a fast
// counting engine. It stores counts by partial sum, never a list of words.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Word = std::uint64_t;
using Count = std::uint64_t;

void require(bool ok) {
    if (!ok) throw std::runtime_error("interval control mismatch");
}

struct Point {
    int x, y;
    bool operator==(const Point&) const = default;
};

struct Control {
    int p, a, b, m, bound = 1, width, bits;
    std::vector<Point> points;
    std::vector<int> index, inverse, leaves;
    std::vector<std::vector<int>> next;
    std::vector<std::vector<Word>> words;
    std::vector<Count> positive;

    int mod(int x) const { return (x % p + p) % p; }
    int rhs(int x) const { return mod(x*x*x + a*x + b); }
    int id(Point q) const { return index.at(q.x*p + q.y); }
    Word label(Point q) const {
        return 2U * static_cast<Word>(q.x) + (q.y > (p-1)/2);
    }
    Point chord(Point u, Point v) const {
        require(u.x != v.x);
        int s = mod((v.y-u.y)*inverse[mod(v.x-u.x)]);
        int x = mod(s*s-u.x-v.x);
        return {x, mod(s*(u.x-x)-u.y)};
    }

    // All parameters are the fixed small fixtures in main.
    Control(int prime, int A, int B, int length)
        : p(prime), a(A), b(B), m(length), index(p*p,-1), inverse(p) {
        require(mod(4*a*a*a + 27*b*b) != 0);
        for (;;) {
            int power = 1;
            for (int j = 0; j < m; ++j) power *= bound;
            if (power >= p) break;
            ++bound;
        }
        width = std::bit_width(static_cast<unsigned>(bound)) + 1;
        bits = width*m;
        require(bits < 63);
        for (int x = 1; x < p; ++x) {
            for (int z = 1; z < p; ++z)
                if (mod(x*z) == 1) inverse[x] = z;
            require(inverse[x] != 0);
        }
        for (int x = 0; x < p; ++x) {
            for (int y = 0; y < p; ++y) {
                if (mod(y*y) != rhs(x)) continue;
                int i = static_cast<int>(points.size());
                points.push_back({x,y});
                index[x*p+y] = i;
                if (x < bound) leaves.push_back(i);
            }
        }
        words.resize(points.size());
        positive.resize(points.size());
        for (Point u : points) {
            next.emplace_back();
            for (int j : leaves) {
                Point v = points[j];
                if (u.x == v.x) next.back().push_back(-1);
                else {
                    int k = id(chord(u,v));
                    require(k >= 0);
                    next.back().push_back(k);
                }
            }
        }
    }

    // Directly enumerate ordered generic tuples. Sorting checks the minimum
    // even if a future catalogue changes the traversal order.
    void visit(int depth, Point sum, Word code, bool all_positive) {
        if (depth == m) {
            int i = id(sum);
            words.at(i).push_back(code);
            positive.at(i) += all_positive;
            return;
        }
        for (int j : leaves) {
            Point q = points[j];
            if (depth && sum.x == q.x) continue;
            visit(depth+1, depth ? chord(sum,q) : q,
                  (code << width) | label(q), all_positive && q.x != 0);
        }
    }

    // Read the requested prefix from most to least significant bit. At
    // depth d, constrain only the part that overlaps the current leaf.
    std::vector<Count> dp(Word prefix, int length) const {
        std::vector<Count> states(points.size()), out(points.size());
        for (int d = 0; d < m; ++d) {
            std::fill(out.begin(), out.end(), 0);
            int take = std::clamp(length-d*width, 0, width);
            for (std::size_t j = 0; j < leaves.size(); ++j) {
                int q = leaves[j];
                if (take) {
                    Word want = (prefix >> (length-d*width-take)) &
                                ((Word{1} << take)-1);
                    if ((label(points[q]) >> (width-take)) != want) continue;
                }
                if (!d) ++out[q];
                else for (std::size_t i = 0; i < states.size(); ++i) {
                    int k = next[i][j];
                    if (k >= 0) out[k] += states[i];
                }
            }
            states.swap(out);
        }
        return states;
    }

    // Reconstruct each y from the lower root and the bit, independently
    // of the point catalogue. Recheck every chord and the full target.
    bool replay(Word code, Point target) const {
        bool used_zero = false;
        Point sum{};
        for (int i = 0; i < m; ++i) {
            Word digit = (code >> ((m-1-i)*width)) & ((Word{1} << width)-1);
            int x = static_cast<int>(digit >> 1);
            require(x < bound);
            int y = 0;
            while (y <= (p-1)/2 && mod(y*y) != rhs(x)) ++y;
            require(y <= (p-1)/2);
            if (digit & 1) y = p-y;
            require(y < p && mod(y*y) == rhs(x));
            Point q{x,y};
            require(label(q) == digit);
            used_zero |= x == 0;
            sum = i ? chord(sum,q) : q;
        }
        require(sum == target);
        return used_zero;
    }

    void run() {
        visit(0, {}, 0, true);
        auto totals = dp(0,0);
        Count hits = 0, lex_zero = 0, positive_hits = 0, tuples = 0;
        Count checked = points.size();
        for (std::size_t i = 0; i < points.size(); ++i) {
            auto& row = words[i];
            std::sort(row.begin(), row.end());
            require(std::adjacent_find(row.begin(),row.end()) == row.end());
            require(totals[i] == row.size());
            if (!totals[i]) continue;
            ++hits;
            tuples += totals[i];
            positive_hits += positive[i] != 0;
            Word prefix = 0;
            Count remaining = totals[i];
            for (int len = 1; len <= bits; ++len) {
                Count child[2]{};
                for (Word bit : {0U,1U}) {
                    Word key = 2*prefix + bit;
                    child[bit] = dp(key,len)[i];
                    auto lo = std::lower_bound(row.begin(),row.end(),key << (bits-len));
                    auto hi = std::lower_bound(row.begin(),row.end(),(key+1) << (bits-len));
                    require(child[bit] == static_cast<Count>(hi-lo));
                    ++checked;
                }
                require(child[0]+child[1] == remaining);
                Word bit = child[0] == 0;
                prefix = 2*prefix + bit;
                remaining = child[bit];
            }
            require(remaining == 1 && prefix == row.front());
            bool uses_zero = replay(prefix,points[i]);
            require(uses_zero || positive[i]);
            lex_zero += uses_zero;
        }
        if (p == 13) {
            // Kaarelson v2 §3, examples E1, E2, E4. Strings are 8 bits.
            require(bits == 8 && words.at(id({8,1})).size() == 2);
            require(words.at(id({8,1})).front() == 0b00000010);
            require(words.at(id({8,12})).at(0) == 0b00010011);
            require(words.at(id({0,1})).empty());
        }
        Count zero = std::count_if(leaves.begin(),leaves.end(),
                                   [&](int j){ return points[j].x == 0; });
        require(hits && hits < points.size());
        require(zero == (b == -1 ? 0U : 2U));
        require(zero ? lex_zero > 0 : lex_zero == 0);
        std::cout << p << ',' << a << ',' << b << ',' << m << ',' << bound << ','
                  << bits << ',' << leaves.size() << ',' << zero << ',' << points.size()
                  << ',' << tuples << ',' << hits << ',' << points.size()-hits
                  << ',' << lex_zero << ',' << positive_hits << ',' << hits-positive_hits
                  << ',' << checked << '\n';
    }
};
} // namespace

int main() {
    std::cout << "p,a,b,m,x_bound,string_bits,leaves,zero_x_leaves,affine_targets,"
                 "generic_tuples,hits,misses,lex_uses_zero_x,positive_only_hits,"
                 "zero_x_required,prefix_target_checks\n";
    Control(13,1,1,2).run();
    Control(503,1,1,7).run();
    Control(503,1,-1,7).run();
}
