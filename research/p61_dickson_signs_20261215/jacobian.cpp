// Fixed two-batch support panel. No external point, query or search input.
// Reuse the published alphabet, field operations and big-endian digest.
// The builder prepends the pinned C++ census up to its main function.
#include <charconv>
#include <fstream>

namespace {
constexpr size_t samples = size_t{1} << 25;
constexpr size_t block = 2048;
static_assert(samples % block == 0);

// The supplied coefficients are already field elements, constant term first.
std::array<V, 2> coefficients() {
    std::ifstream in("seeds.hex");
    std::array<V, 2> batches{V(24), V(64)};
    std::string line;
    for (auto& batch : batches) for (U& c : batch) {
        check(bool(std::getline(in, line)) && line.size() == 16);
        const char* end = line.data() + line.size();
        auto result = std::from_chars(line.data(), end, c, 16);
        check(result.ec == std::errc{} && result.ptr == end && c < p);
    }
    check(!std::getline(in, line) && in.eof() && !in.bad());
    return batches;
}

// The first lift fixes the overall sign. Translate a rank in the unused
// axes into an index by stepping over the sorted list of preceding choices.
std::array<Label, 5> decode(U v, const std::vector<Label>& letters) {
    const U signs = v % 16;
    v /= 16;
    std::array<size_t, 5> taken{};
    std::array<Label, 5> word;
    for (size_t j = 0; j < word.size(); ++j) {
        const size_t radix = letters.size() - j;
        size_t index = v % radix;
        v /= radix;
        for (size_t t = 0; t < j; ++t) index += taken[t] <= index;
        check(index < letters.size());
        size_t pos = j;
        while (pos && taken[pos - 1] > index) {
            taken[pos] = taken[pos - 1];
            --pos;
        }
        check(!pos || taken[pos - 1] < index);
        taken[pos] = index;
        word[j] = letters[index];
        if (j && ((signs >> (j - 1)) & 1)) word[j].y = p - word[j].y;
    }
    return word;
}

struct Fraction { U numerator, denominator; };

// Jacobian accumulator with affine input. At each merge the existing
// point has coordinates X/Z^2 and Y/Z^3. A zero horizontal difference
// would contradict the radius-three check on these five distinct axes.
Fraction five(const std::array<Label, 5>& word) {
    U x = word[0].x, y = word[0].y, z = 1;
    for (size_t j = 1; j < word.size(); ++j) {
        const U zz = sq(z);
        const U h = sub(mul(word[j].x, zz), x);
        const U d = sub(mul(word[j].y, mul(zz, z)), y);
        check(h != 0);
        const U hh = sq(h), hhh = mul(hh, h), w = mul(x, hh);
        x = sub(sub(sq(d), hhh), add(w, w));
        if (j + 1 < word.size()) y = sub(mul(d, sub(w, x)), mul(y, hhh));
        z = mul(z, h);
    }
    return {x, sq(z)};
}

V panel(const V& c, const std::vector<Label>& letters) {
    V xs(samples);
    std::array<U, block> values, denominators;
    std::array<U, block + 1> products;
    products[0] = 1;
    for (size_t first = 0; first < samples; first += block) {
        values.fill(c.back());
        for (size_t j = c.size() - 1; j > 0; --j)
            for (size_t i = 0; i < block; ++i)
                values[i] = add(mul(values[i], first + i), c[j - 1]);
        for (size_t i = 0; i < block; ++i) {
            const Fraction f = five(decode(values[i], letters));
            xs[first + i] = f.numerator;
            denominators[i] = f.denominator;
            products[i + 1] = mul(products[i], f.denominator);
        }
        // Convert only the final x coordinates, one inversion per block.
        U inverse = inv(products.back());
        for (size_t i = block; i-- > 0;) {
            xs[first + i] = mul(xs[first + i], mul(inverse, products[i]));
            inverse = mul(inverse, denominators[i]);
        }
        check(inverse == 1);
    }
    std::sort(xs.begin(), xs.end());
    return xs;
}
} // namespace

int main() {
    const auto c = coefficients();
    const auto letters = alphabet();
    const std::array<V, 2> batches{panel(c[0], letters), panel(c[1], letters)};
    std::cout << "batch,n,duplicates,overlap,sha256_sorted_u64be\n";
    for (size_t b = 0; b < batches.size(); ++b) {
        const auto& xs = batches[b];
        size_t duplicates = 0, overlap = 0, pos = 0;
        for (size_t i = 0; i < xs.size(); ++i) {
            duplicates += i > 0 && xs[i] == xs[i - 1];
            if (b == 1) {
                // Keep the cursor at equality. Each repeated position in
                // batch one counts once if batch zero contains its value.
                while (pos < samples && batches[0][pos] < xs[i]) ++pos;
                overlap += pos < samples && batches[0][pos] == xs[i];
            }
        }
        std::cout << b << ',' << samples << ',' << duplicates << ',' << overlap
                  << ',' << digest(xs) << '\n';
    }
}
