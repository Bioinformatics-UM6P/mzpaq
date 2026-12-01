#pragma once
#include "arithmetic.hpp"

namespace mzpaq {
// Direct-mapped cache of exact context keys. Collisions replace a row, so memory
// does not grow with input length. Encoder and decoder use identical replacement.
template<size_t N> class ContextModel {
    struct Row { uint64_t key = 0; bool used = false; std::array<uint16_t, N> count{}; };
    std::vector<Row> rows_;
    unsigned scale_;
    Row& row(uint64_t key) {
        Row& r = rows_[hash_context(key) & (rows_.size() - 1)];
        if (!r.used || r.key != key) { r.count.fill(0); r.key = key; r.used = true; }
        return r;
    }
public:
    explicit ContextModel(unsigned bits = 16, unsigned scale = 1):
        rows_(size_t(1) << bits), scale_(scale) {}
    Distribution<N> probabilities(uint64_t key) {
        const auto& r = row(key);
        Distribution<N> p;
        for (size_t i = 0; i < N; ++i) p.f[i] = uint32_t(r.count[i]) * scale_ + 1;
        return p;
    }
    void update(uint64_t key, unsigned symbol) {
        Row& r = row(key);
        if (r.count[symbol] >= 255) for (auto& c: r.count) c >>= 1;
        ++r.count[symbol];
    }
};
}
