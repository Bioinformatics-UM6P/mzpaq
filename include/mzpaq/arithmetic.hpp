#pragma once
#include "common.hpp"

namespace mzpaq {
// Integer arithmetic coder with E1/E2/E3 renormalization. No external codec.
class ArithmeticEncoder {
    uint32_t low_ = 0, high_ = 0xffffffffU;
    uint64_t pending_ = 0;
    Bytes data_;
    uint8_t byte_ = 0;
    unsigned bits_ = 0;
    void bit(unsigned b) {
        byte_ = uint8_t((byte_ << 1) | b);
        if (++bits_ == 8) { data_.push_back(byte_); byte_ = 0; bits_ = 0; }
    }
    void emit(unsigned b) { bit(b); while (pending_) { bit(1 - b); --pending_; } }
public:
    void symbol(uint32_t lo, uint32_t hi, uint32_t total) {
        require(lo < hi && hi <= total && total <= (1U << 24), "invalid probability");
        uint64_t range = uint64_t(high_) - low_ + 1;
        high_ = uint32_t(low_ + range * hi / total - 1);
        low_ = uint32_t(low_ + range * lo / total);
        for (;;) {
            if (high_ < 0x80000000U) emit(0);
            else if (low_ >= 0x80000000U) {
                emit(1); low_ -= 0x80000000U; high_ -= 0x80000000U;
            } else if (low_ >= 0x40000000U && high_ < 0xc0000000U) {
                ++pending_; low_ -= 0x40000000U; high_ -= 0x40000000U;
            } else break;
            low_ <<= 1; high_ = (high_ << 1) | 1;
        }
    }
    Bytes finish() {
        ++pending_; emit(low_ < 0x40000000U ? 0 : 1);
        if (bits_) { data_.push_back(uint8_t(byte_ << (8 - bits_))); bits_ = 0; }
        // Explicit padding permits strict bounded bit reads in the decoder.
        data_.insert(data_.end(), 4, 0);
        return std::move(data_);
    }
};
class ArithmeticDecoder {
    const Bytes& data_;
    size_t bit_ = 0;
    uint32_t low_ = 0, high_ = 0xffffffffU, value_ = 0;
    unsigned bit() {
        require(bit_ / 8 < data_.size(), "truncated arithmetic stream");
        unsigned b = (data_[bit_ / 8] >> (7 - bit_ % 8)) & 1;
        ++bit_; return b;
    }
public:
    explicit ArithmeticDecoder(const Bytes& data): data_(data) {
        for (int i = 0; i < 32; ++i) value_ = (value_ << 1) | bit();
    }
    uint32_t target(uint32_t total) const {
        require(value_ >= low_ && value_ <= high_, "invalid arithmetic state");
        return uint32_t(((uint64_t(value_) - low_ + 1) * total - 1) /
                        (uint64_t(high_) - low_ + 1));
    }
    void symbol(uint32_t lo, uint32_t hi, uint32_t total) {
        require(lo < hi && hi <= total, "invalid probability");
        uint64_t range = uint64_t(high_) - low_ + 1;
        high_ = uint32_t(low_ + range * hi / total - 1);
        low_ = uint32_t(low_ + range * lo / total);
        for (;;) {
            if (high_ < 0x80000000U) {}
            else if (low_ >= 0x80000000U) {
                value_ -= 0x80000000U; low_ -= 0x80000000U; high_ -= 0x80000000U;
            } else if (low_ >= 0x40000000U && high_ < 0xc0000000U) {
                value_ -= 0x40000000U; low_ -= 0x40000000U; high_ -= 0x40000000U;
            } else break;
            low_ <<= 1; high_ = (high_ << 1) | 1; value_ = (value_ << 1) | bit();
        }
    }
};
template<size_t N> struct Distribution {
    std::array<uint32_t, N> f{};
    uint32_t total() const { uint32_t t = 0; for (auto v: f) t += v; return t; }
    void encode(ArithmeticEncoder& coder, unsigned s) const {
        uint32_t lo = 0; for (unsigned i = 0; i < s; ++i) lo += f[i];
        coder.symbol(lo, lo + f[s], total());
    }
    unsigned decode(ArithmeticDecoder& coder) const {
        uint32_t t = total(), value = coder.target(t), lo = 0;
        for (unsigned s = 0; s < N; ++s) {
            if (value < lo + f[s]) { coder.symbol(lo, lo + f[s], t); return s; }
            lo += f[s];
        }
        throw std::runtime_error("invalid arithmetic symbol");
    }
};
}
