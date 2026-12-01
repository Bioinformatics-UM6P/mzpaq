#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace mzpaq {
using Bytes = std::vector<uint8_t>;
constexpr uint64_t MiB = 1024 * 1024;
constexpr uint64_t max_block = 64 * MiB;
inline void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
inline void varint(Bytes& out, uint64_t value) {
    while (value >= 128) { out.push_back(uint8_t(value) | 128); value >>= 7; }
    out.push_back(uint8_t(value));
}
class Cursor {
    const Bytes& data_;
    size_t pos_ = 0;
public:
    explicit Cursor(const Bytes& data): data_(data) {}
    size_t position() const { return pos_; }
    uint8_t byte() { require(pos_ < data_.size(), "truncated stream"); return data_[pos_++]; }
    uint64_t integer() {
        uint64_t result = 0;
        for (unsigned shift = 0; shift < 64; shift += 7) {
            uint8_t b = byte();
            require(shift < 63 || b <= 1, "integer overflow");
            result |= uint64_t(b & 127) << shift;
            if (!(b & 128)) return result;
        }
        throw std::runtime_error("invalid integer");
    }
    std::string string(size_t n) {
        require(n <= data_.size() - pos_, "truncated string");
        std::string s(data_.begin() + pos_, data_.begin() + pos_ + n);
        pos_ += n; return s;
    }
    void end() const { require(pos_ == data_.size(), "unexpected trailing stream data"); }
};
inline void append(Bytes& out, const std::string& s) { out.insert(out.end(), s.begin(), s.end()); }
inline uint64_t hash_context(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
// Stable CRC-32/ISO-HDLC. Used for block payloads and exact reconstructed bytes.
inline uint32_t crc32(const uint8_t* p, size_t n, uint32_t crc = 0) {
    static const auto table = [] {
        std::array<uint32_t, 256> t{};
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int b = 0; b < 8; ++b) c = (c >> 1) ^ ((c & 1) ? 0xedb88320U : 0);
            t[i] = c;
        }
        return t;
    }();
    crc = ~crc;
    for (size_t i = 0; i < n; ++i) crc = table[(crc ^ p[i]) & 255] ^ (crc >> 8);
    return ~crc;
}
inline uint32_t crc32(const Bytes& b) { return crc32(b.data(), b.size()); }
}
