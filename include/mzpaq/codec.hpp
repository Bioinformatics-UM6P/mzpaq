#pragma once
#include "common.hpp"

namespace mzpaq {
enum class Codec: uint8_t { raw = 0, headers = 1, dna = 2, lzma = 3, zpaq = 4 };
Bytes encode_headers(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_headers(const Bytes& data, const std::vector<size_t>& lengths);
Bytes encode_dna(const Bytes& data, unsigned level);
Bytes decode_dna(const Bytes& data, size_t size, unsigned level);
Bytes encode_general(const Bytes& data, Codec codec, unsigned level);
Bytes decode_general(const Bytes& data, Codec codec, size_t size);
}
