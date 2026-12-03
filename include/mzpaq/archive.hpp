#pragma once
#include "codec.hpp"
namespace mzpaq {
constexpr unsigned max_threads = 32;
struct Options {
    unsigned level = 2;
    uint64_t block_size = 8 * MiB;
    Codec quality = Codec::zpaq;
    unsigned threads = 1;
};
void compress_file(const std::filesystem::path& input, const std::filesystem::path& output, const Options& options);
void decompress_file(const std::filesystem::path& input, const std::filesystem::path& output, unsigned threads = 1);
void test_file(const std::filesystem::path& input, unsigned threads = 1);
}
