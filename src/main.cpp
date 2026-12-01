#include "mzpaq/archive.hpp"
#include <iostream>

namespace {
constexpr char version[] = "2.0.0";

void help() {
    std::cout << "MZPAQ " << version << "\n"
        "Usage:\n"
        "  mzpaq compress INPUT.fastq OUTPUT.mzq [--quality zpaq|lzma] [--level 1|2|3] [--block-size BYTES]\n"
        "  mzpaq decompress INPUT.mzq OUTPUT.fastq\n"
        "  mzpaq test INPUT.mzq\n"
        "  mzpaq --version\n\n"
        "Defaults: ZPAQ quality scores, DNA level 2, 8388608-byte block budget.\n"
        "Unwrapped four-line FASTQ only. Input and existing output files are preserved.\n";
}
uint64_t number(const std::string& text) {
    mzpaq::require(!text.empty() && text.find_first_not_of("0123456789") == std::string::npos, "expected an unsigned integer");
    size_t used = 0; auto n = std::stoull(text, &used);
    mzpaq::require(used == text.size(), "invalid numeric argument"); return n;
}
}
int main(int argc, char** argv) {
    try {
        if (argc == 1 || (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h"))) { help(); return 0; }
        std::string command = argv[1];
        if (command == "--version" && argc == 2) {
            std::cout << "mzpaq " << version << " (archive v1)\n";
            return 0;
        }
        if (command == "test") {
            mzpaq::require(argc == 3, "usage: mzpaq test INPUT.mzq"); mzpaq::test_file(argv[2]);
        } else if (command == "decompress") {
            mzpaq::require(argc == 4, "usage: mzpaq decompress INPUT.mzq OUTPUT.fastq"); mzpaq::decompress_file(argv[2], argv[3]);
        } else if (command == "compress") {
            mzpaq::require(argc >= 4, "usage: mzpaq compress INPUT.fastq OUTPUT.mzq [options]");
            mzpaq::Options options;
            for (int i = 4; i < argc; i += 2) {
                std::string flag = argv[i]; mzpaq::require(i + 1 < argc, "missing value for " + flag);
                std::string value = argv[i + 1];
                if (flag == "--quality") {
                    mzpaq::require(value == "zpaq" || value == "lzma", "quality codec must be zpaq or lzma");
                    options.quality = value == "zpaq" ? mzpaq::Codec::zpaq : mzpaq::Codec::lzma;
                } else if (flag == "--level") {
                    auto n = number(value); mzpaq::require(n >= 1 && n <= 3, "level must be 1, 2, or 3"); options.level = unsigned(n);
                } else if (flag == "--block-size") options.block_size = number(value);
                else throw std::runtime_error("unknown option: " + flag);
            }
            mzpaq::compress_file(argv[2], argv[3], options);
        } else throw std::runtime_error("unknown command: " + command + " (use --help)");
        return 0;
    } catch (const std::exception& e) { std::cerr << "mzpaq: " << e.what() << '\n'; return 1; }
}
