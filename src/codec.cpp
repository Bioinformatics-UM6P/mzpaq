#include "mzpaq/codec.hpp"
#include "mzpaq/model.hpp"
#include "libzpaq.h"
#include <lzma.h>
#include <cmath>
#include <cstring>
#include <numeric>

void libzpaq::error(const char* message) { throw std::runtime_error(std::string("ZPAQ: ") + message); }

namespace mzpaq {
namespace {
std::vector<unsigned> orders(unsigned level) {
    if (level == 1) return {4, 12};
    if (level == 2) return {4, 10, 16};
    require(level == 3, "invalid DNA level");
    return {4, 8, 12, 14, 16};
}
template<size_t N> Distribution<N> restrict_alphabet(Distribution<N> p, const std::array<bool, N>& alphabet) {
    for (size_t i = 0; i < N; ++i) if (!alphabet[i]) p.f[i] = 0;
    return p;
}
uint64_t header_context(const std::string& current, const std::string& previous, size_t pos, bool wide) {
    const auto prev = [&](size_t p) -> uint64_t {
        return p < previous.size() ? uint8_t(previous[p]) : 256;
    };
    uint64_t key = pos ? uint8_t(current[pos - 1]) : 256;
    if (!wide) key = (key << 9) | (pos > 1 ? uint8_t(current[pos - 2]) : 256);
    key = (key << 9) | prev(pos);
    return (key << 9) | (pos ? prev(pos - 1) : 256);
}
struct DnaModel {
    unsigned order;
    uint64_t mask;
    unsigned reverse_shift;
    ContextModel<4> table;
    explicit DnaModel(unsigned k): order(k), mask((uint64_t(1) << (2 * k)) - 1),
        reverse_shift(64 - 2 * (k + 1)), table(18, k >= 12 ? 20 : 1) {}
    Distribution<4> probabilities(uint64_t history) { return table.probabilities(history & mask); }
    void update(uint64_t history, uint64_t reverse_word, unsigned seen, unsigned symbol) {
        table.update(history & mask, symbol);
        if (seen >= order) {
            uint64_t rc = reverse_word >> reverse_shift;
            table.update(rc >> 2, unsigned(rc & 3));
        }
    }
};
struct DnaHistory {
    uint64_t forward = 0;
    uint64_t reverse = 0;
    unsigned seen = 0;

    void update(std::vector<DnaModel>& models, unsigned symbol) {
        // The newest complemented base is at the high end. Each model takes
        // its order + 1 most recent bases by shifting away the older ones.
        reverse = (reverse >> 2) | (uint64_t(3 - symbol) << 62);
        for (auto& model: models) model.update(forward, reverse, seen, symbol);
        forward = (forward << 2) | symbol;
        if (seen < 16) ++seen;
    }
};
std::vector<DnaModel> dna_models(unsigned level) {
    std::vector<DnaModel> models;
    for (unsigned k: orders(level)) models.emplace_back(k);
    return models;
}
Distribution<8> selector_distribution(ContextModel<8>& model, uint64_t key, size_t n) {
    auto p = model.probabilities(key);
    for (size_t i = n; i < 8; ++i) p.f[i] = 0;
    return p;
}
Bytes encode_main(const Bytes& bases, unsigned level) {
    auto models = dna_models(level);
    ContextModel<8> selectors(12);
    ArithmeticEncoder coder;
    DnaHistory history;
    uint64_t selector = 0;
    constexpr size_t span = 100;
    std::vector<std::array<Distribution<4>, span>> probability(models.size());
    std::vector<double> cost(models.size());
    for (size_t start = 0; start < bases.size(); start += span) {
        size_t count = std::min(span, bases.size() - start);
        std::fill(cost.begin(), cost.end(), 0);
        for (size_t j = 0; j < count; ++j) {
            unsigned symbol = bases[start + j];
            for (size_t m = 0; m < models.size(); ++m) {
                auto p = models[m].probabilities(history.forward);
                cost[m] += std::log2(double(p.total()) / p.f[symbol]);
                probability[m][j] = p;
            }
            history.update(models, symbol);
        }
        unsigned chosen = unsigned(std::min_element(cost.begin(), cost.end()) - cost.begin());
        selector_distribution(selectors, selector, models.size()).encode(coder, chosen);
        selectors.update(selector, chosen); selector = ((selector << 3) | chosen) & 4095;
        for (size_t j = 0; j < count; ++j) probability[chosen][j].encode(coder, bases[start + j]);
    }
    return coder.finish();
}
Bytes decode_main(const Bytes& data, size_t size, unsigned level) {
    auto models = dna_models(level);
    ContextModel<8> selectors(12);
    ArithmeticDecoder coder(data);
    DnaHistory history;
    uint64_t selector = 0;
    Bytes bases; bases.reserve(size);
    for (size_t start = 0; start < size; start += 100) {
        unsigned chosen = selector_distribution(selectors, selector, models.size()).decode(coder);
        selectors.update(selector, chosen); selector = ((selector << 3) | chosen) & 4095;
        size_t count = std::min(size_t(100), size - start);
        for (size_t j = 0; j < count; ++j) {
            unsigned symbol = models[chosen].probabilities(history.forward).decode(coder);
            history.update(models, symbol);
            bases.push_back(uint8_t(symbol));
        }
    }
    return bases;
}
Bytes encode_extra(const Bytes& values, const std::array<bool, 256>& alphabet) {
    ContextModel<256> model(14); ArithmeticEncoder coder;
    uint64_t context = 0;
    for (unsigned symbol: values) {
        restrict_alphabet(model.probabilities(context), alphabet).encode(coder, symbol);
        model.update(context, symbol); context = ((context << 8) | symbol) & 0x00ffffffffffffffULL;
    }
    return coder.finish();
}
Bytes decode_extra(const Bytes& data, size_t n, const std::array<bool, 256>& alphabet) {
    ContextModel<256> model(14); ArithmeticDecoder coder(data);
    uint64_t context = 0; Bytes result; result.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        unsigned symbol = restrict_alphabet(model.probabilities(context), alphabet).decode(coder);
        result.push_back(uint8_t(symbol)); model.update(context, symbol);
        context = ((context << 8) | symbol) & 0x00ffffffffffffffULL;
    }
    return result;
}
Bytes encode_case(const Bytes& values) {
    ContextModel<2> model(12); ArithmeticEncoder coder; uint64_t context = 0;
    for (unsigned symbol: values) {
        model.probabilities(context).encode(coder, symbol); model.update(context, symbol);
        context = ((context << 1) | symbol) & 4095;
    }
    return coder.finish();
}
Bytes decode_case(const Bytes& data, size_t n) {
    ContextModel<2> model(12); ArithmeticDecoder coder(data); uint64_t context = 0;
    Bytes result; result.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        unsigned symbol = model.probabilities(context).decode(coder); result.push_back(uint8_t(symbol));
        model.update(context, symbol); context = ((context << 1) | symbol) & 4095;
    }
    return result;
}
void packed(Bytes& out, const Bytes& part) { varint(out, part.size()); out.insert(out.end(), part.begin(), part.end()); }
Bytes unpacked(Cursor& cursor) {
    uint64_t n = cursor.integer(); require(n <= max_block + MiB, "invalid DNA substream size");
    auto s = cursor.string(size_t(n)); return Bytes(s.begin(), s.end());
}
int base_code(uint8_t c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
class MemoryReader: public libzpaq::Reader {
    const Bytes& data_; size_t pos_ = 0;
public:
    explicit MemoryReader(const Bytes& data): data_(data) {}
    int get() override { return pos_ < data_.size() ? data_[pos_++] : -1; }
    int read(char* p, int n) override {
        size_t count = std::min(size_t(n), data_.size() - pos_);
        if (count) std::memcpy(p, data_.data() + pos_, count);
        pos_ += count; return int(count);
    }
};
class MemoryWriter: public libzpaq::Writer {
    size_t limit_;
public:
    Bytes data;
    explicit MemoryWriter(size_t limit): limit_(limit) {}
    void put(int c) override { require(data.size() < limit_, "ZPAQ output exceeds limit"); data.push_back(uint8_t(c)); }
    void write(const char* p, int n) override {
        require(n >= 0 && size_t(n) <= limit_ - data.size(), "ZPAQ output exceeds limit");
        data.insert(data.end(), p, p + n);
    }
};
}
Bytes encode_headers(const Bytes& data, const std::vector<size_t>& lengths) {
    std::array<bool, 256> alphabet{};
    for (auto c: data) alphabet[c] = true;
    size_t n = std::count(alphabet.begin(), alphabet.end(), true);
    Bytes out; varint(out, n);
    for (size_t i = 0; i < 256; ++i) if (alphabet[i]) out.push_back(uint8_t(i));
    ContextModel<256> model(15); ArithmeticEncoder coder;
    std::string previous; size_t offset = 0;
    for (size_t length: lengths) {
        require(length <= data.size() - offset, "invalid header length");
        std::string current;
        for (size_t pos = 0; pos < length; ++pos) {
            auto key = header_context(current, previous, pos, n > 50);
            unsigned symbol = data[offset++];
            restrict_alphabet(model.probabilities(key), alphabet).encode(coder, symbol);
            model.update(key, symbol); current.push_back(char(symbol));
        }
        previous = std::move(current);
    }
    require(offset == data.size(), "header size mismatch");
    auto bits = coder.finish(); out.insert(out.end(), bits.begin(), bits.end()); return out;
}
Bytes decode_headers(const Bytes& data, const std::vector<size_t>& lengths) {
    Cursor cursor(data); uint64_t n = cursor.integer(); require(n <= 256, "invalid header alphabet");
    std::array<bool, 256> alphabet{};
    for (size_t i = 0; i < n; ++i) { unsigned c = cursor.byte(); require(!alphabet[c], "duplicate alphabet symbol"); alphabet[c] = true; }
    Bytes bits(data.begin() + cursor.position(), data.end());
    ArithmeticDecoder coder(bits); ContextModel<256> model(15);
    Bytes out; std::string previous;
    for (size_t length: lengths) {
        require(length <= max_block - out.size(), "invalid header size");
        std::string current;
        for (size_t pos = 0; pos < length; ++pos) {
            auto key = header_context(current, previous, pos, n > 50);
            unsigned symbol = restrict_alphabet(model.probabilities(key), alphabet).decode(coder);
            model.update(key, symbol); current.push_back(char(symbol)); out.push_back(uint8_t(symbol));
        }
        previous = std::move(current);
    }
    return out;
}
Bytes encode_dna(const Bytes& data, unsigned level) {
    Bytes main, extra, cases; main.reserve(data.size()); cases.reserve(data.size());
    bool upper = false, lower = false, non_acgt = false;
    std::array<bool, 256> alphabet{}; alphabet[0] = true;
    for (auto c: data) {
        int b = base_code(c); main.push_back(uint8_t(b < 0 ? 0 : b));
        bool lc = b >= 0 && c >= 'a'; cases.push_back(uint8_t(lc));
        if (b >= 0) { lower |= lc; upper |= !lc; }
        else { non_acgt = true; alphabet[c] = true; }
        if (b <= 0) extra.push_back(b == 0 ? 0 : c);
    }
    Bytes out; out.push_back(uint8_t((non_acgt ? 1 : 0) | (upper && lower ? 2 : 0) | (lower && !upper ? 4 : 0)));
    if (non_acgt) {
        varint(out, std::count(alphabet.begin(), alphabet.end(), true));
        for (size_t i = 0; i < 256; ++i) if (alphabet[i]) out.push_back(uint8_t(i));
    }
    packed(out, encode_main(main, level));
    if (non_acgt) packed(out, encode_extra(extra, alphabet));
    if (upper && lower) packed(out, encode_case(cases));
    return out;
}
Bytes decode_dna(const Bytes& data, size_t size, unsigned level) {
    Cursor cursor(data); uint8_t flags = cursor.byte();
    require(flags <= 7 && !((flags & 2) && (flags & 4)), "invalid DNA flags");
    std::array<bool, 256> alphabet{};
    if (flags & 1) {
        auto n = cursor.integer(); require(n >= 2 && n <= 256, "invalid extra alphabet");
        for (uint64_t i = 0; i < n; ++i) { auto c = cursor.byte(); require(!alphabet[c], "duplicate extra symbol"); alphabet[c] = true; }
        require(alphabet[0], "missing A sentinel");
    }
    auto main = decode_main(unpacked(cursor), size, level);
    Bytes extra, cases;
    if (flags & 1) extra = decode_extra(unpacked(cursor), size_t(std::count(main.begin(), main.end(), 0)), alphabet);
    if (flags & 2) cases = decode_case(unpacked(cursor), size);
    cursor.end();
    size_t extra_pos = 0;
    for (size_t i = 0; i < size; ++i) {
        uint8_t c = uint8_t("ACGT"[main[i]]);
        bool standard = true;
        if (main[i] == 0 && (flags & 1)) {
            uint8_t e = extra[extra_pos++];
            if (e) { require(base_code(e) < 0, "canonical base in extra stream"); c = e; standard = false; }
        }
        if (standard && ((flags & 4) || ((flags & 2) && cases[i]))) c += 'a' - 'A';
        main[i] = c;
    }
    return main;
}
Bytes encode_general(const Bytes& data, Codec codec, unsigned /*level*/) {
    if (codec == Codec::raw) return data;
    if (codec == Codec::lzma) {
        Bytes out(lzma_stream_buffer_bound(data.size())); size_t pos = 0;
        lzma_ret status = lzma_easy_buffer_encode(6, LZMA_CHECK_CRC64, nullptr,
            data.data(), data.size(), out.data(), &pos, out.size());
        require(status == LZMA_OK, "LZMA compression failed"); out.resize(pos); return out;
    }
    require(codec == Codec::zpaq, "unsupported general codec");
    MemoryReader in(data); MemoryWriter out(max_block + MiB);
    // Context-mixing level 5, at most 4 MiB per internal ZPAQ block.
    libzpaq::compress(&in, &out, "52"); return std::move(out.data);
}
Bytes decode_general(const Bytes& data, Codec codec, size_t size) {
    require(size <= max_block, "stream exceeds size limit");
    if (codec == Codec::raw) { require(data.size() == size, "raw size mismatch"); return data; }
    if (codec == Codec::lzma) {
        Bytes out(size ? size : 1); size_t in_pos = 0, out_pos = 0;
        uint64_t memory_limit = 128 * MiB;
        auto status = lzma_stream_buffer_decode(&memory_limit, 0, nullptr, data.data(), &in_pos,
            data.size(), out.data(), &out_pos, size);
        require(status == LZMA_OK && in_pos == data.size() && out_pos == size, "invalid LZMA stream");
        out.resize(size); return out;
    }
    require(codec == Codec::zpaq, "unsupported general codec");
    MemoryReader in(data); MemoryWriter out(size);
    libzpaq::decompress(&in, &out);
    require(out.data.size() == size, "ZPAQ size mismatch"); return std::move(out.data);
}
}
