#include "mzpaq/archive.hpp"
#include "mzpaq/fastq.hpp"
#include <iostream>
#include <memory>
#include <random>

namespace mzpaq {
namespace {
constexpr uint32_t block_tag = 0x314b4c42; // BLK1
constexpr uint32_t end_tag = 0x31444e45;   // END1
constexpr uint64_t max_payload = 2 * max_block + MiB;
void put32(Bytes& b, uint32_t x) { for (int i = 0; i < 4; ++i) { b.push_back(uint8_t(x)); x >>= 8; } }
void put64(Bytes& b, uint64_t x) { for (int i = 0; i < 8; ++i) { b.push_back(uint8_t(x)); x >>= 8; } }
uint32_t get32(Cursor& c) { uint32_t x = 0; for (int i = 0; i < 4; ++i) x |= uint32_t(c.byte()) << (8 * i); return x; }
uint64_t get64(Cursor& c) { uint64_t x = 0; for (int i = 0; i < 8; ++i) x |= uint64_t(c.byte()) << (8 * i); return x; }
void write(std::ostream& out, const Bytes& b) {
    out.write(reinterpret_cast<const char*>(b.data()), std::streamsize(b.size()));
    require(bool(out), "output write failed (check disk space)");
}
Bytes read(std::istream& in, size_t n) {
    Bytes b(n);
    in.read(reinterpret_cast<char*>(b.data()), std::streamsize(n));
    require(size_t(in.gcount()) == n && !in.bad(), "truncated archive or read failure"); return b;
}
void write_checked(std::ostream& out, Bytes b) { put32(b, crc32(b)); write(out, b); }
Bytes read_checked(std::istream& in, size_t n) {
    auto b = read(in, n); auto check = read(in, 4); Cursor cursor(check);
    require(crc32(b) == get32(cursor), "archive header checksum mismatch"); return b;
}
class Output {
    std::filesystem::path target_, directory_, temporary_;
public:
    std::ofstream stream;
    explicit Output(const std::filesystem::path& target): target_(target) {
        require(!std::filesystem::exists(target), "output already exists: " + target.string());
        std::random_device random;
        for (int attempt = 0; attempt < 20; ++attempt) {
            directory_ = target; directory_ += ".tmp-" + std::to_string(random());
            std::error_code ec;
            if (std::filesystem::create_directory(directory_, ec)) break;
            require(attempt < 19 && (!ec || ec == std::errc::file_exists), "cannot create temporary output directory");
        }
        temporary_ = directory_ / "data";
        stream.open(temporary_, std::ios::binary);
        if (!stream) {
            std::error_code ec; std::filesystem::remove(directory_, ec);
            throw std::runtime_error("cannot create output: " + target.string());
        }
    }
    void commit() {
        stream.flush(); require(bool(stream), "output flush failed");
        stream.close(); require(!stream.fail(), "output close failed");
        // A hard link publishes the completed file atomically and cannot replace
        // an existing destination, even if another process creates it meanwhile.
        std::error_code ec;
        std::filesystem::create_hard_link(temporary_, target_, ec);
        require(!ec, "cannot publish output (destination exists or filesystem does not support hard links): " + ec.message());
    }
    ~Output() {
        stream.close(); std::error_code ec;
        if (!temporary_.empty()) std::filesystem::remove(temporary_, ec);
        if (!directory_.empty()) std::filesystem::remove(directory_, ec);
    }
};
std::vector<size_t> header_lengths(const Bytes& meta, uint32_t count, uint64_t raw_size) {
    require(count <= (raw_size + 1) / 6, "invalid record count");
    Cursor cursor(meta); std::vector<size_t> lengths;
    uint64_t total = 0;
    for (uint32_t i = 0; i < count; ++i) {
        auto n = cursor.integer(), sequence = cursor.integer();
        require(n <= raw_size && sequence <= raw_size, "invalid metadata length");
        total += n; require(total <= raw_size, "header length sum exceeds block size");
        lengths.push_back(size_t(n));
        for (int j = 0; j < 4; ++j) require(cursor.byte() <= 2, "invalid line ending");
        auto mode = cursor.byte(); require(mode <= 2, "invalid separator mode");
        if (mode == 2) {
            auto k = cursor.integer(); require(k <= raw_size, "invalid separator length");
            cursor.string(size_t(k));
        }
    }
    cursor.end(); return lengths;
}
struct Encoded { Codec codec; uint64_t raw_size; Bytes bytes; };
Encoded pack(const Bytes& data, Codec codec, unsigned level, const std::vector<size_t>& lengths) {
    Bytes bytes;
    if (codec == Codec::headers) bytes = encode_headers(data, lengths);
    else if (codec == Codec::dna) bytes = encode_dna(data, level);
    else bytes = encode_general(data, codec, level);
    // Tiny or incompressible streams may be stored directly. This is a container
    // choice; DNA is never handed off to a general-purpose compressor.
    if (bytes.size() >= data.size()) return {Codec::raw, data.size(), data};
    return {codec, data.size(), std::move(bytes)};
}
void pack_block(std::ostream& out, const std::vector<Record>& records, const Options& options,
                uint64_t& total, uint64_t& count, uint64_t& blocks, uint32_t& checksum) {
    auto raw = original(records); auto streams = split(records);
    std::vector<size_t> lengths;
    for (const auto& r: records) lengths.push_back(r.line[0].size() - 1);
    Bytes payload;
    auto append_stream = [&](const Bytes& data, Codec codec) {
        require(data.size() <= max_block, "stream exceeds block limit");
        auto e = pack(data, codec, options.level, lengths);
        payload.push_back(uint8_t(e.codec)); put64(payload, e.raw_size); put64(payload, e.bytes.size());
        payload.insert(payload.end(), e.bytes.begin(), e.bytes.end());
    };
    append_stream(streams.metadata, Codec::lzma);
    append_stream(streams.headers, Codec::headers);
    append_stream(streams.sequence, Codec::dna);
    append_stream(streams.qualities, options.quality);
    require(payload.size() <= max_payload, "compressed block exceeds size limit");
    Bytes header; put32(header, block_tag); put64(header, raw.size());
    put32(header, uint32_t(records.size())); put32(header, crc32(raw));
    put64(header, payload.size()); put32(header, crc32(payload));
    write_checked(out, header); write(out, payload);
    total += raw.size(); count += records.size(); ++blocks;
    checksum = crc32(raw.data(), raw.size(), checksum);
}
void decode_file(const std::filesystem::path& input, std::ostream* out) {
    std::ifstream in(input, std::ios::binary); require(bool(in), "cannot open archive: " + input.string());
    auto bytes = read_checked(in, 28); Cursor header(bytes);
    require(header.string(8) == "MZPAQCPP", "not an MZPAQ C++ archive");
    require(get32(header) == 1, "unsupported archive version");
    unsigned level = get32(header), quality = get32(header);
    uint64_t block_size = get64(header);
    require(level >= 1 && level <= 3 && (quality == 3 || quality == 4) &&
            block_size >= 1024 && block_size <= max_block, "invalid archive options");
    uint64_t total = 0, records = 0, blocks = 0; uint32_t checksum = 0;
    bool previous_terminated = true;
    for (;;) {
        // All frame headers have 32 bytes plus CRC; tag distinguishes the footer.
        auto frame = read_checked(in, 32); Cursor f(frame); auto tag = get32(f);
        if (tag == end_tag) {
            auto expected_total = get64(f), expected_records = get64(f), expected_blocks = get64(f);
            auto expected_checksum = get32(f);
            require(total == expected_total && records == expected_records && blocks == expected_blocks &&
                checksum == expected_checksum, "archive footer totals/checksum mismatch");
            require(in.peek() == std::char_traits<char>::eof() && !in.bad(), "trailing archive data");
            std::cerr << (out ? "Decompressed " : "Verified ") << records << " records, " << total << " bytes, " << blocks << " blocks\n";
            return;
        }
        require(tag == block_tag && previous_terminated, "invalid block tag or missing record terminator");
        uint64_t raw_size = get64(f); uint32_t count = get32(f), raw_crc = get32(f);
        uint64_t payload_size = get64(f); uint32_t payload_crc = get32(f);
        require(raw_size > 0 && raw_size <= max_block && count > 0 && count <= (raw_size + 1) / 6 &&
                payload_size <= max_payload, "invalid block dimensions");
        auto payload = read(in, size_t(payload_size));
        require(crc32(payload) == payload_crc, "compressed block checksum mismatch");
        Cursor p(payload); Streams s; std::vector<size_t> lengths;
        for (unsigned stream = 0; stream < 4; ++stream) {
            auto codec = Codec(p.byte()); auto n = get64(p), encoded_size = get64(p);
            require(n <= max_block && encoded_size <= max_payload, "invalid stream dimensions");
            require(codec == Codec::raw ||
                (stream == 0 && codec == Codec::lzma) ||
                (stream == 1 && codec == Codec::headers) ||
                (stream == 2 && codec == Codec::dna) ||
                (stream == 3 && uint8_t(codec) == quality), "unexpected stream codec");
            auto text = p.string(size_t(encoded_size)); Bytes encoded(text.begin(), text.end()), decoded;
            if (codec == Codec::headers) decoded = decode_headers(encoded, lengths);
            else if (codec == Codec::dna) decoded = decode_dna(encoded, size_t(n), level);
            else decoded = decode_general(encoded, codec, size_t(n));
            require(decoded.size() == n, "decoded stream size mismatch");
            if (stream == 0) { s.metadata = std::move(decoded); lengths = header_lengths(s.metadata, count, raw_size); }
            else if (stream == 1) s.headers = std::move(decoded);
            else if (stream == 2) s.sequence = std::move(decoded);
            else s.qualities = std::move(decoded);
        }
        p.end(); auto restored = join(s, raw_size, count); auto raw = original(restored);
        require(crc32(raw) == raw_crc, "reconstructed block checksum mismatch");
        previous_terminated = restored.back().ending[3] != 0;
        if (out) write(*out, raw);
        total += raw_size; records += count; ++blocks;
        checksum = crc32(raw.data(), raw.size(), checksum);
    }
}
}
void compress_file(const std::filesystem::path& input, const std::filesystem::path& output, const Options& options) {
    require(options.level >= 1 && options.level <= 3, "level must be 1, 2, or 3");
    require(options.block_size >= 1024 && options.block_size <= max_block, "block size must be 1024..67108864 bytes");
    require(options.quality == Codec::zpaq || options.quality == Codec::lzma, "invalid quality codec");
    std::ifstream in(input, std::ios::binary); require(bool(in), "cannot open FASTQ: " + input.string());
    Output destination(output);
    Bytes header; append(header, "MZPAQCPP"); put32(header, 1); put32(header, options.level);
    put32(header, uint8_t(options.quality)); put64(header, options.block_size); write_checked(destination.stream, header);
    std::vector<Record> batch; uint64_t budget = 0, total = 0, count = 0, blocks = 0, index = 0;
    uint32_t checksum = 0; Record record;
    while (read_record(in, record, index + 1)) {
        ++index;
        auto cost = record.size() + 16;
        if (!batch.empty() && (cost > options.block_size - std::min(budget, options.block_size) || batch.size() >= 500000)) {
            pack_block(destination.stream, batch, options, total, count, blocks, checksum);
            batch.clear(); budget = 0;
        }
        budget += cost; batch.push_back(std::move(record));
    }
    if (!batch.empty()) pack_block(destination.stream, batch, options, total, count, blocks, checksum);
    Bytes footer; put32(footer, end_tag); put64(footer, total); put64(footer, count);
    put64(footer, blocks); put32(footer, checksum); write_checked(destination.stream, footer);
    destination.commit();
    std::cerr << "Compressed " << count << " records, " << total << " bytes, " << blocks << " blocks\n";
}
void decompress_file(const std::filesystem::path& input, const std::filesystem::path& output) {
    Output destination(output); decode_file(input, &destination.stream); destination.commit();
}
void test_file(const std::filesystem::path& input) { decode_file(input, nullptr); }
}
