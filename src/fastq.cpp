#include "mzpaq/fastq.hpp"

namespace mzpaq {
uint64_t Record::size() const {
    uint64_t n = 0;
    for (size_t i = 0; i < 4; ++i) n += line[i].size() + ending[i];
    return n;
}
static bool read_line(std::istream& in, std::string& line, uint8_t& ending) {
    line.clear(); ending = 0;
    bool any = false;
    auto* buf = in.rdbuf();
    for (;;) {
        auto c = buf->sbumpc();
        if (c == std::char_traits<char>::eof()) {
            require(!in.bad(), "input read failure"); return any;
        }
        any = true;
        if (c == '\n') {
            ending = 1;
            if (!line.empty() && line.back() == '\r') { line.pop_back(); ending = 2; }
            return true;
        }
        require(line.size() < max_block / 2, "FASTQ line exceeds 32 MiB limit");
        line.push_back(char(c));
    }
}
void validate(const Record& r, uint64_t index) {
    const auto fail = [index](const std::string& reason) {
        throw std::runtime_error("FASTQ record " + std::to_string(index) + ": " + reason);
    };
    if (r.line[0].empty() || r.line[0][0] != '@') fail("identifier must begin with @");
    if (r.line[2].empty() || r.line[2][0] != '+') fail("separator must begin with + (wrapped FASTQ is unsupported)");
    if (r.line[1].size() != r.line[3].size()) fail("sequence and quality lengths differ");
    for (size_t i = 0; i < 4; ++i) {
        if (r.ending[i] > 2 || (i < 3 && r.ending[i] == 0)) fail("invalid line ending");
        for (unsigned char c: r.line[i]) {
            if (i == 1 || i == 3) { if (c < 33 || c > 126) fail("sequence/quality must contain printable ASCII without spaces"); }
            else if (c < 32 && c != '\t') fail("invalid control character");
        }
    }
    if (r.size() > max_block) fail("record exceeds 64 MiB limit");
}
bool read_record(std::istream& in, Record& r, uint64_t index) {
    if (!read_line(in, r.line[0], r.ending[0])) return false;
    for (size_t i = 1; i < 4; ++i) {
        bool ok = read_line(in, r.line[i], r.ending[i]);
        require(ok || (i == 3 && r.line[1].empty()), "truncated FASTQ record " + std::to_string(index));
    }
    validate(r, index); return true;
}
Bytes original(const std::vector<Record>& records) {
    Bytes result;
    size_t size = 0; for (const auto& r: records) size += r.size();
    require(size <= max_block, "block exceeds size limit"); result.reserve(size);
    for (const auto& r: records) for (size_t i = 0; i < 4; ++i) {
        append(result, r.line[i]);
        if (r.ending[i] == 2) result.push_back('\r');
        if (r.ending[i]) result.push_back('\n');
    }
    return result;
}
Streams split(const std::vector<Record>& records) {
    Streams s;
    for (const auto& r: records) {
        varint(s.metadata, r.line[0].size() - 1);
        varint(s.metadata, r.line[1].size());
        for (auto e: r.ending) s.metadata.push_back(e);
        if (r.line[2] == "+") s.metadata.push_back(0);
        else if (r.line[2].substr(1) == r.line[0].substr(1)) s.metadata.push_back(1);
        else { s.metadata.push_back(2); varint(s.metadata, r.line[2].size() - 1); append(s.metadata, r.line[2].substr(1)); }
        append(s.headers, r.line[0].substr(1));
        append(s.sequence, r.line[1]); append(s.qualities, r.line[3]);
    }
    return s;
}
std::vector<Record> join(const Streams& s, uint64_t raw_size, uint32_t count) {
    require(count <= (raw_size + 1) / 6, "invalid record count");
    Cursor meta(s.metadata), heads(s.headers), seq(s.sequence), qual(s.qualities);
    std::vector<Record> records; uint64_t total = 0;
    for (uint32_t i = 0; i < count; ++i) {
        uint64_t hn = meta.integer(), sn = meta.integer();
        require(hn <= raw_size && sn <= raw_size, "invalid record length");
        Record r;
        for (auto& e: r.ending) e = meta.byte();
        r.line[0] = "@" + heads.string(size_t(hn));
        r.line[1] = seq.string(size_t(sn)); r.line[3] = qual.string(size_t(sn));
        uint8_t mode = meta.byte();
        require(mode <= 2, "invalid separator mode");
        r.line[2] = "+";
        if (mode == 1) r.line[2] += r.line[0].substr(1);
        if (mode == 2) {
            auto n = meta.integer(); require(n <= raw_size, "invalid separator length");
            r.line[2] += meta.string(size_t(n));
        }
        validate(r, i + 1);
        require(i + 1 == count || r.ending[3] != 0, "missing line ending before next record");
        total += r.size(); require(total <= raw_size, "reconstructed size exceeds block size");
        records.push_back(std::move(r));
    }
    meta.end(); heads.end(); seq.end(); qual.end();
    require(total == raw_size, "reconstructed block size mismatch");
    return records;
}
}
