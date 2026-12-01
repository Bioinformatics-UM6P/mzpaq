#pragma once
#include "common.hpp"

namespace mzpaq {
struct Record {
    std::array<std::string, 4> line;
    // 0: no terminator, 1: LF, 2: CRLF.
    std::array<uint8_t, 4> ending{};
    uint64_t size() const;
};
bool read_record(std::istream& in, Record& record, uint64_t index);
void validate(const Record& r, uint64_t index);
Bytes original(const std::vector<Record>& records);
struct Streams { Bytes metadata, headers, sequence, qualities; };
Streams split(const std::vector<Record>& records);
std::vector<Record> join(const Streams& streams, uint64_t raw_size, uint32_t count);
}
