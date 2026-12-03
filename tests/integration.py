"""Black-box losslessness, codec coverage, and failure-handling tests.

Pass the path to the built MZPAQ executable. See validation/README.md
for Windows and Linux commands.
No Python packages are needed. All generated data live in a temporary directory.
"""
import hashlib
import pathlib
import random
import struct
import subprocess
import sys
import tempfile
import unittest

EXE = pathlib.Path(sys.argv.pop(1)).resolve()


def run(*args, ok=True):
    process = subprocess.run([str(EXE), *map(str, args)], capture_output=True, timeout=180)
    if ok and process.returncode:
        raise AssertionError(process.stderr.decode(errors="replace"))
    if not ok and not process.returncode:
        raise AssertionError("command unexpectedly succeeded")
    return process


def frames(data):
    offset = 32
    blocks = []
    while data[offset:offset + 4] == b"BLK1":
        raw, count, crc, size, payload_crc = struct.unpack_from("<QIIQI", data, offset + 4)
        start = offset
        offset += 36
        pos = offset
        streams = []
        for _ in range(4):
            codec, raw_length, encoded_length = struct.unpack_from("<BQQ", data, pos)
            streams.append((codec, raw_length, encoded_length, pos + 17))
            pos += 17 + encoded_length
        assert pos == offset + size
        blocks.append((start, size, streams))
        offset += size
    assert data[offset:offset + 4] == b"END1"
    return blocks, offset


def fixture(n=150, mixed=True):
    result = bytearray()
    sequence = b"ACGTNNRYacgtACGT" if mixed else b"ACGTACGTACGTACGT"
    for i in range(n):
        header = f"@instrument:1:flowcell:1:1101:{i}:42 paired info".encode()
        seq = sequence * (1 + i % 7)
        plus = [b"+", b"+" + header[1:], b"+custom comment"][i % 3]
        endings = [b"\n", b"\r\n", b"\n", b"\r\n"] if mixed else [b"\n"] * 4
        for line, ending in zip([header, seq, plus, b"I" * len(seq)], endings):
            result.extend(line + ending)
    return bytes(result)


class Integration(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mzpaq-test-")
        self.root = pathlib.Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def roundtrip(self, content, quality="lzma", level=2, block_size=8388608, stem="sample"):
        source = self.root / (stem + " input.fastq")
        archive = self.root / (stem + " archive.mzq")
        restored = self.root / (stem + " restored.fastq")
        source.write_bytes(content)
        run("compress", source, archive, "--quality", quality, "--level", level, "--block-size", block_size)
        run("test", archive)
        run("decompress", archive, restored)
        self.assertEqual(restored.read_bytes(), content)
        self.assertEqual(hashlib.sha256(source.read_bytes()).digest(), hashlib.sha256(restored.read_bytes()).digest())
        return archive

    def test_competing_models_all_levels_and_both_header_orders(self):
        for level in (1, 2, 3):
            archive = self.roundtrip(fixture(), level=level, stem=f"level-{level}")
            blocks, _ = frames(archive.read_bytes())
            # Verify these tests actually exercised our arithmetic encoders,
            # rather than passing solely through the raw-stream fallback.
            self.assertEqual([s[0] for s in blocks[0][2]], [3, 1, 2, 3])
        rng = random.Random(492)
        records = []
        for i in range(60):
            header = bytes(rng.choices(range(33, 127), k=140))
            sequence = bytes(rng.choices(b"ACGTNacgtRY.-", k=500))
            quality = bytes(rng.choices(range(33, 127), k=500))
            records.append(b"@" + header + b"\n" + sequence + b"\n+\n" + quality + b"\n")
        archive = self.roundtrip(b"".join(records), stem="wide")
        blocks, _ = frames(archive.read_bytes())
        self.assertEqual(blocks[0][2][1][0], 1)

    def test_zpaq_is_embedded_and_used(self):
        archive = self.roundtrip(fixture(), quality="zpaq", stem="zpaq")
        blocks, _ = frames(archive.read_bytes())
        self.assertEqual(blocks[0][2][3][0], 4)

    def test_empty_tiny_and_missing_final_newline(self):
        for i, content in enumerate((b"", b"@r\nA\n+\n!", b"@\n\n+\n\n", b"@\n\n+\n", fixture(8)[:-2])):
            self.roundtrip(content, stem=f"tiny-{i}")

    def test_many_blocks_and_large_single_record(self):
        archive = self.roundtrip(fixture(40), block_size=1024, stem="blocks")
        blocks, _ = frames(archive.read_bytes())
        self.assertGreater(len(blocks), 3)
        self.roundtrip(b"@long\r\n" + b"acgt" * 10000 + b"\r\n+long\n" + b"I" * 40000,
                       block_size=1024, stem="long")

    def test_parallel_blocks_preserve_archive_bytes_and_order(self):
        content = fixture(100)[:-2]
        source = self.root / "parallel.fastq"
        source.write_bytes(content)
        for quality in ("zpaq", "lzma"):
            args = ("--quality", quality, "--block-size", 4096)
            workers = 3 if quality == "zpaq" else 64
            serial = self.root / f"{quality}-serial.mzq"
            parallel = self.root / f"{quality}-parallel.mzq"
            restored = self.root / f"{quality}-restored.fastq"
            run("compress", source, serial, *args, "--threads", 1)
            result = run("compress", source, parallel, *args, "--threads", workers)
            self.assertEqual(b"more than 32 block workers can require substantial RAM" in result.stderr,
                             workers > 32)
            data = parallel.read_bytes()
            self.assertEqual(data, serial.read_bytes())
            blocks, _ = frames(data)
            self.assertGreater(len(blocks), 3)
            self.assertTrue(any(block[2][3][0] == (4 if quality == "zpaq" else 3) for block in blocks))
            run("test", serial, "--threads", workers)
            run("decompress", serial, restored, "--threads", workers)
            self.assertEqual(restored.read_bytes(), content)

            broken = self.root / f"{quality}-broken.mzq"
            failed_output = self.root / f"{quality}-failed.fastq"
            damaged = bytearray(data)
            damaged[blocks[1][0] + 36] ^= 1
            broken.write_bytes(damaged)
            self.assertIn(b"compressed block checksum mismatch", run("test", broken, "--threads", 3, ok=False).stderr)
            run("decompress", broken, failed_output, "--threads", 3, ok=False)
            self.assertFalse(failed_output.exists())

        source.write_bytes(fixture(100) + b"incomplete\n")
        failed_archive = self.root / "incomplete.mzq"
        run("compress", source, failed_archive, "--threads", 3, "--block-size", 4096, ok=False)
        self.assertFalse(failed_archive.exists())
        self.assertFalse(list(self.root.glob("*.tmp-*")))

    def test_all_noncanonical_printable_symbols(self):
        seq = bytes(range(33, 127)) * 30
        self.roundtrip(b"@all\n" + seq + b"\n+\n" + b"!" * len(seq) + b"\n", stem="all-symbols")
        for i, sequence in enumerate((b"acgt" * 1000, b"ACGT" * 1000, b"NRY.-nry" * 1000)):
            self.roundtrip(b"@case\n" + sequence + b"\n+\n" + b"I" * len(sequence) + b"\n", stem=f"case-{i}")

    def test_invalid_fastq_leaves_no_output(self):
        invalid = [b"bad\nAC\n+\nII\n", b"@r\nAC\n+\nI\n", b"@r\nAC\n-\nII\n",
                   b"@r\nAC\n+\n", b"@r\nA C\n+\nIII\n", b"@r\nA\n+\n \n",
                   b"@r\nAC\nGT\n+\nIIII\n", fixture(10) + b"broken\n"]
        for i, content in enumerate(invalid):
            source, target = self.root / f"bad-{i}.fq", self.root / f"bad-{i}.mzq"
            source.write_bytes(content)
            run("compress", source, target, "--quality", "lzma", "--block-size", 1024, ok=False)
            self.assertFalse(target.exists())
            self.assertEqual(source.read_bytes(), content)
        self.assertFalse(list(self.root.glob("*.tmp-*")))

    def test_corruption_truncation_and_trailing_bytes(self):
        archive = self.roundtrip(fixture(20), stem="valid", block_size=1024)
        data = archive.read_bytes()
        blocks, footer = frames(data)
        positions = [0, 8, 28, 32, 44, 64, 72, len(data) // 2, footer, len(data) - 1]
        damaged = []
        for pos in positions:
            b = bytearray(data); b[pos] ^= 0x80; damaged.append(bytes(b))
        # In particular, truncation exactly between blocks must not be mistaken
        # for an archive ending successfully.
        cuts = [0, 8, 31, 32, 33, 68, len(data) // 2, footer, len(data) - 1]
        cuts.extend(start for start, _, _ in blocks[1:])
        damaged.extend(data[:n] for n in cuts)
        damaged.append(data + b"trailing")
        for i, content in enumerate(damaged):
            bad, output = self.root / f"corrupt-{i}.mzq", self.root / f"corrupt-{i}.fq"
            bad.write_bytes(content)
            run("test", bad, ok=False)
            run("decompress", bad, output, ok=False)
            self.assertFalse(output.exists())
        self.assertFalse(list(self.root.glob("*.tmp-*")))

    def test_never_overwrites(self):
        archive = self.roundtrip(fixture(4), stem="keep")
        existing = self.root / "existing"
        existing.write_bytes(b"keep me")
        source = self.root / "source.fq"
        source.write_bytes(fixture(2))
        run("compress", source, existing, ok=False)
        run("decompress", archive, existing, ok=False)
        run("compress", source, source, ok=False)
        self.assertEqual(existing.read_bytes(), b"keep me")
        self.assertEqual(source.read_bytes(), fixture(2))

    def test_options(self):
        self.assertIn(b"MZPAQ 2.0.0", run("--help").stdout)
        self.assertIn(b"mzpaq 2.0.0 (archive v1)", run("--version").stdout)
        source = self.root / "source.fq"; source.write_bytes(fixture(1))
        for args in (("--level", "0"), ("--level", "4"), ("--block-size", "-1"),
                     ("--block-size", "67108865"), ("--quality", "bad"), ("--unknown", "x"), ("--level",)):
            run("compress", source, self.root / "bad.mzq", *args, ok=False)
            self.assertFalse((self.root / "bad.mzq").exists())
        for command in (("compress", source, self.root / "bad.mzq"),
                        ("decompress", "missing.mzq", self.root / "bad.fq"),
                        ("test", "missing.mzq")):
            self.assertIn(b"threads must be positive", run(*command, "--threads", 0, ok=False).stderr)
            self.assertIn(b"thread count exceeds supported range",
                          run(*command, "--threads", 1 << 63, ok=False).stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
