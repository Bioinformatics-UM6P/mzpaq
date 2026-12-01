# Validation

The integration suite requires Python 3 and a built MZPAQ executable. Run it
from the project directory.

```sh
python tests/integration.py build/mzpaq.exe
```

Replace `build/mzpaq.exe` with the path to your executable if needed. The suite
checks byte-for-byte FASTQ restoration, both quality codecs, all three DNA
compression levels, invalid input, damaged archives, and output protection.

The local validation tool runs on Windows with Python 3, gzip, and XZ. Supply a
FASTQ path with `--input`.

```powershell
python validation/benchmark.py --input reads.fastq --sample-mib 16
```

Pass `--input` more than once to check multiple files. The runner accepts FASTQ
and gzip-compressed FASTQ sources and reads them without modifying them. It
takes a sample of complete records from each source, runs compression and
decompression, and checks the restored data against the sample's SHA-256 hash.

Use `--help` for executable path options and other settings. The runner saves
its reports, logs, samples, and archives locally under `validation/runs/`.
