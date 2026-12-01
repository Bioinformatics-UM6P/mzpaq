# Build MZPAQ on Linux without sudo

Use Conda to install the build and validation tools under your home directory.
These instructions also work inside an existing WSL Linux distribution.

## Set up Conda

If your system already provides Conda, use it. On a cluster, load the Conda
module provided by your site. If you need your own Conda installation, follow
the [Miniforge Linux instructions](https://github.com/conda-forge/miniforge#unix-like-platforms-macos-linux--wsl).
For a batch installation under your home directory, run the following in Bash.

```sh
curl -fL -o Miniforge3.sh \
  "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
. "$HOME/miniforge3/etc/profile.d/conda.sh"
```

Create and activate an environment for MZPAQ.

```sh
conda create --prefix "$HOME/.conda/envs/mzpaq" --override-channels -c conda-forge \
  cxx-compiler cmake ninja liblzma-devel "python>=3.9" gzip xz-tools
conda activate "$HOME/.conda/envs/mzpaq"
```

## Build, test, and install

Run these commands from the MZPAQ source directory with the environment active.
The `build-conda` directory keeps this build separate from a system build.

```sh
cmake -S . -B build-conda -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
  -DCMAKE_INSTALL_RPATH="$CONDA_PREFIX/lib" \
  -DPython3_EXECUTABLE="$CONDA_PREFIX/bin/python"
cmake --build build-conda --parallel
(cd build-conda && ctest --output-on-failure)
cmake --install build-conda --prefix "$CONDA_PREFIX"
mzpaq --version
```

The install places `mzpaq` in the environment's `bin` directory. Activate the
same environment in later terminal sessions and batch jobs. If you installed
Miniforge in batch mode, load `conda.sh` as shown above before activating it.

## Check a FASTQ round trip

Run this example from the source directory with fresh output paths.

```sh
mzpaq compress examples/tiny.fastq example.mzq
mzpaq test example.mzq
mzpaq decompress example.mzq restored.fastq
cmp examples/tiny.fastq restored.fastq
```

To use the [validation runner](validation/README.md) on your own data, replace
`reads.fastq` with the path to your FASTQ file.

```sh
python validation/benchmark.py --exe "$CONDA_PREFIX/bin/mzpaq" \
  --input reads.fastq --sample-mib 16
```
