# gpukallisto

`gpukallisto` runs `kallisto bus` and `kallisto quant` pseudoalignment on an
NVIDIA GPU. Everything it does not implement is passed to the CPU `kallisto`
binary, so it can be used anywhere a kallisto binary is expected, e.g.
`kb count --kallisto /path/to/gpukallisto`.

## Building

Requirements: CUDA toolkit (nvcc), nvcomp, CMake >= 3.23, zlib.

```bash
mkdir build && cd build
cmake ..                      # k <= 31
make
# -> build/src/kallisto and build/src/gpukallisto
```

For k-mer lengths 33-63, make a second build directory with a 64-bit k-mer
build, exactly as for CPU kallisto (an index can only be read by a binary
built with the same `MAX_KMER_SIZE`):

```bash
mkdir build64 && cd build64
cmake .. -DMAX_KMER_SIZE=64   # k <= 63
make
```

Both build directories can be configured from the same checkout; each has
its own copy of the bifrost build. Set `-DCMAKE_CUDA_ARCHITECTURES=...` to
limit the GPU architectures compiled (default: 70 75 80 86 89 90).

Indices are made with the CPU binary from the same build (`kallisto index`),
or `kb ref`. `gpukallisto convert-index -i x.idx -o x.gpuidx` writes an
optional GPU index that loads faster.

## What runs on the GPU

`gpukallisto bus`:

| Input | Notes |
| --- | --- |
| Single-cell technologies with 2 files per lane: one barcode and one UMI piece in file 0, cDNA in file 1 (10xv2/v3/v4, DropSeq, ...) | unstranded only (`--unstranded`, or `kb count --strand unstranded`); any number of lanes |
| Bulk (`-x bulk`; kb also runs SmartSeq2 this way) | single- or paired-end (`--paired`); any number of samples; positional files or a `-B` batch file |

Supported options: `-n/--num`, `--union` (as CPU kallisto: a read's transcript set is the union of its
k-mer ECs' transcript sets), `--no-jump` (the GPU always intersects the
ECs of every k-mer), `-t`, `--verbose`. Plain and gzip FASTQ are both read;
BGZF input is decompressed on the GPU.

Output files match CPU kallisto (`output.bus`, `matrix.ec`,
`transcripts.txt`, `run_info.json`, and for bulk `matrix.cells`,
`matrix.sample.barcodes`, `flens.txt`). The one exception is `index.saved`,
which is not written for bulk; pass the original index to
`kallisto quant-tcc` (kb-python already does this).

On the test data used during development, BUS records (and read indices with
`--num`) were identical to CPU `kallisto bus --no-jump` for k = 31, 33, 51
and 63. CPU kallisto's default "jumping" can assign a few reads differently.

## CPU fallback

Every other subcommand (`index`, `inspect`, `quant-tcc`, ...) and every
unsupported configuration (stranded runs, `--genomebam`, `--long`, `--aa`,
`quant --union`, SmartSeq3/other multi-file technologies, `quant -b`/`--pseudobam`, ...)
is executed by CPU kallisto with the original arguments. gpukallisto prints
the reason on stderr. The CPU binary is found via, in order:

1. `$GPUKALLISTO_CPU_KALLISTO`
2. `kallisto` in the same directory as `gpukallisto`
3. `kallisto` on `PATH`

A `.gpuidx` cannot be read by CPU kallisto, so configurations that need the
fallback must be given the `.idx`. Paired-end bulk also needs the `.idx`,
because the fragment length distribution is estimated from the full index.

## Using it from kb-python / varseek

```bash
kb count --kallisto build/src/gpukallisto -i index.idx -g t2g.txt \
    -x 10xv3 --strand unstranded R1.fastq.gz R2.fastq.gz
kb count --kallisto build/src/gpukallisto -i index.idx -g t2g.txt \
    -x bulk --parity paired --tcc A_1.fq.gz A_2.fq.gz B_1.fq.gz B_2.fq.gz
```

For k > 31 point `--kallisto` at the `MAX_KMER_SIZE=64` build. kb only picks
its own 64-bit kallisto automatically when `--kallisto` is not given.

## Known differences from CPU kallisto

- D-list k-mers in an index are ignored on the GPU (`[index] not using the
  D-list k-mers`), so indices built with a D-list can give different results.
- `gpukallisto quant` uses its own GPU EM; estimated counts are close to, but
  not identical to, CPU `kallisto quant`.
