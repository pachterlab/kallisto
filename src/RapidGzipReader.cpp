#include "RapidGzipReader.h"

#include <cstdio>
#include <stdexcept>

#ifdef USE_RAPIDGZIP
#include <filereader/Standard.hpp>
#include <rapidgzip/ParallelGzipReader.hpp>
#else
#include <zlib.h>
#endif

#ifdef USE_RAPIDGZIP

namespace {
// rapidgzip only accepts compressed input; plain FASTQ is read directly.
bool is_gzip_file(const std::string& path) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return true;  // let rapidgzip report the open error
    unsigned char magic[2] = {0, 0};
    size_t n = fread(magic, 1, 2, f);
    fclose(f);
    return n == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
}
}  // namespace

struct RapidGzipReader::Impl {
    std::unique_ptr<rapidgzip::ParallelGzipReader<>> reader;
    FILE* plain = nullptr;
    bool plain_eof = false;

    Impl(const std::string& path, size_t num_threads, uint64_t chunk_size)
    {
        if (is_gzip_file(path)) {
            reader = std::make_unique<rapidgzip::ParallelGzipReader<>>(
                std::make_unique<rapidgzip::StandardFileReader>(path),
                num_threads,
                chunk_size);
            reader->setCRC32Enabled(false);
        } else {
            plain = fopen(path.c_str(), "rb");
            if (!plain) {
                throw std::runtime_error("Cannot open file: " + path);
            }
        }
    }

    ~Impl()
    {
        if (plain) fclose(plain);
    }
};

RapidGzipReader::RapidGzipReader(const std::string& path,
                                 size_t num_threads,
                                 uint64_t chunk_size)
    : impl_(std::make_unique<Impl>(path, num_threads, chunk_size))
{
}

RapidGzipReader::~RapidGzipReader() = default;

ssize_t RapidGzipReader::read(char* buf, size_t size)
{
    if (impl_->plain) {
        size_t n = fread(buf, 1, size, impl_->plain);
        if (n < size) {
            if (ferror(impl_->plain)) {
                fprintf(stderr, "Error reading FASTQ file\n");
                return -1;
            }
            impl_->plain_eof = true;
        }
        return static_cast<ssize_t>(n);
    }
    try {
        const size_t n = impl_->reader->read(buf, size);
        return static_cast<ssize_t>(n);
    } catch (const std::exception& e) {
        fprintf(stderr, "RapidGzipReader error: %s\n", e.what());
        return -1;
    }
}

bool RapidGzipReader::eof() const
{
    if (impl_->plain) return impl_->plain_eof;
    return impl_->reader->eof();
}

#else

struct RapidGzipReader::Impl {
    gzFile file;

    explicit Impl(const std::string& path)
        : file(gzopen(path.c_str(), "rb"))
    {
        if (!file) {
            throw std::runtime_error("Cannot open gzip file: " + path);
        }
        gzbuffer(file, 256 * 1024);
    }

    ~Impl()
    {
        if (file) {
            gzclose(file);
        }
    }
};

RapidGzipReader::RapidGzipReader(const std::string& path,
                                 size_t /*num_threads*/,
                                 uint64_t /*chunk_size*/)
    : impl_(std::make_unique<Impl>(path))
{
}

RapidGzipReader::~RapidGzipReader() = default;

ssize_t RapidGzipReader::read(char* buf, size_t size)
{
    const int n = gzread(impl_->file, buf, static_cast<unsigned>(size));
    if (n < 0) {
        int err = 0;
        const char* msg = gzerror(impl_->file, &err);
        fprintf(stderr, "Gzip error: %s\n", msg);
        return -1;
    }
    return n;
}

bool RapidGzipReader::eof() const
{
    return gzeof(impl_->file) != 0;
}

#endif
