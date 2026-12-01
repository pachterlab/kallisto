#ifndef GPU_KMER128_CUH
#define GPU_KMER128_CUH

// 128-bit k-mer support for the GPU pipeline (31 < k <= 63).
//
// A k-mer is packed 2 bits per base, base 0 in the most significant bits of
// `hi`: bases 0..31 live in `hi` (base i at bits 2*(31-i)), bases 32..63 live
// in `lo` (base i at bits 2*(63-i)).  Unused low bits are always zero, so for
// any odd k <= 63 the low 2 bits of `lo` are zero for every valid k-mer.  That
// makes an all-ones `lo` impossible for a real k-mer, which is what the hash
// table below uses as its empty-slot marker.
//
// Both the index k-mers (from contig sequences) and the read k-mers are
// produced on the GPU with the same encoding, so the layout only needs to be
// self-consistent; it does not have to match bifrost's in-memory Kmer.

#include <cstdint>
#include <cstddef>
#include <algorithm>
#include <iostream>
#include <cuda_runtime.h>
#include <thrust/device_vector.h>

struct Kmer128 {
  uint64_t hi;
  uint64_t lo;
};

static_assert(sizeof(Kmer128) == 16, "Kmer128 must be 16 bytes");

constexpr uint64_t KMER128_EMPTY_WORD = 0xFFFFFFFFFFFFFFFFULL;

__host__ __device__ __forceinline__ Kmer128 kmer128_empty() {
  return Kmer128{KMER128_EMPTY_WORD, KMER128_EMPTY_WORD};
}

__host__ __device__ __forceinline__ bool kmer128_is_empty(const Kmer128& km) {
  return km.lo == KMER128_EMPTY_WORD;
}

__host__ __device__ __forceinline__ bool kmer128_less(const Kmer128& a, const Kmer128& b) {
  return (a.hi < b.hi) || (a.hi == b.hi && a.lo < b.lo);
}

__host__ __device__ __forceinline__ uint64_t kmer128_fmix64(uint64_t h) {
  h ^= h >> 33;
  h *= 0xff51afd7ed558ccdULL;
  h ^= h >> 33;
  h *= 0xc4ceb9fe1a85ec53ULL;
  h ^= h >> 33;
  return h;
}

__host__ __device__ __forceinline__ uint64_t kmer128_hash(const Kmer128& km) {
  return kmer128_fmix64(km.lo ^ kmer128_fmix64(km.hi + 0x9e3779b97f4a7c15ULL));
}

// Rolling 128-bit k-mer state helpers (device only).
// Shift left by 2 bits (towards base 0) across the two words.
__device__ __forceinline__ void kmer128_shl2(uint64_t& hi, uint64_t& lo) {
  hi = (hi << 2) | (lo >> 62);
  lo = lo << 2;
}

// Shift right by 2 bits (away from base 0) across the two words.
__device__ __forceinline__ void kmer128_shr2(uint64_t& hi, uint64_t& lo) {
  lo = (lo >> 2) | (hi << 62);
  hi = hi >> 2;
}

// OR a 2-bit code into base position `pos` (0-based from the start of the k-mer).
__device__ __forceinline__ void kmer128_set_base(uint64_t& hi, uint64_t& lo,
                                                 uint32_t pos, uint64_t code) {
  if (pos < 32) {
    hi |= code << (2 * (31 - pos));
  } else {
    lo |= code << (2 * (63 - pos));
  }
}

// Clear all bits belonging to base positions >= k.
__device__ __forceinline__ void kmer128_mask(uint64_t& hi, uint64_t& lo, uint32_t k) {
  if (k <= 32) {
    // Not used for k <= 31 (64-bit path), but keep it well defined.
    hi &= (k == 32) ? ~0ULL : ~((1ULL << (2 * (32 - k))) - 1);
    lo = 0;
  } else {
    uint32_t low_bits = 2 * (64 - k);  // >= 2 for k <= 63
    lo &= ~((1ULL << low_bits) - 1);
  }
}

// Open-addressing (linear probing) hash table from Kmer128 -> int, built once
// from a set of unique keys and then queried read-only.  cuco::static_map only
// supports keys up to 8 bytes, hence this small dedicated table.
//
// Insertion claims a slot by CAS-ing the `lo` word from the empty marker; the
// `hi` word and value are written by the claiming thread afterwards.  Because
// the input keys are unique (each canonical k-mer of a compacted de Bruijn
// graph occurs once) inserters never need to compare against partially written
// slots, and lookups only run after the build kernel has completed.
class GPUKmerMap128 {
 public:
  GPUKmerMap128() : capacity_(0) {}

  // Build from device arrays of unique keys and their values.
  void build(const Kmer128* d_keys, const int* d_vals, size_t n);

  // Same calling convention as cuco::static_map::find: for each key in
  // [first, last) write the stored value (or -1 if absent) to out.
  template <typename InIt, typename OutIt>
  void find(InIt first, InIt last, OutIt out) const;

  size_t capacity() const { return capacity_; }

 private:
  size_t capacity_;
  thrust::device_vector<uint64_t> slot_lo_;
  thrust::device_vector<uint64_t> slot_hi_;
  thrust::device_vector<int> slot_val_;
};

__device__ __forceinline__ size_t kmer128_home_slot(uint64_t h, size_t capacity) {
  // Map a 64-bit hash uniformly onto [0, capacity) without a modulo.
  return static_cast<size_t>(__umul64hi(h, static_cast<uint64_t>(capacity)));
}

inline __global__ void kmer128_map_insert_kernel(const Kmer128* __restrict__ keys,
                                                 const int* __restrict__ vals,
                                                 size_t n,
                                                 uint64_t* __restrict__ slot_lo,
                                                 uint64_t* __restrict__ slot_hi,
                                                 int* __restrict__ slot_val,
                                                 size_t capacity) {
  size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  size_t stride = static_cast<size_t>(gridDim.x) * blockDim.x;
  for (; i < n; i += stride) {
    Kmer128 key = keys[i];
    if (kmer128_is_empty(key)) continue;
    size_t slot = kmer128_home_slot(kmer128_hash(key), capacity);
    while (true) {
      unsigned long long prev = atomicCAS(
          reinterpret_cast<unsigned long long*>(slot_lo + slot),
          static_cast<unsigned long long>(KMER128_EMPTY_WORD),
          static_cast<unsigned long long>(key.lo));
      if (prev == KMER128_EMPTY_WORD) {
        slot_hi[slot] = key.hi;
        slot_val[slot] = vals[i];
        break;
      }
      slot = (slot + 1 == capacity) ? 0 : slot + 1;
    }
  }
}

template <typename InPtr, typename OutPtr>
__global__ void kmer128_map_find_kernel(InPtr keys, size_t n, OutPtr out,
                                        const uint64_t* __restrict__ slot_lo,
                                        const uint64_t* __restrict__ slot_hi,
                                        const int* __restrict__ slot_val,
                                        size_t capacity) {
  size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  size_t stride = static_cast<size_t>(gridDim.x) * blockDim.x;
  for (; i < n; i += stride) {
    Kmer128 key = keys[i];
    int result = -1;
    if (!kmer128_is_empty(key)) {
      size_t slot = kmer128_home_slot(kmer128_hash(key), capacity);
      while (true) {
        uint64_t lo = slot_lo[slot];
        if (lo == KMER128_EMPTY_WORD) break;
        if (lo == key.lo && slot_hi[slot] == key.hi) {
          result = slot_val[slot];
          break;
        }
        slot = (slot + 1 == capacity) ? 0 : slot + 1;
      }
    }
    out[i] = result;
  }
}

inline void GPUKmerMap128::build(const Kmer128* d_keys, const int* d_vals, size_t n) {
  // Load factor <= 0.5 keeps expected probe lengths short.
  capacity_ = (n < 64) ? 128 : 2 * n;
  slot_lo_.assign(capacity_, KMER128_EMPTY_WORD);
  slot_hi_.assign(capacity_, 0);
  slot_val_.assign(capacity_, -1);
  if (n == 0) return;
  int threads = 256;
  int blocks = static_cast<int>(std::min<size_t>((n + threads - 1) / threads, 65535 * 8));
  kmer128_map_insert_kernel<<<blocks, threads>>>(
      d_keys, d_vals, n, slot_lo_.data().get(), slot_hi_.data().get(),
      slot_val_.data().get(), capacity_);
  cudaError_t err = cudaStreamSynchronize(0);
  if (err != cudaSuccess) {
    std::cerr << "Error: building 128-bit k-mer map failed: " << cudaGetErrorString(err)
              << std::endl;
    exit(1);
  }
}

template <typename InIt, typename OutIt>
void GPUKmerMap128::find(InIt first, InIt last, OutIt out) const {
  size_t n = static_cast<size_t>(last - first);
  if (n == 0) return;
  int threads = 256;
  int blocks = static_cast<int>(std::min<size_t>((n + threads - 1) / threads, 65535 * 8));
  kmer128_map_find_kernel<<<blocks, threads>>>(
      thrust::raw_pointer_cast(&*first), n, thrust::raw_pointer_cast(&*out),
      slot_lo_.data().get(), slot_hi_.data().get(), slot_val_.data().get(), capacity_);
}

#endif  // GPU_KMER128_CUH
