#include "GPUIndex.cuh"
#include "GPUPipeline.cuh"
#include "GPUKernels.cuh"
// #include "Kmer.hpp"
#include <thrust/device_vector.h>
#include <thrust/copy.h>
#include <thrust/distance.h>
#include <unordered_set>
#include <algorithm>
#include <iostream>
#include <cuda_runtime.h>
#include <chrono>
#include <type_traits>
#include <thrust/remove.h>
#include <thrust/transform.h>
#include <thrust/iterator/zip_iterator.h>

// -----------------------------------------------------------------------------
// Contig blocks: every maximal run of k-mers on a contig that shares one EC.
// Both index types are reduced to this representation, and the k-mer -> EC
// map is then built on the GPU from the block sequences (so index k-mers and
// read k-mers always go through the same encoding code).
// -----------------------------------------------------------------------------

static void add_block(ContigBlocks& cb, uint64_t seq_start, uint32_t num_kmers, int ec_id) {
  if (num_kmers == 0) return;
  cb.block_seq_offsets.push_back(seq_start);
  cb.block_num_kmers.push_back(num_kmers);
  cb.block_ec_ids.push_back(ec_id);
  cb.total_kmers += num_kmers;
}

ContigBlocks extract_contig_blocks(const KmerIndex& index) {
  ContigBlocks cb;
  cb.k = index.k;
  std::vector<SparseVector<uint32_t>> vals;
  for (const const_UnitigMap<Node>& contig : index.dbg) {
    auto n = contig.getData();
    std::string seq = contig.referenceUnitigToString();
    uint64_t contig_start = cb.flat_seq.size();
    cb.flat_seq.insert(cb.flat_seq.end(), seq.begin(), seq.end());

    n->ec.get_vals(vals);
    int j = 0;
    size_t contigpos = 0;
    while (contigpos < contig.len) {
      auto mc = n->ec.get_block_at(contigpos);
      const Roaring& trs = vals[j].getIndices();
      auto ec = index.ecmapinv.find(trs);
      if (ec != index.ecmapinv.end()) {
        add_block(cb, contig_start + mc.first,
                  static_cast<uint32_t>(mc.second - mc.first), ec->second);
      }
      contigpos = mc.second;
      ++j;
    }
  }
  return cb;
}

ContigBlocks extract_contig_blocks(const GPUIndex& index) {
  ContigBlocks cb;
  cb.k = index.k;
  for (size_t c = 0; c < index.num_contigs; ++c) {
    const std::string& seq = index.contig_sequences[c];
    uint64_t contig_start = cb.flat_seq.size();
    cb.flat_seq.insert(cb.flat_seq.end(), seq.begin(), seq.end());
    for (const auto& blk : index.contig_ec_blocks[c]) {
      add_block(cb, contig_start + blk.start, blk.end - blk.start, blk.ec_id);
    }
  }
  return cb;
}

// Upload the blocks and run the contig k-mer kernel for KmerT.
// Returns (kmers, ecs) on the device; invalid k-mers carry ec == -1.
template <typename KmerT>
static void contig_blocks_to_device_kmers(const ContigBlocks& cb,
                                          thrust::device_vector<KmerT>& d_out_kmers,
                                          thrust::device_vector<int>& d_out_ecs) {
  uint64_t num_blocks = cb.block_seq_offsets.size();
  d_out_kmers.resize(cb.total_kmers);
  d_out_ecs.resize(cb.total_kmers);
  if (num_blocks == 0) return;

  thrust::device_vector<char> d_seq(cb.flat_seq.begin(), cb.flat_seq.end());
  thrust::device_vector<uint64_t> d_block_seq_offsets(cb.block_seq_offsets.begin(),
                                                      cb.block_seq_offsets.end());
  thrust::device_vector<uint32_t> d_block_num_kmers(cb.block_num_kmers.begin(),
                                                    cb.block_num_kmers.end());
  thrust::device_vector<int> d_block_ec_ids(cb.block_ec_ids.begin(), cb.block_ec_ids.end());

  std::vector<uint64_t> block_output_offsets(num_blocks + 1);
  uint64_t off = 0;
  for (size_t i = 0; i < num_blocks; ++i) {
    block_output_offsets[i] = off;
    off += cb.block_num_kmers[i];
  }
  block_output_offsets[num_blocks] = off;
  thrust::device_vector<uint64_t> d_block_output_offsets(block_output_offsets.begin(),
                                                         block_output_offsets.end());

  unsigned grid = static_cast<unsigned>((num_blocks + 255) / 256);
  if constexpr (std::is_same<KmerT, uint64_t>::value) {
    Kmer empty;
    empty.set_deleted();
    contig_kmer_kernel<<<grid, 256>>>(
        thrust::raw_pointer_cast(d_seq.data()),
        thrust::raw_pointer_cast(d_block_seq_offsets.data()),
        thrust::raw_pointer_cast(d_block_num_kmers.data()),
        thrust::raw_pointer_cast(d_block_ec_ids.data()),
        thrust::raw_pointer_cast(d_block_output_offsets.data()),
        thrust::raw_pointer_cast(d_out_kmers.data()),
        thrust::raw_pointer_cast(d_out_ecs.data()),
        to_ullong(empty), -1, static_cast<uint32_t>(cb.k), num_blocks);
  } else {
    contig_kmer_kernel128<<<grid, 256>>>(
        thrust::raw_pointer_cast(d_seq.data()),
        thrust::raw_pointer_cast(d_block_seq_offsets.data()),
        thrust::raw_pointer_cast(d_block_num_kmers.data()),
        thrust::raw_pointer_cast(d_block_ec_ids.data()),
        thrust::raw_pointer_cast(d_block_output_offsets.data()),
        thrust::raw_pointer_cast(d_out_kmers.data()),
        thrust::raw_pointer_cast(d_out_ecs.data()),
        static_cast<uint32_t>(cb.k), num_blocks);
  }
  cudaError_t err = cudaStreamSynchronize(0);
  if (err != cudaSuccess) {
    std::cerr << "Error: contig k-mer extraction failed: " << cudaGetErrorString(err) << std::endl;
    exit(1);
  }
}

cuco::static_map<uint64_t, int> build_kmer_map64(const ContigBlocks& cb) {
  auto setup_start = std::chrono::high_resolution_clock::now();

  Kmer empty;
  empty.set_deleted();
  uint64_t empty_kmer = to_ullong(empty);

  thrust::device_vector<uint64_t> d_out_kmers;
  thrust::device_vector<int> d_out_ecs;
  contig_blocks_to_device_kmers<uint64_t>(cb, d_out_kmers, d_out_ecs);

  thrust::device_vector<cuco::pair<uint64_t, int>> device_pairs(cb.total_kmers);
  auto zip_in = thrust::make_zip_iterator(
      thrust::make_tuple(d_out_kmers.begin(), d_out_ecs.begin()));
  thrust::transform(
      zip_in, zip_in + cb.total_kmers,
      device_pairs.begin(),
      [] __device__ (thrust::tuple<uint64_t, int> t) {
        return cuco::pair<uint64_t, int>{thrust::get<0>(t), thrust::get<1>(t)};
      });

  auto remove_end = thrust::remove_if(
      device_pairs.begin(),
      device_pairs.end(),
      [=] __device__ (cuco::pair<uint64_t, int> p) {
        return p.second == -1 || p.first == empty_kmer;
      });
  size_t valid_count = thrust::distance(device_pairs.begin(), remove_end);
  device_pairs.resize(valid_count);

  size_t capacity = std::max<size_t>(device_pairs.size() * 2, 128);
  auto cuco_map = cuco::static_map<uint64_t, int>{
    capacity,
    cuco::empty_key{empty_kmer},
    cuco::empty_value{-1}
  };
  cuco_map.insert(device_pairs.begin(), device_pairs.end());
  cudaStreamSynchronize(0);

  auto setup_end = std::chrono::high_resolution_clock::now();
  auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
  g_benchmark_stats.setup_kmer_to_ec_map_ms += setup_duration.count() / 1000.0;

  return cuco_map;
}

GPUKmerMap128 build_kmer_map128(const ContigBlocks& cb) {
  auto setup_start = std::chrono::high_resolution_clock::now();

  thrust::device_vector<Kmer128> d_out_kmers;
  thrust::device_vector<int> d_out_ecs;
  contig_blocks_to_device_kmers<Kmer128>(cb, d_out_kmers, d_out_ecs);

  // Drop invalid k-mers (contig sequences should be pure ACGT, but be safe).
  auto zip_begin = thrust::make_zip_iterator(
      thrust::make_tuple(d_out_kmers.begin(), d_out_ecs.begin()));
  auto zip_end = thrust::remove_if(
      zip_begin, zip_begin + cb.total_kmers,
      [] __device__ (thrust::tuple<Kmer128, int> t) {
        return thrust::get<1>(t) == -1 || kmer128_is_empty(thrust::get<0>(t));
      });
  size_t valid_count = thrust::distance(zip_begin, zip_end);

  GPUKmerMap128 map;
  map.build(thrust::raw_pointer_cast(d_out_kmers.data()),
            thrust::raw_pointer_cast(d_out_ecs.data()), valid_count);

  auto setup_end = std::chrono::high_resolution_clock::now();
  auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
  g_benchmark_stats.setup_kmer_to_ec_map_ms += setup_duration.count() / 1000.0;
  return map;
}

cuco::static_map<uint64_t, int> build_kmer_to_ec_map(const KmerIndex& index) {
  return build_kmer_map64(extract_contig_blocks(index));
}

uint64_t hash_sorted_vector_well_defined_cpu(const Roaring& r) {
  uint64_t hash = 0xcbf29ce484222325ULL;  // FNV-1a offset basis
  for (uint32_t x : r) {
    hash ^= static_cast<uint64_t>(x);
    hash *= 0x100000001b3ULL;  // FNV-1a prime
  }
  // Avoid sentinel value collision
  if (hash == UINT64_MAX) {
    hash = UINT64_MAX - 2;
  }
  return hash;
}

GPUECMap::GPUECMap(const KmerIndex& index) {
  auto setup_start = std::chrono::high_resolution_clock::now();
  
  // Reconstruct forward map (EC id -> transcript list) from ecmapinv
  // ecmapinv maps Roaring bitmap of transcript IDs -> EC id
  int32_t max_ec = -1;
  for (const auto& entry : index.ecmapinv) {
    if (entry.second > max_ec) {
      max_ec = entry.second;
    }
  }
  
  size_t num_ec = (max_ec >= 0) ? static_cast<size_t>(max_ec + 1) : 0;
  
  // Build temporary map: ec_id -> pointer to Roaring transcript set
  std::vector<const Roaring*> ec_to_transcripts(num_ec, nullptr);
  for (const auto& entry : index.ecmapinv) {
    ec_to_transcripts[entry.second] = &entry.first;
  }
  
  // Flatten into offsets + transcripts arrays (same layout as old ecmap)
  std::vector<int> h_transcripts;
  std::vector<uint64_t> h_offsets(num_ec + 1, 0);
  
  uint64_t offset = 0;
  for (size_t ec = 0; ec < num_ec; ++ec) {
    h_offsets[ec] = offset;
    if (ec_to_transcripts[ec] != nullptr) {
      for (uint32_t tr : *ec_to_transcripts[ec]) {
        h_transcripts.push_back(static_cast<int>(tr));
      }
      offset += ec_to_transcripts[ec]->cardinality();
    }
  }
  h_offsets[num_ec] = offset;
  num_ecs = num_ec;
  
  transcripts.assign(h_transcripts.begin(), h_transcripts.end());
  offsets.assign(h_offsets.begin(), h_offsets.end());
  cudaStreamSynchronize(0);
  
  auto setup_end = std::chrono::high_resolution_clock::now();
  auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
  g_benchmark_stats.setup_gpu_ecmap_ms += setup_duration.count() / 1000.0;
}

GPUECMapInv::GPUECMapInv(const KmerIndex& index)
  : hash_map(std::max<size_t>(index.ecmapinv.size() * 2, 128),
             cuco::empty_key<uint64_t>{UINT64_MAX},
             cuco::empty_value<int>{-1}),
    num_ecs(0) {
  auto setup_start = std::chrono::high_resolution_clock::now();

  std::vector<cuco::pair<uint64_t, int>> host_pairs;
  host_pairs.reserve(index.ecmapinv.size());

  uint64_t duplicate_hashes = 0;
  std::unordered_set<uint64_t> seen_hashes;

  for (const auto& entry : index.ecmapinv) {
    uint64_t hash = hash_sorted_vector_well_defined_cpu(entry.first);
    if (!seen_hashes.insert(hash).second) {
      duplicate_hashes++;
    }
    host_pairs.push_back({hash, entry.second});
  }
  num_ecs = index.ecmapinv.size();

  if (duplicate_hashes > 0) {
    std::cerr << "  WARNING: " << duplicate_hashes << " hash collisions detected in index!" << std::endl;
    std::cerr << "  NOTE: Verification against GPUECMap will handle collisions correctly." << std::endl;
  }

  thrust::device_vector<cuco::pair<uint64_t, int>> device_pairs(host_pairs.begin(), host_pairs.end());
  hash_map.insert(device_pairs.begin(), device_pairs.end());
  cudaStreamSynchronize(0);

  auto setup_end = std::chrono::high_resolution_clock::now();
  auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
  g_benchmark_stats.setup_gpu_ecmapinv_ms += setup_duration.count() / 1000.0;
}

cuco::static_map<uint64_t, int> build_kmer_to_ec_map_from_contigs(const GPUIndex& index) {
  return build_kmer_map64(extract_contig_blocks(index));
}

GPUECMap::GPUECMap(const GPUIndex& index) {
  auto setup_start = std::chrono::high_resolution_clock::now();

  int32_t max_ec = -1;
  for (const auto& entry : index.ecmapinv) {
    if (entry.second > max_ec) max_ec = entry.second;
  }
  size_t num_ec = (max_ec >= 0) ? static_cast<size_t>(max_ec + 1) : 0;

  std::vector<const Roaring*> ec_to_transcripts(num_ec, nullptr);
  for (const auto& entry : index.ecmapinv) {
    ec_to_transcripts[entry.second] = &entry.first;
  }

  std::vector<int> h_transcripts;
  std::vector<uint64_t> h_offsets(num_ec + 1, 0);
  uint64_t offset = 0;
  for (size_t ec = 0; ec < num_ec; ++ec) {
    h_offsets[ec] = offset;
    if (ec_to_transcripts[ec] != nullptr) {
      for (uint32_t tr : *ec_to_transcripts[ec]) {
        h_transcripts.push_back(static_cast<int>(tr));
      }
      offset += ec_to_transcripts[ec]->cardinality();
    }
  }
  h_offsets[num_ec] = offset;
  num_ecs = num_ec;

  transcripts.assign(h_transcripts.begin(), h_transcripts.end());
  offsets.assign(h_offsets.begin(), h_offsets.end());
  cudaStreamSynchronize(0);

  auto setup_end = std::chrono::high_resolution_clock::now();
  auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
  g_benchmark_stats.setup_gpu_ecmap_ms += setup_duration.count() / 1000.0;
}

GPUECMapInv::GPUECMapInv(const GPUIndex& index)
  : hash_map(std::max<size_t>(index.ecmapinv.size() * 2, 128),
             cuco::empty_key<uint64_t>{UINT64_MAX},
             cuco::empty_value<int>{-1}),
    num_ecs(0) {
  auto setup_start = std::chrono::high_resolution_clock::now();

  std::vector<cuco::pair<uint64_t, int>> host_pairs;
  host_pairs.reserve(index.ecmapinv.size());

  for (const auto& entry : index.ecmapinv) {
    uint64_t hash = hash_sorted_vector_well_defined_cpu(entry.first);
    host_pairs.push_back({hash, entry.second});
  }
  num_ecs = index.ecmapinv.size();

  thrust::device_vector<cuco::pair<uint64_t, int>> device_pairs(host_pairs.begin(), host_pairs.end());
  hash_map.insert(device_pairs.begin(), device_pairs.end());
  cudaStreamSynchronize(0);

  auto setup_end = std::chrono::high_resolution_clock::now();
  auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
  g_benchmark_stats.setup_gpu_ecmapinv_ms += setup_duration.count() / 1000.0;
}

void GPUECMapInv::insert_new_ecs(const thrust::device_vector<cuco::pair<uint64_t, int>>& pairs) {
  if (pairs.empty()) return;
  hash_map.insert(pairs.begin(), pairs.end());
  num_ecs += pairs.size();
}

void GPUECMap::append_ecs(const std::vector<int>& new_transcripts,
                          const std::vector<uint64_t>& new_offsets,
                          int num_new_ecs) {
  if (num_new_ecs == 0) return;

  size_t old_tx_size = transcripts.size();
  size_t old_num_ecs = num_ecs;

  // Append transcript data
  size_t new_tx_size = old_tx_size + new_transcripts.size();
  transcripts.resize(new_tx_size);
  thrust::copy(new_transcripts.begin(), new_transcripts.end(),
               transcripts.begin() + old_tx_size);

  // Append offsets: new_offsets are relative, shift by old_tx_size
  // new_offsets has num_new_ecs + 1 entries (like a standard offset array)
  size_t new_num_ecs = old_num_ecs + num_new_ecs;
  offsets.resize(new_num_ecs + 1);
  std::vector<uint64_t> shifted_offsets(num_new_ecs + 1);
  for (int i = 0; i <= num_new_ecs; ++i) {
    shifted_offsets[i] = new_offsets[i] + old_tx_size;
  }
  thrust::copy(shifted_offsets.begin(), shifted_offsets.end(),
               offsets.begin() + old_num_ecs);

  num_ecs = new_num_ecs;
  cudaStreamSynchronize(0);
}