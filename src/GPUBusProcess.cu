#include "GPUBusProcess.cuh"

#include <cuda_runtime.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <thrust/copy.h>
#include <thrust/device_vector.h>
#include <thrust/gather.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/scan.h>
#include <thrust/transform.h>
#include <thrust/transform_scan.h>
#include <memory>
#include <unordered_map>

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <fstream>
#include <iostream>
#include <mutex>
#include <thread>
#include <type_traits>
#include <vector>

#include "BUSData.h"
#include "BUSTools.h"
#include "GPUIndex.cuh"
#include "GPUKernels.cuh"
#include "GPUPipeline.cuh"
#include "GPUReadLoader.cuh"
#include "PlaintextWriter.h"

// Forward decl from GPUProcessReads.cu
void print_benchmark_summary();

// Number of uniquely-mapping read pairs used per sample to estimate the
// fragment length distribution, and number of histogram bins (matches the CPU
// BUS/batch code in ProcessReads.cpp / ProcessReads.h).
static constexpr int FLENS_GOAL = 10000;
static constexpr int FLENS_BINS = 1000;

// 2-bit encoding of a DNA segment matching the CPU stringToBinary in BUSData.cpp.
// Encodes seq[start .. start+span) and writes flag bits in flag_out.
__device__ inline uint64_t encode_segment(const char* seq, int start, int span,
                                          uint32_t& flag_out) {
  flag_out = 0;
  uint64_t r = 0;
  int numN = 0;
  int posN = 0;
  int k = span;
  if (k > 32) k = 32;
  for (int i = 0; i < k; ++i) {
    unsigned char b = static_cast<unsigned char>(seq[start + i]);
    uint64_t x = ((uint64_t)(b & 4)) >> 1;
    if ((b & 3) == 2) {
      if (numN == 0) posN = i;
      ++numN;
    }
    r = (r << 2) | (x + ((x ^ (uint64_t)(b & 2)) >> 1));
  }
  if (numN > 0) {
    if (numN > 3) numN = 3;
    flag_out = (uint32_t)((numN & 3) | ((posN & 31) << 2));
  }
  return r;
}

__global__ void extract_bc_umi_kernel(
    const char* __restrict__ d_reads,
    const uint64_t* __restrict__ d_offsets,
    const uint32_t* __restrict__ d_lengths,
    uint64_t* __restrict__ d_bc,
    uint64_t* __restrict__ d_umi,
    uint32_t* __restrict__ d_flags,
    uint8_t* __restrict__ d_bad,
    int bc_start, int bc_span,
    int umi_start, int umi_span,
    uint32_t num_pairs) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= num_pairs) return;
  uint64_t off = d_offsets[i];
  uint32_t len = d_lengths[i];
  bool bad = false;
  int need_len = (bc_start + bc_span > umi_start + umi_span)
                     ? bc_start + bc_span
                     : umi_start + umi_span;
  if ((int)len < need_len) bad = true;
  uint32_t bc_flag = 0;
  uint32_t umi_flag = 0;
  uint64_t bc_val = 0;
  uint64_t umi_val = 0;
  if (!bad) {
    const char* seq = d_reads + off;
    bc_val = encode_segment(seq, bc_start, bc_span, bc_flag);
    umi_val = encode_segment(seq, umi_start, umi_span, umi_flag);
  }
  d_bc[i] = bc_val;
  d_umi[i] = umi_val;
  d_flags[i] = (bc_flag & 0xff) | ((umi_flag & 0xff) << 8);
  d_bad[i] = bad ? 1 : 0;
}

// Assemble one BUS record per fragment.
//  - single-cell: barcode/UMI/flags come from extract_bc_umi_kernel
//  - bulk: d_bc == nullptr; every record gets const_barcode (the sample's fake
//    barcode) and const_umi (all ones, as in CPU kallisto's bulk mode)
// With --num, flags holds the 0-based read (pair) index within the input,
// overriding the N-position flags exactly as CPU kallisto does.
__global__ void assemble_busdata_kernel(
    const uint64_t* __restrict__ d_bc,
    const uint64_t* __restrict__ d_umi,
    const uint32_t* __restrict__ d_flags,
    const uint8_t* __restrict__ d_bad,
    const int* __restrict__ d_ec,
    uint32_t ec_offset,
    uint32_t num_records,
    uint64_t const_barcode,
    uint64_t const_umi,
    int use_num,
    uint64_t read_base,
    BUSData* __restrict__ d_bus_out) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= num_records) return;
  int ec = d_ec[ec_offset + i];
  bool bad = (d_bad != nullptr) && d_bad[i];
  BUSData* b = d_bus_out + i;
  b->barcode = (d_bc != nullptr) ? d_bc[i] : const_barcode;
  b->UMI = (d_umi != nullptr) ? d_umi[i] : const_umi;
  if (use_num) {
    b->flags = static_cast<uint32_t>(read_base + i);
  } else {
    b->flags = (d_flags != nullptr) ? d_flags[i] : 0;
  }
  b->count = 1;
  b->pad = 0;
  b->ec = (ec < 0 || bad) ? -1 : ec;
}

// Gather a set of reads (given by read ids) from the batch buffer into one
// contiguous buffer so they can be copied to the host in a single transfer.
__global__ void gather_reads_kernel(const char* __restrict__ reads,
                                    const uint64_t* __restrict__ src_offsets,
                                    const uint32_t* __restrict__ lengths,
                                    const uint64_t* __restrict__ dst_offsets,
                                    char* __restrict__ out,
                                    uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const char* src = reads + src_offsets[i];
  char* dst = out + dst_offsets[i];
  for (uint32_t j = 0; j < lengths[i]; ++j) dst[j] = src[j];
}

struct EcNonNegative {
  __device__ bool operator()(const BUSData& b) const { return b.ec >= 0; }
};

// Write matrix.ec from GPU EC map (works for ECs minted on the GPU too).
static void write_ec_list_from_gpu_ecmap(const std::string& filename,
                                          const GPUECMap& gpu_ecmap) {
  std::vector<int> h_tx(gpu_ecmap.transcripts.size());
  thrust::copy(gpu_ecmap.transcripts.begin(), gpu_ecmap.transcripts.end(),
               h_tx.begin());
  std::vector<uint64_t> h_off(gpu_ecmap.offsets.size());
  thrust::copy(gpu_ecmap.offsets.begin(), gpu_ecmap.offsets.end(),
               h_off.begin());
  std::ofstream f(filename);
  for (size_t ec = 0; ec < gpu_ecmap.num_ecs; ++ec) {
    f << ec << "\t";
    uint64_t s = h_off[ec];
    uint64_t e = h_off[ec + 1];
    bool first = true;
    for (uint64_t i = s; i < e; ++i) {
      if (!first) f << ",";
      first = false;
      f << h_tx[i];
    }
    f << "\n";
  }
}

static void write_transcripts_file(const std::string& filename,
                                   const std::vector<std::string>& names,
                                   size_t count) {
  std::ofstream f(filename);
  for (size_t i = 0; i < count; ++i) {
    f << names[i] << "\n";
  }
}

static std::string make_call_string(int argc, char** argv) {
  std::string s;
  for (int i = 0; i < argc; ++i) {
    if (i > 0) s += " ";
    s += argv[i];
  }
  return s;
}

static size_t index_num_transcripts(const KmerIndex& index) { return index.num_trans; }
static size_t index_num_transcripts(const GPUIndex& index) { return index.num_transcripts; }
static int index_version_int(const KmerIndex& index) { return index.INDEX_VERSION; }
static int index_version_int(const GPUIndex&) { return GPU_INDEX_FORMAT_VERSION; }

// Fragment-length estimation needs the de Bruijn graph (KmerIndex::mapPair).
// A .gpuidx carries no graph, so paired-end bulk with a .gpuidx is rejected
// up front in gpumain.cu; this overload is never reached for GPUIndex.
static int map_pair_on_host(const KmerIndex& index, const std::string& s1,
                            const std::string& s2) {
  return index.mapPair(s1.c_str(), static_cast<int>(s1.size()), s2.c_str(),
                       static_cast<int>(s2.size()));
}
static int map_pair_on_host(const GPUIndex&, const std::string&, const std::string&) {
  return -1;
}

// The whole GPU BUS pipeline for one index / k-mer width.
template <typename KmerT, typename IndexT>
class GPUBusPipeline {
 public:
  GPUBusPipeline(ProgramOptions& opt, const IndexT& index)
      : opt_(opt),
        index_(index),
        bulk_(opt.batch_mode),
        paired_bulk_(opt.batch_mode && !opt.single_end),
        ec_counter_(index.ecmapinv.size()),
        new_ec_handler_(static_cast<int>(index.ecmapinv.size())) {
    std::cout << "[Building GPU k-mer to EC map (k=" << index.k << ")]" << std::endl;
    d_map_ = std::make_unique<KmerMapT<KmerT>>(build_kmer_map<KmerT>(index));
    std::cout << "[Building GPU EC Map]" << std::endl;
    gpu_ecmap_ = std::make_unique<GPUECMap>(index);
    std::cout << "[Building GPU EC Map Inverse]" << std::endl;
    gpu_ecmapinv_ = std::make_unique<GPUECMapInv>(index);
    intersector_.do_union = opt.do_union;
    if (opt.do_union) std::cout << "[Pseudoalignment: union of k-mer ECs (--union)]" << std::endl;

    if (!bulk_) {
      const auto& bc = opt.busOptions.bc[0];
      const auto& umi = opt.busOptions.umi[0];
      bc_start_ = bc.start;
      bc_span_ = bc.stop - bc.start;
      umi_start_ = umi.start;
      umi_span_ = umi.stop - umi.start;
    }
    cudaMallocHost(reinterpret_cast<void**>(&h_bus_pinned_),
                   pinned_capacity_ * sizeof(BUSData));
  }

  ~GPUBusPipeline() {
    if (h_bus_pinned_) cudaFreeHost(h_bus_pinned_);
  }

  // Process one group of input files (a lane for single-cell, a sample for bulk).
  // barcode: fake sample barcode (bulk only). read_base: first read index (for --num).
  // flens: per-sample fragment length histogram (paired bulk only, may be null).
  // Returns the number of fragments processed.
  int64_t run_files(const std::vector<std::string>& files, uint64_t barcode,
                    uint64_t read_base, std::vector<uint32_t>* flens,
                    std::ofstream& bus_out) {
    ProgramOptions run_opt = opt_;
    run_opt.files = files;
    run_opt.single_end = (files.size() < 2);
    GPUReadLoader gpu_loader(run_opt);

    DeviceKmerLoaderT<KmerT> d_loaders[2];
    int curr = 0;

    std::mutex mtx;
    std::condition_variable cv;
    enum LoadState { IDLE, REQUESTED, DONE, SHUTDOWN };
    LoadState load_state = IDLE;
    int load_buf = 0;
    bool load_has_data = false;

    std::thread loader_thread([&]() {
      while (true) {
        {
          std::unique_lock<std::mutex> lock(mtx);
          cv.wait(lock, [&] {
            return load_state == REQUESTED || load_state == SHUTDOWN;
          });
          if (load_state == SHUTDOWN) break;
        }
        bool ok = gpu_loader.load();
        if (ok) d_loaders[load_buf].load_from_gpu(gpu_loader);
        {
          std::lock_guard<std::mutex> lock(mtx);
          load_has_data = ok;
          load_state = DONE;
        }
        cv.notify_one();
      }
    });

    auto request_load = [&](int buf) {
      std::lock_guard<std::mutex> lock(mtx);
      load_buf = buf;
      load_state = REQUESTED;
      cv.notify_one();
    };
    auto wait_load = [&]() -> bool {
      std::unique_lock<std::mutex> lock(mtx);
      cv.wait(lock, [&] { return load_state == DONE; });
      load_state = IDLE;
      return load_has_data;
    };

    int flens_goal = (flens != nullptr) ? FLENS_GOAL : 0;
    int64_t processed = 0;

    request_load(curr);
    bool has_data = wait_load();
    while (has_data) {
      int next = 1 - curr;
      request_load(next);

      auto& dl = d_loaders[curr];
      // Fragments in this batch: pairs for paired input (single-cell or bulk),
      // reads for single-end bulk.
      uint32_t num_frag = (dl.read_count > dl.r1_count) ? dl.r1_count
                                                        : static_cast<uint32_t>(dl.read_count);
      total_emitted_ += process_batch(dl, barcode, read_base + processed, bus_out);
      if (flens_goal > 0 && paired_bulk_) {
        flens_goal = collect_fragment_lengths(dl, *flens, flens_goal);
      }
      processed += num_frag;
      g_benchmark_stats.batch_count++;

      has_data = wait_load();
      curr = next;
    }

    {
      std::lock_guard<std::mutex> lock(mtx);
      load_state = SHUTDOWN;
    }
    cv.notify_one();
    loader_thread.join();
    return processed;
  }

  // matrix.ec, transcripts.txt; returns (num_pseudoaligned, num_unique).
  std::pair<int64_t, int64_t> write_ec_outputs() {
    write_ec_list_from_gpu_ecmap(opt_.output + "/matrix.ec", *gpu_ecmap_);
    write_transcripts_file(opt_.output + "/transcripts.txt", index_.target_names_,
                           index_num_transcripts(index_));
    int64_t num_pseudoaligned = 0;
    int64_t num_unique = 0;
    size_t num_ecs = ec_counter_.ec_counts.size();
    std::vector<int> h_counts(num_ecs);
    thrust::copy(ec_counter_.ec_counts.begin(), ec_counter_.ec_counts.end(), h_counts.begin());
    std::vector<uint64_t> h_off(gpu_ecmap_->offsets.size());
    thrust::copy(gpu_ecmap_->offsets.begin(), gpu_ecmap_->offsets.end(), h_off.begin());
    for (size_t ec = 0; ec < num_ecs; ++ec) {
      int c = h_counts[ec];
      num_pseudoaligned += c;
      uint64_t card = (ec + 1 < h_off.size()) ? h_off[ec + 1] - h_off[ec] : 0;
      if (card == 1) num_unique += c;
    }
    return {num_pseudoaligned, num_unique};
  }

  size_t total_emitted() const { return total_emitted_; }
  int total_new_ecs() const { return new_ec_handler_.total_new_ecs(); }
  int total_new_reads() const { return new_ec_handler_.total_new_reads(); }

 // The helpers below are public only because nvcc requires member functions
 // that contain extended __device__ lambdas to be publicly accessible.
  // Pseudoalign one batch and write its BUS records. Returns records written.
  size_t process_batch(DeviceKmerLoaderT<KmerT>& dl, uint64_t barcode, uint64_t read_base,
                       std::ofstream& bus_out) {
    dl.run();
    d_ecs_.resize(dl.kmers.size(), -1);
    d_map_->find(dl.kmers.begin(), dl.kmers.end(), d_ecs_.begin());
    collapser_.collapse(dl, d_ecs_);
    intersector_.intersect_gpu(collapser_, *gpu_ecmap_);

    bool paired_input = dl.read_count > dl.r1_count;
    uint32_t num_records;
    uint32_t ec_offset;
    if (bulk_ && paired_input) {
      // Paired-end bulk: one EC per read pair from the R1/R2 intersection.
      pair_intersector_.intersect_pairs(intersector_, dl.r1_count);
      ec_lookup_.lookup_pairs(pair_intersector_, *gpu_ecmapinv_, *gpu_ecmap_);
      new_ec_handler_.handle_batch(pair_intersector_, ec_lookup_, *gpu_ecmapinv_,
                                   *gpu_ecmap_, ec_counter_);
      num_records = dl.r1_count;
      ec_offset = 0;
    } else {
      // Single-cell (EC of the cDNA read, which is file 1) or single-end bulk.
      ec_lookup_.lookup(intersector_, *gpu_ecmapinv_, *gpu_ecmap_);
      new_ec_handler_.handle_batch(intersector_, ec_lookup_, *gpu_ecmapinv_, *gpu_ecmap_,
                                   ec_counter_);
      if (bulk_) {
        num_records = static_cast<uint32_t>(dl.read_count);
        ec_offset = 0;
      } else {
        num_records = dl.r1_count;
        ec_offset = dl.r1_count;
      }
    }
    ec_counter_.count_batch(ec_lookup_);

    if (num_records == 0) return 0;

    d_bus_.resize(num_records);
    d_bus_compact_.resize(num_records);
    const int threads = 256;
    int blocks = (int)((num_records + threads - 1) / threads);

    const uint64_t* p_bc = nullptr;
    const uint64_t* p_umi = nullptr;
    const uint32_t* p_flags = nullptr;
    const uint8_t* p_bad = nullptr;
    if (!bulk_) {
      d_bc_.resize(num_records);
      d_umi_.resize(num_records);
      d_flags_.resize(num_records);
      d_bad_.resize(num_records);
      extract_bc_umi_kernel<<<blocks, threads>>>(
          dl.reads.data().get(), dl.read_id_to_offset.data().get(),
          dl.read_id_to_length.data().get(), d_bc_.data().get(), d_umi_.data().get(),
          d_flags_.data().get(), d_bad_.data().get(), bc_start_, bc_span_, umi_start_,
          umi_span_, num_records);
      p_bc = d_bc_.data().get();
      p_umi = d_umi_.data().get();
      p_flags = d_flags_.data().get();
      p_bad = d_bad_.data().get();
    }

    assemble_busdata_kernel<<<blocks, threads>>>(
        p_bc, p_umi, p_flags, p_bad, ec_lookup_.read_ecs_final.data().get(), ec_offset,
        num_records, barcode, ~0ULL, opt_.num ? 1 : 0, read_base, d_bus_.data().get());

    auto compact_end = thrust::copy_if(thrust::device, d_bus_.begin(),
                                       d_bus_.begin() + num_records, d_bus_compact_.begin(),
                                       EcNonNegative());
    size_t n_emit = compact_end - d_bus_compact_.begin();
    if (n_emit == 0) return 0;

    if (n_emit > pinned_capacity_) {
      std::vector<BUSData> h_bus(n_emit);
      thrust::copy(d_bus_compact_.begin(), d_bus_compact_.begin() + n_emit, h_bus.begin());
      bus_out.write(reinterpret_cast<char*>(h_bus.data()), n_emit * sizeof(BUSData));
    } else {
      cudaMemcpyAsync(h_bus_pinned_, d_bus_compact_.data().get(), n_emit * sizeof(BUSData),
                      cudaMemcpyDeviceToHost, 0);
      cudaStreamSynchronize(0);
      bus_out.write(reinterpret_cast<char*>(h_bus_pinned_), n_emit * sizeof(BUSData));
    }
    return n_emit;
  }

  // Fragment length estimation for paired-end bulk, mirroring CPU kallisto:
  // use pairs whose final transcript set is a single transcript and where both
  // mates hit the index, compute the fragment length with KmerIndex::mapPair,
  // and histogram lengths in (0, FLENS_BINS). Returns the remaining goal.
  int collect_fragment_lengths(DeviceKmerLoaderT<KmerT>& dl, std::vector<uint32_t>& flens,
                               int goal) {
    uint32_t r1_count = dl.r1_count;
    if (goal <= 0 || r1_count == 0 || dl.read_count <= r1_count) return goal;

    const uint64_t* d_sizes = pair_intersector_.pair_transcript_sizes.data().get();
    const uint8_t* d_had = intersector_.read_had_mapped_kmers.data().get();
    thrust::device_vector<uint32_t> cand(r1_count);
    auto cand_end = thrust::copy_if(
        thrust::device, thrust::counting_iterator<uint32_t>(0),
        thrust::counting_iterator<uint32_t>(r1_count), cand.begin(),
        [=] __device__(uint32_t i) {
          return d_sizes[i] == 1 && d_had[i] && d_had[r1_count + i];
        });
    size_t n_cand = cand_end - cand.begin();
    if (n_cand == 0) return goal;

    // Not every candidate maps (mapPair requires both mates on the same contig
    // block), so take a generous prefix and fall back to more batches if needed.
    size_t take = std::min<size_t>(n_cand, static_cast<size_t>(goal) * 4 + 1024);

    // Read ids to fetch: R1 of each candidate followed by its R2.
    thrust::device_vector<uint32_t> rid(2 * take);
    thrust::copy(cand.begin(), cand.begin() + take, rid.begin());
    thrust::transform(cand.begin(), cand.begin() + take, rid.begin() + take,
                      [=] __device__(uint32_t i) { return r1_count + i; });

    thrust::device_vector<uint64_t> src_off(2 * take);
    thrust::device_vector<uint32_t> len(2 * take);
    thrust::gather(rid.begin(), rid.end(), dl.read_id_to_offset.begin(), src_off.begin());
    thrust::gather(rid.begin(), rid.end(), dl.read_id_to_length.begin(), len.begin());
    thrust::device_vector<uint64_t> dst_off(2 * take);
    thrust::transform_exclusive_scan(
        len.begin(), len.end(), dst_off.begin(),
        [] __device__(uint32_t l) { return static_cast<uint64_t>(l); }, 0ULL,
        thrust::plus<uint64_t>());
    std::vector<uint64_t> h_dst(2 * take);
    std::vector<uint32_t> h_len(2 * take);
    thrust::copy(dst_off.begin(), dst_off.end(), h_dst.begin());
    thrust::copy(len.begin(), len.end(), h_len.begin());
    uint64_t total = h_dst.back() + h_len.back();

    thrust::device_vector<char> packed(total > 0 ? total : 1);
    gather_reads_kernel<<<(unsigned)((2 * take + 255) / 256), 256>>>(
        dl.reads.data().get(), src_off.data().get(), len.data().get(), dst_off.data().get(),
        packed.data().get(), static_cast<uint32_t>(2 * take));
    std::vector<char> h_packed(total);
    thrust::copy(packed.begin(), packed.begin() + total, h_packed.begin());

    for (size_t c = 0; c < take && goal > 0; ++c) {
      std::string s1(h_packed.data() + h_dst[c], h_len[c]);
      std::string s2(h_packed.data() + h_dst[take + c], h_len[take + c]);
      int tl = map_pair_on_host(index_, s1, s2);
      if (0 < tl && tl < static_cast<int>(flens.size())) {
        flens[tl]++;
        goal--;
      }
    }
    return goal;
  }

 private:
  ProgramOptions& opt_;
  const IndexT& index_;
  bool bulk_;
  bool paired_bulk_;
  int bc_start_ = 0, bc_span_ = 0, umi_start_ = 0, umi_span_ = 0;

  std::unique_ptr<KmerMapT<KmerT>> d_map_;
  std::unique_ptr<GPUECMap> gpu_ecmap_;
  std::unique_ptr<GPUECMapInv> gpu_ecmapinv_;
  ECCounter ec_counter_;
  NewECHandler new_ec_handler_;

  thrust::device_vector<int> d_ecs_;
  ReadECCollapser collapser_;
  ReadTranscriptIntersector intersector_;
  PairIntersector pair_intersector_;
  ReadECLookup ec_lookup_;

  thrust::device_vector<uint64_t> d_bc_, d_umi_;
  thrust::device_vector<uint32_t> d_flags_;
  thrust::device_vector<uint8_t> d_bad_;
  thrust::device_vector<BUSData> d_bus_, d_bus_compact_;

  size_t pinned_capacity_ = 1u << 20;  // 1M records ~32MB
  BUSData* h_bus_pinned_ = nullptr;
  size_t total_emitted_ = 0;
};

// Shared implementation for both KmerIndex and GPUIndex, k <= 31 and k > 31.
template <typename KmerT, typename IndexT>
static void gpu_bus_run_impl(ProgramOptions& opt, const IndexT& index,
                             const std::string& start_time, int argc,
                             char** argv, GPURunStats* out_stats) {
  auto wall_start = std::chrono::high_resolution_clock::now();
  const bool bulk = opt.batch_mode;

  if (!opt.output.empty()) {
    struct stat st;
    if (stat(opt.output.c_str(), &st) != 0) {
#ifdef _WIN32
      _mkdir(opt.output.c_str());
#else
      mkdir(opt.output.c_str(), 0777);
#endif
    }
  }

  std::ofstream busf_out(opt.output + "/output.bus", std::ios::binary);
  if (!busf_out.is_open()) {
    std::cerr << "Error: could not open " << opt.output << "/output.bus" << std::endl;
    exit(1);
  }
  if (bulk) {
    // Same header CPU kallisto writes in batch (bulk) mode.
    writeBUSHeader(busf_out, BUSFORMAT_FAKE_BARCODE_LEN, 1);
  } else {
    writeBUSHeader(busf_out, opt.busOptions.getBCLength(), opt.busOptions.getUMILength());
  }

  // Input groups. Single-cell: consecutive file pairs (lanes), read numbering
  // continues across them. Bulk: one group per sample, numbering restarts.
  std::vector<std::vector<std::string>> groups;
  std::vector<uint64_t> group_barcodes;
  std::vector<int> batch_id_mapping;
  if (bulk) {
    groups = opt.batch_files;
    // Minimal perfect mapping of batch ids -> fake barcodes (ProcessReads.h).
    std::unordered_map<std::string, int> batch_map;
    for (const auto& id : opt.batch_ids) {
      auto it = batch_map.find(id);
      if (it == batch_map.end()) {
        int v = static_cast<int>(batch_map.size());
        batch_map.emplace(id, v);
        batch_id_mapping.push_back(v);
      } else {
        batch_id_mapping.push_back(it->second);
      }
    }
    for (int v : batch_id_mapping) group_barcodes.push_back(static_cast<uint64_t>(v));
  } else {
    for (size_t i = 0; i + 1 < opt.files.size(); i += 2) {
      groups.push_back({opt.files[i], opt.files[i + 1]});
      group_barcodes.push_back(0);
    }
  }

  const bool paired_bulk = bulk && !opt.single_end;
  std::vector<std::vector<uint32_t>> flens(groups.size());

  GPUBusPipeline<KmerT, IndexT> pipeline(opt, index);

  auto pipeline_start = std::chrono::high_resolution_clock::now();
  int64_t total_processed = 0;
  for (size_t g = 0; g < groups.size(); ++g) {
    if (paired_bulk) flens[g].assign(FLENS_BINS, 0);
    uint64_t read_base = bulk ? 0 : static_cast<uint64_t>(total_processed);
    if (opt.verbose || groups.size() > 1) {
      std::cerr << "[gpu bus] " << (bulk ? "sample " + opt.batch_ids[g] : "files")
                << ":";
      for (const auto& f : groups[g]) std::cerr << " " << f;
      std::cerr << std::endl;
    }
    total_processed += pipeline.run_files(groups[g], group_barcodes[g], read_base,
                                          paired_bulk ? &flens[g] : nullptr, busf_out);
  }
  auto pipeline_end = std::chrono::high_resolution_clock::now();
  busf_out.close();

  auto stats = pipeline.write_ec_outputs();
  int64_t num_pseudoaligned = stats.first;
  int64_t num_unique = stats.second;
  size_t num_transcripts = index_num_transcripts(index);

  if (bulk) {
    std::string prefix = opt.output + "/matrix";
    writeCellIds(prefix + ".cells", opt.batch_ids);
    std::vector<std::string> fake_bcs;
    for (int v : batch_id_mapping) {
      fake_bcs.push_back(binaryToString(static_cast<uint64_t>(v), BUSFORMAT_FAKE_BARCODE_LEN));
    }
    writeCellIds(prefix + ".sample.barcodes", fake_bcs);
    if (paired_bulk) {
      std::ofstream flensout_f(opt.output + "/flens.txt");
      for (size_t g = 0; g < groups.size(); ++g) {
        for (size_t i = 0; i < flens[g].size(); ++i) {
          if (i != 0) flensout_f << " ";
          flensout_f << flens[g][i];
        }
        flensout_f << "\n";
      }
    }
    // CPU kallisto also writes index.saved here; kb-python deletes it and runs
    // quant-tcc against the original index, so the GPU path does not write it.
    std::cerr << "[gpu bus] note: index.saved is not written; pass the original index to "
                 "kallisto quant-tcc"
              << std::endl;
  }

  std::string call = make_call_string(argc, argv);
  plaintext_aux(opt.output + "/run_info.json",
                std::to_string(num_transcripts),
                std::to_string(0),
                std::to_string(total_processed),
                std::to_string(num_pseudoaligned),
                std::to_string(num_unique),
                KALLISTO_VERSION,
                std::to_string(index_version_int(index)),
                std::to_string(index.k),
                start_time, call);

  if (out_stats) {
    out_stats->num_processed = total_processed;
    out_stats->num_pseudoaligned = num_pseudoaligned;
    out_stats->num_unique = num_unique;
  }

  if (pipeline.total_new_ecs() > 0) {
    std::cout << "  Novel ECs minted on GPU: " << pipeline.total_new_ecs()
              << " (covering " << pipeline.total_new_reads() << " reads)" << std::endl;
  }
  std::cout << "  BUS records written: " << pipeline.total_emitted() << std::endl;

  auto wall_end = std::chrono::high_resolution_clock::now();
  g_benchmark_stats.wall_clock_total_ms =
      std::chrono::duration_cast<std::chrono::microseconds>(wall_end - wall_start)
          .count() /
      1000.0;
  g_benchmark_stats.wall_clock_pipeline_ms =
      std::chrono::duration_cast<std::chrono::microseconds>(pipeline_end -
                                                            pipeline_start)
          .count() /
      1000.0;

  print_benchmark_summary();
}

void gpu_bus_run(ProgramOptions& opt, const KmerIndex& index,
                 const std::string& start_time, int argc, char** argv,
                 GPURunStats* out_stats) {
  if (index.k <= 31) {
    gpu_bus_run_impl<uint64_t>(opt, index, start_time, argc, argv, out_stats);
  } else {
    gpu_bus_run_impl<Kmer128>(opt, index, start_time, argc, argv, out_stats);
  }
}

void gpu_bus_run(ProgramOptions& opt, const GPUIndex& index,
                 const std::string& start_time, int argc, char** argv,
                 GPURunStats* out_stats) {
  if (index.k <= 31) {
    gpu_bus_run_impl<uint64_t>(opt, index, start_time, argc, argv, out_stats);
  } else {
    gpu_bus_run_impl<Kmer128>(opt, index, start_time, argc, argv, out_stats);
  }
}
