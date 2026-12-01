#include "common.h"
#include "KmerIndex.h"
#include "EMAlgorithm.h"
#include "PlaintextWriter.h"
#include "GPUProcessReads.cuh"
#include "GPUPipeline.cuh"
#include "GPUIndexFormat.h"
#include "GPUBusProcess.cuh"
#include "BusOptionsParser.h"
#include <sys/stat.h>
// #include "Kmer.hpp"

#include <getopt.h>
#include <iostream>
#include <string>
#include <vector>
#include <sstream>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <ctime>
#include <climits>
#include <cstring>
#include <fstream>
#include <unistd.h>

// KSEQ_INIT(gzFile, gzread)

// The GPU pipeline packs k-mers into 64 bits (k <= 31) or 128 bits (k <= 63).
// Like CPU kallisto, a build only reads indices made with the same
// MAX_KMER_SIZE, so build with -DMAX_KMER_SIZE=64 to use k > 31.
static_assert(MAX_KMER_SIZE == 32 || MAX_KMER_SIZE == 64,
              "MAX_KMER_SIZE must be 32 or 64 for GPU code");

using namespace std;


std::string argv_to_string(int argc, char *argv[]) {
  std::string res;
  for (int i = 0; i < argc; ++i) {
    res += argv[i];
    if (i + 1 < argc) {
      res += " ";
    }
  }

  return res;
}

std::string get_local_time() {
  time_t rawtime;
  struct tm * timeinfo;

  time( &rawtime );
  timeinfo = localtime( &rawtime );
  std::string ret(asctime(timeinfo));

  // chomp off the newline
  return ret.substr(0, ret.size() - 1);
}

// -----------------------------------------------------------------------------
// CPU fallback
//
// gpukallisto implements `bus` and `quant` for the configurations the GPU
// pipeline supports. Every other subcommand (index, inspect, quant-tcc, ...)
// and every unsupported bus/quant configuration is handed to the CPU kallisto
// binary with the original arguments, so gpukallisto can be used anywhere a
// kallisto binary is expected (e.g. `kb count --kallisto gpukallisto`).
//
// The CPU binary is located via, in order:
//   1. $GPUKALLISTO_CPU_KALLISTO
//   2. `kallisto` in the same directory as the gpukallisto executable
//   3. `kallisto` on $PATH (skipping gpukallisto itself)
// -----------------------------------------------------------------------------

static std::string real_path(const std::string& p) {
  char buf[PATH_MAX];
  if (realpath(p.c_str(), buf) == nullptr) return "";
  return std::string(buf);
}

static bool is_executable_file(const std::string& p) {
  struct stat st;
  return stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode) && access(p.c_str(), X_OK) == 0;
}

static std::string find_cpu_kallisto() {
  std::string self = real_path("/proc/self/exe");
  auto usable = [&](const std::string& cand) {
    return is_executable_file(cand) && real_path(cand) != self;
  };

  const char* env = getenv("GPUKALLISTO_CPU_KALLISTO");
  if (env != nullptr && *env != '\0') {
    if (usable(env)) return env;
    std::cerr << "Error: GPUKALLISTO_CPU_KALLISTO=" << env
              << " is not an executable kallisto binary" << std::endl;
    exit(1);
  }

  if (!self.empty()) {
    std::string sibling = self.substr(0, self.find_last_of('/') + 1) + "kallisto";
    if (usable(sibling)) return sibling;
  }

  const char* path = getenv("PATH");
  if (path != nullptr) {
    std::stringstream ss(path);
    std::string dir;
    while (std::getline(ss, dir, ':')) {
      if (dir.empty()) continue;
      std::string cand = dir + "/kallisto";
      if (usable(cand)) return cand;
    }
  }
  return "";
}

[[noreturn]] static void exec_cpu_kallisto(int argc, char** argv, const std::string& reason) {
  std::string cpu = find_cpu_kallisto();
  if (cpu.empty()) {
    std::cerr << "Error: " << reason << ", which needs the CPU kallisto binary, but none was "
              << "found. Put `kallisto` next to gpukallisto or on PATH, or set "
              << "GPUKALLISTO_CPU_KALLISTO." << std::endl;
    exit(1);
  }
  std::cerr << "[gpukallisto] " << reason << "; running CPU kallisto (" << cpu << ")"
            << std::endl;
  std::cout.flush();
  std::cerr.flush();
  std::vector<char*> args;
  args.push_back(const_cast<char*>(cpu.c_str()));
  for (int i = 1; i < argc; ++i) args.push_back(argv[i]);
  args.push_back(nullptr);
  execv(cpu.c_str(), args.data());
  std::cerr << "Error: could not execute " << cpu << ": " << strerror(errno) << std::endl;
  exit(1);
}

// True for "-x BULK" (also SMARTSEQ2 as run by kb-python, which passes -x BULK)
// and for "-B batch.txt" without -x, both of which CPU kallisto runs in batch mode.
static bool is_bulk_technology(const ProgramOptions& opt) {
  return opt.technology == "BULK" || (opt.technology.empty() && opt.batch_mode);
}

// Returns an empty string if `gpukallisto bus` can run this configuration on
// the GPU, otherwise a short description of what is not supported.
static std::string gpu_bus_unsupported_reason(const ProgramOptions& opt) {
  if (opt.bam) return "--bam is not supported on the GPU";
  if (opt.genomebam || opt.pseudobam) return "--genomebam is not supported on the GPU";
  if (opt.long_read) return "--long is not supported on the GPU";
  if (opt.aa) return "--aa is not supported on the GPU";
  if (opt.input_interleaved_nfiles != 0) return "--inleaved is not supported on the GPU";
  if (opt.record_batch_bus_barcode) return "--batch-barcodes is not supported on the GPU";
  if (!opt.tagsequence.empty()) return "-T/--tag is not supported on the GPU";
  if (opt.max_num_reads != 0) return "-N/--numReads is not supported on the GPU";
  // --union is implemented on the GPU (union_transcripts_kernel); it requires every k-mer, which the GPU always uses.
  if (opt.dfk_onlist) return "--dfk-onlist is not supported on the GPU";
  // --no-jump is accepted: the GPU always intersects the ECs of every k-mer.

  if (opt.technology.empty() && !opt.batch_mode) {
    return "";  // CheckOptionsBusGPU reports the missing -x
  }

  if (is_bulk_technology(opt)) {
    if (opt.strand_specific && opt.strand != ProgramOptions::StrandType::None) {
      return "strand-specific bulk (--fr-stranded/--rf-stranded) is not supported on the GPU";
    }
    return "";
  }

  if (opt.batch_mode) {
    return "-B/--batch with -x " + opt.technology + " is not supported on the GPU";
  }

  // Single-cell: check the technology layout on a scratch copy.
  ProgramOptions tmp = opt;
  tmp.busOptions = BUSOptions{};
  tmp.busOptions.nfiles = 1;
  std::vector<std::string> errs;
  ProgramOptions::StrandType preset_strand = ProgramOptions::StrandType::None;
  if (!bus_parser::ApplyBusPresetTechnology(tmp, preset_strand, errs)) {
    return "";  // invalid -x; CheckOptionsBusGPU reports the parse errors
  }
  const auto& b = tmp.busOptions;
  bool shape_ok = b.nfiles == 2 && !b.paired &&
                  b.bc.size() == 1 && b.bc[0].fileno == 0 && b.bc[0].start >= 0 &&
                  b.bc[0].stop > b.bc[0].start &&
                  b.umi.size() == 1 && b.umi[0].fileno == 0 && b.umi[0].start >= 0 &&
                  b.umi[0].stop > b.umi[0].start &&
                  b.seq.size() == 1 && b.seq[0].fileno == 1;
  if (!shape_ok) {
    return "technology " + opt.technology +
           " is not supported on the GPU (needs 2 files: one barcode and one UMI piece in "
           "file 0, cDNA in file 1)";
  }
  // Same rule as CPU kallisto: an explicit strand flag wins, otherwise the
  // technology's default strand applies.
  ProgramOptions::StrandType effective = opt.strand_specific ? opt.strand : preset_strand;
  if (effective != ProgramOptions::StrandType::None) {
    return "strand-specific pseudoalignment (technology " + opt.technology +
           " defaults to it; pass --unstranded to use the GPU) is not supported on the GPU";
  }
  return "";
}

static std::string gpu_quant_unsupported_reason(const ProgramOptions& opt) {
  if (opt.bootstrap > 0) return "bootstrapping (-b) is not supported on the GPU";
  if (opt.pseudobam || opt.genomebam) return "--pseudobam/--genomebam is not supported on the GPU";
  if (opt.bias) return "--bias is not supported on the GPU";
  if (opt.fusion) return "--fusion is not supported on the GPU";
  if (opt.do_union) return "--union is not supported by gpukallisto quant (only bus)";
  if (opt.strand_specific && opt.strand != ProgramOptions::StrandType::None) {
    return "strand-specific quantification is not supported on the GPU";
  }
  return "";
}

// Error out with a clear message if the index needs a different build.
static void check_index_k_supported(int k) {
  if (k >= MAX_KMER_SIZE) {
    std::cerr << "Error: the index uses k=" << k << " but this gpukallisto was built with "
              << "MAX_KMER_SIZE=" << MAX_KMER_SIZE << " (k <= " << (MAX_KMER_SIZE - 1)
              << "). Use a build configured with -DMAX_KMER_SIZE=64 for k up to 63."
              << std::endl;
    exit(1);
  }
}

void usageEMGPU(bool valid_input = true) {
  if (valid_input) {

  cout << "gpukallisto " << KALLISTO_VERSION << endl
       << "Computes equivalence classes for reads and quantifies abundances" << endl << endl;
  }
  //      "----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|"
  cout << "Usage: gpukallisto quant [arguments] FASTQ-files" << endl
       << "       gpukallisto bus [arguments] FASTQ-files" << endl
       << "       gpukallisto convert-index -i <kallisto-index> -o <gpu-index>" << endl << endl
       << "Any other kallisto command (index, inspect, quant-tcc, ...) and any bus/quant" << endl
       << "option the GPU does not support is run by the CPU kallisto binary (next to" << endl
       << "gpukallisto, on PATH, or $GPUKALLISTO_CPU_KALLISTO)." << endl << endl
       << "quant required arguments:" << endl
       << "-i, --index=STRING            Filename for the kallisto index to be used for" << endl
       << "                              quantification" << endl
       << "-o, --output-dir=STRING       Directory to write output to" << endl << endl
       << "quant optional arguments:" << endl
       << "-t, --threads=INT             Number of threads to use (default: 1)" << endl
       << "    --verbose                 Print out progress information every 1M proccessed reads" << endl
       << "    --build-gpu-index         When using kallisto index, also build .gpuidx for faster future runs" << endl;
}

void usageConvertIndex() {
  cout << "Usage: gpukallisto convert-index -i <kallisto-index> -o <gpu-index>" << endl << endl
       << "Required arguments:" << endl
       << "-i, --index=STRING            Input kallisto index (.idx)" << endl
       << "-o, --output=STRING            Output GPU index (.gpuidx)" << endl << endl
       << "Converts a kallisto index to the lightweight GPU index format for faster loading." << endl;
}

void usageBusGPU() {
  cout << "gpukallisto " << KALLISTO_VERSION << endl
       << "Generates BUS files for single-cell and bulk sequencing using GPU acceleration" << endl << endl
       << "Usage: gpukallisto bus [arguments] FASTQ-files" << endl << endl
       << "Required arguments:" << endl
       << "-i, --index=STRING            Filename for the kallisto index (.idx or .gpuidx)" << endl
       << "-o, --output-dir=STRING       Directory to write output to" << endl
       << "-x, --technology=STRING       Single-cell technology used (e.g. 10xv3, dropseq),"
       << " bc:umi:cdna, or bulk" << endl << endl
       << "Optional arguments:" << endl
       << "-l, --list                    List the supported technologies and exit" << endl
       << "-B, --batch=FILE              Bulk only: batch file (id fastq1 [fastq2] per line)" << endl
       << "-t, --threads=INT             Number of threads to use (default: 1)" << endl
       << "-n, --num                     Output number of read in flag column" << endl
       << "    --paired                  Bulk only: treat files as read pairs" << endl
       << "    --unstranded              Disable strand-specific filtering (the GPU only does"
       << " unstranded pseudoalignment)" << endl
       << "    --verbose                 Print verbose progress" << endl << endl
       << "Runs on the GPU:" << endl
       << "  - single-cell technologies with 2 files per lane (one barcode and one UMI piece in"
       << " file 0, cDNA in file 1), unstranded; any number of lanes" << endl
       << "  - bulk (-x bulk, also used by kb for SmartSeq2), single- or paired-end, any number"
       << " of samples, files on the command line or in a -B batch file" << endl
       << "Anything else (stranded runs, --genomebam, --long, SmartSeq3, ...) is run"
       << " by CPU kallisto." << endl;
}

static bool file_exists(const std::string& fn) {
  struct stat st;
  return stat(fn.c_str(), &st) == 0;
}

// Bulk input, mirroring CPU kallisto's batch mode (main.cpp, CheckOptionsBus):
// positional files are one sample each (or one pair each with --paired) and
// get ids batch0, batch1, ...; a -B batch file lists "id fastq1 [fastq2]".
static bool setup_bulk_samples(ProgramOptions& opt) {
  bool ret = true;
  opt.batch_ids.clear();
  opt.batch_files.clear();
  if (opt.batch_mode && !opt.batch_file_name.empty()) {
    if (!opt.files.empty()) {
      cerr << "Error: cannot specify batch mode and supply read files" << endl;
      return false;
    }
    if (!file_exists(opt.batch_file_name)) {
      cerr << "Error: file not found " << opt.batch_file_name << endl;
      return false;
    }
    std::ifstream bfile(opt.batch_file_name);
    std::string line;
    bool first_line = true;
    while (std::getline(bfile, line)) {
      if (line.empty()) continue;
      std::stringstream ss(line);
      std::string id, f1, f2;
      ss >> id;
      if (id.empty() || id[0] == '#') continue;
      ss >> f1 >> f2;
      if (first_line) {
        opt.single_end = f2.empty();
        first_line = false;
      }
      if (f1.empty() || (opt.single_end && !f2.empty()) || (!opt.single_end && f2.empty())) {
        cerr << "Error: batch file malformatted" << endl;
        return false;
      }
      opt.batch_ids.push_back(id);
      if (opt.single_end) {
        opt.batch_files.push_back({f1});
      } else {
        opt.batch_files.push_back({f1, f2});
      }
    }
  } else {
    if (!opt.single_end && opt.files.size() % 2 != 0) {
      cerr << "Error: paired-end mode requires an even number of input files" << endl;
      return false;
    }
    size_t step = opt.single_end ? 1 : 2;
    for (size_t i = 0, sample = 0; i + step <= opt.files.size(); i += step, ++sample) {
      opt.batch_ids.push_back("batch" + std::to_string(sample));
      if (opt.single_end) {
        opt.batch_files.push_back({opt.files[i]});
      } else {
        opt.batch_files.push_back({opt.files[i], opt.files[i + 1]});
      }
    }
  }
  if (opt.batch_files.empty()) {
    cerr << "Error: missing read files" << endl;
    return false;
  }
  for (const auto& group : opt.batch_files) {
    for (const auto& fn : group) {
      if (!file_exists(fn)) {
        cerr << "Error: file not found " << fn << endl;
        ret = false;
      }
    }
  }
  opt.batch_mode = true;  // gpu_bus_run treats batch_mode as "bulk"
  opt.technology.clear();
  return ret;
}

// Validates a configuration that gpu_bus_unsupported_reason() accepted and
// fills in the BUS options (single-cell) or the sample list (bulk).
bool CheckOptionsBusGPU(ProgramOptions& opt) {
  bool ret = true;

  if (opt.index.empty()) {
    cerr << "Error: kallisto index file missing" << endl;
    ret = false;
  } else if (!file_exists(opt.index)) {
    cerr << "Error: kallisto index file not found " << opt.index << endl;
    ret = false;
  }

  if (opt.output.empty()) {
    cerr << "Error: need to specify output directory with -o" << endl;
    ret = false;
  } else {
    struct stat st;
    auto s = stat(opt.output.c_str(), &st);
    if (s == 0) {
      if (!S_ISDIR(st.st_mode)) {
        cerr << "Error: " << opt.output << " exists and is not a directory" << endl;
        ret = false;
      }
    } else {
#ifdef _WIN32
      if (mkdir(opt.output.c_str()) != 0) {
#else
      if (mkdir(opt.output.c_str(), 0777) != 0) {
#endif
        cerr << "Error: could not create directory " << opt.output << endl;
        ret = false;
      }
    }
  }

  if (opt.technology.empty() && !opt.batch_mode) {
    cerr << "Error: -x/--technology is required" << endl;
    return false;
  }

  if (opt.threads <= 0) opt.threads = 1;
  opt.strand_specific = false;
  opt.strand = ProgramOptions::StrandType::None;

  if (is_bulk_technology(opt)) {
    if (!setup_bulk_samples(opt)) ret = false;
    if (ret && !opt.single_end && is_gpu_index(opt.index)) {
      cerr << "Error: paired-end bulk needs a kallisto index (.idx), not a .gpuidx: the "
           << "fragment length distribution (flens.txt) is estimated from the full index"
           << endl;
      ret = false;
    }
    opt.bus_mode = true;
    return ret;
  }

  // Single-cell: one or more lanes of exactly two files each.
  // Single-end bus runs use file 0 for BC/UMI and file 1 for cDNA, so the
  // read loader treats them as two-file (paired) input internally.
  opt.single_end = false;
  if (opt.files.empty() || opt.files.size() % 2 != 0) {
    cerr << "Error: technology " << opt.technology << " needs 2 files per lane (got "
         << opt.files.size() << " files)" << endl;
    ret = false;
  } else {
    for (const auto& fn : opt.files) {
      if (!file_exists(fn)) {
        cerr << "Error: file not found " << fn << endl;
        ret = false;
      }
    }
  }
  if (!ret) return ret;

  auto& busopt = opt.busOptions;
  busopt = BUSOptions{};
  busopt.nfiles = 1;
  busopt.keep_fastq_comments = false;
  busopt.paired = false;
  busopt.long_read = false;
  busopt.unmapped = false;
  busopt.error_rate = 0.0;
  busopt.threshold = 0.8;
  busopt.aa = false;

  std::vector<std::string> errs;
  ProgramOptions::StrandType preset_strand = ProgramOptions::StrandType::None;
  if (!bus_parser::ApplyBusPresetTechnology(opt, preset_strand, errs)) {
    for (const auto& e : errs) cerr << e << endl;
    return false;
  }
  // gpu_bus_unsupported_reason() already routed stranded runs to the CPU.
  opt.strand_specific = false;
  opt.strand = ProgramOptions::StrandType::None;
  opt.bus_mode = true;
  return ret;
}


bool CheckOptionsEMGPU(ProgramOptions& opt, bool emonly = false) {

  return true;
}


void ParseOptionsEMGPU(int argc, char **argv, ProgramOptions& opt) {
  int verbose_flag = 0;
  int plaintext_flag = 0;
  int write_index_flag = 0;
  int single_flag = 0;
  int single_overhang_flag = 0;
  int strand_FR_flag = 0;
  int strand_RF_flag = 0;
  int bias_flag = 0;
  int pbam_flag = 0;
  int gbam_flag = 0;
  int fusion_flag = 0;
  int build_gpu_index_flag = 0;
  int em_only_flag = 0;

  const char *opt_string = "t:i:l:s:o:n:m:d:b:g:c:";
  static struct option long_options[] = {
    // long args
    {"verbose", no_argument, &verbose_flag, 1},
    {"build-gpu-index", no_argument, &build_gpu_index_flag, 1},
    {"em-only", no_argument, &em_only_flag, 1},
    {"plaintext", no_argument, &plaintext_flag, 1},
    {"write-index", no_argument, &write_index_flag, 1},
    {"single", no_argument, &single_flag, 1},
    {"single-overhang", no_argument, &single_overhang_flag, 1},
    {"fr-stranded", no_argument, &strand_FR_flag, 1},
    {"rf-stranded", no_argument, &strand_RF_flag, 1},
    {"bias", no_argument, &bias_flag, 1},
    {"pseudobam", no_argument, &pbam_flag, 1},
    {"genomebam", no_argument, &gbam_flag, 1},
    {"fusion", no_argument, &fusion_flag, 1},
    {"seed", required_argument, 0, 'd'},
    // short args
    {"threads", required_argument, 0, 't'},
    {"index", required_argument, 0, 'i'},
    {"fragment-length", required_argument, 0, 'l'},
    {"sd", required_argument, 0, 's'},
    {"output-dir", required_argument, 0, 'o'},
    {"iterations", required_argument, 0, 'n'},
    {"bootstrap-samples", required_argument, 0, 'b'},
    {"gtf", required_argument, 0, 'g'},
    {"chromosomes", required_argument, 0, 'c'},
    {0,0,0,0}
  };
  int c;
  int option_index = 0;
  while (true) {
    c = getopt_long(argc,argv,opt_string, long_options, &option_index);

    if (c == -1) {
      break;
    }

    switch (c) {
    case 0:
      break;
    case 't': {
      stringstream(optarg) >> opt.threads;
      break;
    }
    case 'i': {
      opt.index = optarg;
      break;
    }
    case 'l': {
      stringstream(optarg) >> opt.fld;
      break;
    }
    case 's': {
      stringstream(optarg) >> opt.sd;
      break;
    }
    case 'o': {
      opt.output = optarg;
      break;
    }
    case 'n': {
      stringstream(optarg) >> opt.iterations;
      break;
    }
    case 'b': {
      stringstream(optarg) >> opt.bootstrap;
      break;
    }
    case 'g': {
      stringstream(optarg) >> opt.gtfFile;
      break;
    }
    case 'c': {
      stringstream(optarg) >> opt.chromFile;
      break;
    }
    case 'd': {
      stringstream(optarg) >> opt.seed;
      break;
    }

    default: break;
    }
  }

  // all other arguments are fast[a/q] files to be read
  for (int i = optind; i < argc; i++) {
    opt.files.push_back(argv[i]);
  }

  if (verbose_flag) {
    std::cout << "Verbose mode enabled" << std::endl;
    opt.verbose = true;
  }

  if (plaintext_flag) {
    opt.plaintext = true;
  }

  if (write_index_flag) {
    opt.write_index = true;
  }

  if (single_flag) {
    opt.single_end = true;
  }

  if (single_overhang_flag) {
    opt.single_overhang = true;
  }

  if (strand_FR_flag) {
    opt.strand_specific = true;
    opt.strand = ProgramOptions::StrandType::FR;
  }
  
  if (strand_RF_flag) {
    opt.strand_specific = true;
    opt.strand = ProgramOptions::StrandType::RF;
  }

  if (bias_flag) {
    opt.bias = true;
  }

  if (pbam_flag) {
    opt.pseudobam = true;
  }

  if (gbam_flag) {
    opt.pseudobam = true;
    opt.genomebam = true;    
  }

  if (fusion_flag) {
    opt.fusion = true;
  }

  if (build_gpu_index_flag) {
    opt.build_gpu_index = true;
  }

  if (em_only_flag) {
    opt.em_only = true;
  }
}


int main(int argc, char** argv) {
  std::cout.sync_with_stdio(false);
  setvbuf(stdout, NULL, _IOFBF, 1048576);


  if (argc < 2) {
    usageEMGPU();
    exit(1);
  } else {
    auto start_time(get_local_time());
    ProgramOptions opt;
    string cmd(argv[1]);

    if (cmd == "bus") {
      if (argc == 2) {
        usageBusGPU();
        return 0;
      }
      bus_parser::ParseOptionsBus(argc - 1, argv + 1, opt);
      std::string reason = gpu_bus_unsupported_reason(opt);
      if (!reason.empty()) {
        if (!opt.index.empty() && is_gpu_index(opt.index)) {
          cerr << "Error: " << reason << ", and CPU kallisto cannot read a .gpuidx index; "
               << "pass the original kallisto index instead" << endl;
          return 1;
        }
        exec_cpu_kallisto(argc, argv, reason);
      }
      if (!CheckOptionsBusGPU(opt)) {
        cerr << endl;
        usageBusGPU();
        return 1;
      }
      GPURunStats run_stats;
      if (is_gpu_index(opt.index)) {
        GPUIndex gpu_idx;
        auto setup_start = std::chrono::high_resolution_clock::now();
        if (!gpu_idx.load(opt.index)) {
          cerr << "Error: failed to load GPU index " << opt.index << endl;
          return 1;
        }
        check_index_k_supported(gpu_idx.k);
        Kmer::set_k(gpu_idx.k);
        auto setup_end = std::chrono::high_resolution_clock::now();
        g_benchmark_stats.setup_index_load_ms +=
            std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start).count() / 1000.0;
        gpu_bus_run(opt, gpu_idx, start_time, argc, argv, &run_stats);
      } else {
        auto setup_start = std::chrono::high_resolution_clock::now();
        KmerIndex index(opt);
        index.load(opt, true, true, /*gpuMode=*/true);
        check_index_k_supported(index.k);
        auto setup_end = std::chrono::high_resolution_clock::now();
        g_benchmark_stats.setup_index_load_ms +=
            std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start).count() / 1000.0;
        gpu_bus_run(opt, index, start_time, argc, argv, &run_stats);
      }
      return 0;
    } else if (cmd == "convert-index") {
      if (argc < 6) {
        usageConvertIndex();
        return 1;
      }
      string kallisto_idx, gpuidx_out;
      const char* opt_string = "i:o:";
      static struct option long_options[] = {
        {"index", required_argument, 0, 'i'},
        {"output", required_argument, 0, 'o'},
        {0, 0, 0, 0}
      };
      int c;
      int option_index = 0;
      while ((c = getopt_long(argc - 1, argv + 1, opt_string, long_options, &option_index)) != -1) {
        if (c == 'i') kallisto_idx = optarg;
        else if (c == 'o') gpuidx_out = optarg;
      }
      if (kallisto_idx.empty() || gpuidx_out.empty()) {
        cerr << "Error: -i and -o are required for convert-index" << endl;
        usageConvertIndex();
        return 1;
      }
      if (!convert_kallisto_to_gpu_index(kallisto_idx, gpuidx_out, opt)) {
        return 1;
      }
      return 0;
    } else if (cmd == "quant") {
      if (argc==2) {
        usageEMGPU();
        return 0;
      }
      ParseOptionsEMGPU(argc-1,argv+1,opt);
      std::string reason = gpu_quant_unsupported_reason(opt);
      if (!reason.empty()) {
        if (!opt.index.empty() && is_gpu_index(opt.index)) {
          cerr << "Error: " << reason << ", and CPU kallisto cannot read a .gpuidx index; "
               << "pass the original kallisto index instead" << endl;
          return 1;
        }
        exec_cpu_kallisto(argc, argv, reason);
      }
      if (!CheckOptionsEMGPU(opt)) {
        cerr << endl;
        usageEMGPU(false);
        exit(1);
      } else {
        int64_t num_processed = 0;
        int64_t num_pseudoaligned = 0;
        int64_t num_unique = 0;
        size_t num_trans = 0;
        size_t index_version = 0;
        int index_k = 31;
        GPURunStats run_stats;

        if (is_gpu_index(opt.index)) {
          GPUIndex gpu_idx;
          auto setup_start = std::chrono::high_resolution_clock::now();
          if (!gpu_idx.load(opt.index)) {
            cerr << "Error: failed to load GPU index " << opt.index << endl;
            return 1;
          }
          check_index_k_supported(gpu_idx.k);
          Kmer::set_k(gpu_idx.k);  // Required for read k-mer extraction (DeviceKmerLoader::run uses Kmer::k)
          auto setup_end = std::chrono::high_resolution_clock::now();
          auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
          g_benchmark_stats.setup_index_load_ms += setup_duration.count() / 1000.0;
          num_trans = gpu_idx.num_transcripts;
          index_version = GPU_INDEX_FORMAT_VERSION;
          index_k = static_cast<int>(gpu_idx.k);
          gpu_run(opt, gpu_idx, &run_stats);
          num_processed = run_stats.num_processed;
          num_pseudoaligned = run_stats.num_pseudoaligned;
          num_unique = run_stats.num_unique;
        } else {
          auto setup_start = std::chrono::high_resolution_clock::now();
          KmerIndex index(opt);
          index.load(opt, true, true, /*gpuMode=*/true);
          check_index_k_supported(index.k);
          auto setup_end = std::chrono::high_resolution_clock::now();
          auto setup_duration = std::chrono::duration_cast<std::chrono::microseconds>(setup_end - setup_start);
          g_benchmark_stats.setup_index_load_ms += setup_duration.count() / 1000.0;
          num_trans = index.num_trans;
          index_version = index.INDEX_VERSION;
          index_k = static_cast<int>(index.k);
          gpu_run(opt, index, &run_stats);
          num_processed = run_stats.num_processed;
          num_pseudoaligned = run_stats.num_pseudoaligned;
          num_unique = run_stats.num_unique;

          if (opt.build_gpu_index) {
            std::string gpuidx_path = opt.index + ".gpuidx";
            std::cerr << "[index] Building GPU index: " << gpuidx_path << std::endl;
            GPUIndex gpu_idx;
            gpu_idx.k = index.k;
            gpu_idx.num_transcripts = index.num_trans;
            gpu_idx.num_ecs = index.ecmapinv.size();
            gpu_idx.num_contigs = index.dbg.size();
            gpu_idx.target_names_ = index.target_names_;
            gpu_idx.target_lens_ = index.target_lens_;
            gpu_idx.ecmapinv = index.ecmapinv;
            std::vector<SparseVector<uint32_t>> vals;
            for (const auto& contig : index.dbg) {
              auto n = contig.getData();
              gpu_idx.contig_sequences.push_back(contig.referenceUnitigToString());
              n->ec.get_vals(vals);
              std::vector<ECBlock> blocks;
              int j = 0;
              size_t contigpos = 0;
              while (contigpos < contig.len) {
                auto mc = n->ec.get_block_at(contigpos);
                const auto& val = vals[j];
                const Roaring& trs = val.getIndices();
                auto ec_it = index.ecmapinv.find(trs);
                if (ec_it != index.ecmapinv.end()) {
                  blocks.push_back({static_cast<uint32_t>(mc.first),
                                   static_cast<uint32_t>(mc.second),
                                   ec_it->second});
                }
                contigpos = mc.second;
                ++j;
              }
              gpu_idx.contig_ec_blocks.push_back(std::move(blocks));
            }
            gpu_idx.write(gpuidx_path);
          }
        }

        std::string call = argv_to_string(argc, argv);
        plaintext_aux(
            opt.output + "/run_info.json",
            std::string(std::to_string(num_trans)),
            std::string(std::to_string(0)),
            std::string(std::to_string(num_processed)),
            std::string(std::to_string(num_pseudoaligned)),
            std::string(std::to_string(num_unique)),
            KALLISTO_VERSION,
            std::string(std::to_string(index_version)),
            std::string(std::to_string(index_k)),
            start_time,
            call,
            "");
      }
    } else {
      // index, inspect, quant-tcc, version, cite, h5dump, merge, ...
      exec_cpu_kallisto(argc, argv, "`" + cmd + "` is not a GPU command");
    }
  }
}
