#ifndef KALLISTO_LONG_READ_MODEL_H
#define KALLISTO_LONG_READ_MODEL_H

#include "KmerIndex.h"

#include <limits>
#include <map>
#include <memory>
#include <mutex>

class LongReadModel {
 public:
  struct Candidate {
    uint32_t target;
    int score = 0;
    int start = 0;
    int end = 0;
    int query_span = 0;
  };
  struct Evidence {
    std::vector<Candidate> hits;
    int read_length = 0;
    Roaring length_candidates;
    std::vector<Candidate> anchored_hits;
    std::unique_ptr<Evidence> expansion;
    Roaring original_targets;
    std::pair<int, int> refined_end_gaps{-1, -1};
    std::vector<Candidate> broad_hits;

    bool empty() const { return hits.empty() && length_candidates.isEmpty() && !expansion; }
    const std::vector<Candidate>& scores(bool calibrated_lengths) const {
      if (!calibrated_lengths && !broad_hits.empty()) return broad_hits;
      return calibrated_lengths || anchored_hits.empty() ? hits : anchored_hits;
    }
  };
  struct AuditRead {
    std::string name;
    Roaring targets;
    size_t scored_index;
    double unmatched_kmer_fraction;
  };
  static constexpr size_t unscored = std::numeric_limits<size_t>::max();

  LongReadModel(const KmerIndex& index, const ProgramOptions& options);
  Evidence score(const char* read, int length, const Roaring& targets,
                 bool refine_all = false) const;
  bool hasReadBodySupport(const char* read, int length, const Roaring& targets) const;
  void add(std::vector<Evidence>& observations, std::vector<AuditRead>& audit);
  std::vector<double> quantify(const std::vector<uint32_t>& counts, bool verbose) const;

 private:
  Evidence scoreCandidates(const char* read, int length, const Roaring& targets,
                           bool refine_all, ProgramOptions::StrandType strand,
                           bool broad = false) const;
  Roaring shortlistBySeeds(const std::string& read, const Roaring& targets, const Roaring& near,
                         size_t limit, ProgramOptions::StrandType strand) const;
  const KmerIndex& index_;
  ProgramOptions::StrandType strand_;
  bool endpoints_;
  bool adaptive_;
  bool presence_;
  bool pacbio_;
  bool accelerate_;
  std::string audit_path_;
  std::vector<std::string> external_transcripts_;
  const std::vector<std::string>& transcripts_;
  std::vector<bool> usable_transcript_;
  std::mutex mutex_;
  std::map<std::pair<int, int>, size_t> singleton_end_gaps_;
  std::map<std::pair<int, int>, size_t> refined_singleton_end_gaps_;
  std::map<int, size_t> singleton_near_lengths_;
  size_t singleton_count_ = 0;
  std::map<std::pair<int, int>, size_t> expanded_singleton_end_gaps_;
  std::map<int, size_t> expanded_singleton_near_lengths_;
  size_t expanded_singleton_count_ = 0;
  std::vector<Evidence> ambiguous_;
  std::vector<AuditRead> audit_;
};

#endif
