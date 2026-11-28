#include "LongReadModel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cctype>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>

namespace {
constexpr int seed_length = 11;
constexpr uint32_t seed_mask = (1u << (2 * seed_length)) - 1;
constexpr unsigned max_candidates = 24;
using Strand = ProgramOptions::StrandType;

std::string normalizedRead(const char* read, int length) {
  std::string sequence(read, length);
  for (auto& base : sequence) {
    const auto normalized = std::toupper(static_cast<unsigned char>(base));
    base = normalized == 'A' || normalized == 'C' || normalized == 'G' || normalized == 'T'
        ? normalized : 'N';
  }
  return sequence;
}

std::pair<size_t, size_t> readBody(const std::string& sequence) {
  constexpr size_t min_tail = 15;
  const auto tail = [&](char base, auto position) {
    size_t length = 0;
    while (length < sequence.size() && sequence[position(length)] == base) ++length;
    if (length < min_tail) return size_t{0};
    // Bridge isolated base errors between two long homopolymer runs.
    while (length + 1 < sequence.size()) {
      size_t end = length + 1;
      while (end < sequence.size() && sequence[position(end)] == base) ++end;
      if (end - length - 1 < min_tail) break;
      length = end;
    }
    return length;
  };
  const size_t five = tail('T', [](size_t offset) { return offset; });
  const size_t three = tail('A', [&](size_t offset) { return sequence.size() - offset - 1; });
  return {five, sequence.size() - three};
}

Strand tailStrand(const std::string& sequence) {
  const auto body = readBody(sequence);
  if (body.first == 0 && body.second < sequence.size()) return Strand::FR;
  if (body.first > 0 && body.second == sequence.size()) return Strand::RF;
  return Strand::None;
}

template <typename Visit>
void visitSeeds(const std::string& sequence, Visit visit) {
  uint32_t word = 0;
  int valid = 0;
  for (int i = 0; i < static_cast<int>(sequence.size()); ++i) {
    uint32_t base;
    switch (sequence[i]) {
      case 'A': base = 0; break;
      case 'C': base = 1; break;
      case 'G': base = 2; break;
      case 'T': base = 3; break;
      default: valid = 0; continue;
    }
    word = ((word << 2) | base) & seed_mask;
    if (++valid >= seed_length) {
      visit(word, i + 1 - seed_length);
    }
  }
}

using Seed = std::pair<uint32_t, int>;

std::vector<Seed> readSeeds(const std::string& sequence) {
  std::vector<Seed> seeds;
  visitSeeds(sequence, [&](uint32_t word, int pos) {
    if (pos % 3 == 0) {
      seeds.emplace_back(word, pos);
    }
  });
  std::sort(seeds.begin(), seeds.end());
  return seeds;
}

struct SeedLookup {
  std::vector<Seed> seeds;
  u_map_<uint32_t, std::pair<size_t, size_t>> ranges;

  SeedLookup() = default;

  explicit SeedLookup(const std::string& sequence) : seeds(readSeeds(sequence)) {
    ranges.reserve(seeds.size());
    for (size_t first = 0; first < seeds.size();) {
      const auto word = seeds[first].first;
      size_t end = first + 1;
      while (end < seeds.size() && seeds[end].first == word) ++end;
      // Repetitive query seeds supplied no anchors in the chain search.
      if (end - first <= 12) ranges.emplace(word, std::make_pair(first, end));
      first = end;
    }
  }
};

struct Anchor {
  int query = 0;
  int target = 0;
};

struct Chain {
  Anchor first;
  Anchor last;
  int score = 0;
  bool reverse = false;
  bool thinned = false;

  int span() const { return last.query - first.query + seed_length; }
};

Chain chainSeeds(const std::string& target, const SeedLookup& query) {
  if (query.ranges.empty()) return {};
  std::vector<Anchor> anchors;
  constexpr size_t max_anchors = 4096;
  size_t stride = 1;
  // Thinning only doubles the stride, so a mask tests its grid positions.
  const auto on_grid = [&](int pos) { return (static_cast<size_t>(pos) & (stride - 1)) == 0; };
  visitSeeds(target, [&](uint32_t word, int pos) {
    if (!on_grid(pos)) return;
    const auto range = query.ranges.find(word);
    if (range == query.ranges.end()) return;
    const auto first = range->second.first;
    const auto end = range->second.second;
    while (on_grid(pos) && anchors.size() + (end - first) >= max_anchors) {
      // Thin the entire anchor cloud, including anchors near the start
      // of the transcript, and continue scanning to its other end.
      stride *= 2;
      anchors.erase(std::remove_if(anchors.begin(), anchors.end(), [&](const Anchor& a) {
        return !on_grid(a.target);
      }), anchors.end());
    }
    if (!on_grid(pos)) return;
    for (size_t i = first; i < end; ++i) {
      anchors.push_back({query.seeds[i].second, pos});
    }
  });
  if (anchors.size() < 2) return {};

  struct ChainState {
    int score = seed_length;
    int prefix_max = 0;
    size_t start = 0;
  };
  std::vector<ChainState> states(anchors.size());
  Chain best;
  for (size_t i = 0; i < anchors.size(); ++i) {
    auto& current = states[i];
    current.start = i;
    const size_t begin = i > 64 ? i - 64 : 0;
    for (size_t j = i; j > begin;) {
      --j;
      // An anchor adds at most one seed length to any predecessor score.
      // Ties retain the first predecessor visited by the original search.
      if (states[j].prefix_max + seed_length <= current.score) break;
      const int dt = anchors[i].target - anchors[j].target;
      if (dt > 500) break;
      const int dq = anchors[i].query - anchors[j].query;
      const int skew = std::abs(dt - dq);
      if (dt <= 0 || dq <= 0 || skew > 80) continue;
      // Credit new bases rather than counting overlapping seeds again.
      const int score = states[j].score + std::min(seed_length, std::min(dq, dt)) -
          skew / 2 - std::max(0, std::min(dq, dt) - seed_length) / 50;
      if (score > current.score) {
        current.score = score;
        current.start = states[j].start;
      }
    }
    current.prefix_max = i == 0 ? current.score : std::max(current.score, states[i - 1].prefix_max);
    if (i != current.start && current.score > best.score) {
      best = {anchors[current.start], anchors[i], current.score, false, stride > 1};
    }
  }
  return best;
}

struct AlignmentCell {
  int score = 0;
  int start = 0;
  int query_start = 0;
};

// Compute a local affine-gap alignment only within the seed-chain band.
LongReadModel::Candidate refine(uint32_t id, const std::string& query,
                                const std::string& target, const Chain& chain) {
  constexpr int band = 48;
  using BandRow = std::array<AlignmentCell, 2 * band + 1>;
  BandRow rows[2], gap_rows[2];
  auto* prev = &rows[0];
  auto* row = &rows[1];
  auto* prev_gaps = &gap_rows[0];
  auto* gaps = &gap_rows[1];
  LongReadModel::Candidate best{id};
  const int start_diagonal = chain.first.target - chain.first.query;
  const int end_diagonal = chain.last.target - chain.last.query;
  const int chain_span = std::max(1, chain.last.query - chain.first.query);
  const int diagonal_delta = end_diagonal - start_diagonal;
  const auto vertical_gap = [](AlignmentCell open, AlignmentCell extend) {
    open.score -= 6;
    extend.score -= 2;
    return extend.score > open.score ? extend : open;
  };
  int prev_lo = 1;
  int prev_hi = 0;
  for (int i = 1; i <= static_cast<int>(query.size()); ++i) {
    const int between = std::max(0, std::min(chain_span, i - 1 - chain.first.query));
    const int diagonal = start_diagonal + (diagonal_delta == 0 ? 0 : static_cast<int>(
        (static_cast<int64_t>(diagonal_delta) * between) / chain_span));
    const int lo = std::max(1, i + diagonal - band);
    const int hi = std::min(static_cast<int>(target.size()), i + diagonal + band);
    const char base = query[i - 1];
    AlignmentCell horizontal;
    AlignmentCell left;
    const auto score_cell = [&](int j, AlignmentCell match, AlignmentCell vertical) {
      if (match.score == 0) {
        match.start = j - 1;
        match.query_start = i - 1;
      }
      match.score += base == target[j - 1] && base != 'N' ? 2 : -4;
      (*gaps)[j - lo] = vertical;

      horizontal.score -= 2;
      if (left.score - 6 > horizontal.score) {
        horizontal = left;
        horizontal.score -= 6;
      }
      auto high = match.score > vertical.score ? match : vertical;
      if (horizontal.score > high.score) high = horizontal;
      left = high.score > 0 ? high : AlignmentCell{};
      (*row)[j - lo] = left;
      if (high.score > best.score) {
        best = {id, high.score, high.start, j, i - high.query_start};
      }
    };
    const auto score_edge = [&](int j) {
      const auto match = j - 1 >= prev_lo && j - 1 <= prev_hi
          ? (*prev)[j - 1 - prev_lo] : AlignmentCell{};
      const auto vertical = j >= prev_lo && j <= prev_hi
          ? vertical_gap((*prev)[j - prev_lo], (*prev_gaps)[j - prev_lo]) : AlignmentCell{};
      score_cell(j, match, vertical);
    };

    // Both predecessor cells exist throughout the overlap. Check bounds
    // only for the cells outside it, including clipped or shifted bands.
    int j = lo;
    for (; j <= hi && j <= prev_lo; ++j) score_edge(j);
    for (; j <= std::min(hi, prev_hi); ++j) {
      const int offset = j - prev_lo;
      score_cell(j, (*prev)[offset - 1], vertical_gap((*prev)[offset], (*prev_gaps)[offset]));
    }
    for (; j <= hi; ++j) score_edge(j);
    std::swap(prev, row);
    std::swap(prev_gaps, gaps);
    prev_lo = lo;
    prev_hi = hi;
  }
  return best;
}

double anchoredEndLikelihood(int gap, int available, double scale) {
  return std::exp(-gap / scale) *
      (-std::expm1(-1.0 / scale) / -std::expm1(-(available + 1.0) / scale));
}

using EndGaps = std::map<std::pair<int, int>, size_t>;
constexpr std::array<int, 7> endpoint_scales{{3, 6, 12, 24, 48, 96, 192}};

struct EndpointModel {
  // Diffuse, 5-prime anchored and 3-prime anchored placements.
  std::array<double, 3> weights{{0.35, 0.15, 0.5}};
  std::array<size_t, 2> scales{{2, 2}};

  double likelihood(int gap5, int gap3) const {
    const int available = gap5 + gap3;
    return weights[0] / (available + 1.0) +
        weights[1] * anchoredEndLikelihood(gap5, available, endpoint_scales[scales[0]]) +
        weights[2] * anchoredEndLikelihood(gap3, available, endpoint_scales[scales[1]]);
  }
};

// Per-base gap densities at the two transcript ends. Dividing by the
// bin width keeps a long gap from gaining weight from a wider bin.
struct FullReadEnds {
  std::array<double, 32> five;
  std::array<double, 32> three;

  static unsigned bin(int gap) {
    unsigned b = 0;
    for (; gap > 0; gap >>= 1) ++b;
    return b;
  }

  FullReadEnds() {
    five.fill(0.5);
    three.fill(0.5);
  }

  void fit(const EndGaps& examples) {
    for (const auto& item : examples) {
      five[bin(item.first.first)] += item.second;
      three[bin(item.first.second)] += item.second;
    }
    for (unsigned b = 0; b < five.size(); ++b) {
      const double width = b == 0 ? 1.0 : std::ldexp(1.0, b - 1);
      five[b] = std::log(five[b] / width);
      three[b] = std::log(three[b] / width);
    }
  }

  double logWeight(int gap5, int gap3) const {
    return five[bin(gap5)] + three[bin(gap3)];
  }
};

struct LengthModel {
  double center = 0.0;
  double sigma = 0.0;
  double odds = 0.0;

  double logWeight(int read_length, int transcript_length, bool pacbio) const {
    const double ratio = static_cast<double>(read_length) / transcript_length - 1.0;
    const double scale = std::max(sigma, (pacbio ? 3.0 : 5.0) / transcript_length);
    const double deviation = (ratio - center) / scale;
    return std::log1p(odds * std::exp(-0.5 * deviation * deviation) / (2.5066282746 * scale));
  }
};

LengthModel fitReadLengths(const std::map<int, size_t>& near_lengths, size_t observations) {
  size_t near = 0;
  for (const auto& value : near_lengths) near += value.second;
  // This calibration is for libraries strongly concentrated near full
  // length. It leaves genuinely broad truncation profiles to the endpoint fit.
  if (near < 20 || near < 0.8 * observations) return {};
  const auto median = [near](const std::map<int, size_t>& histogram) {
    size_t count = 0;
    for (const auto& value : histogram) {
      count += value.second;
      if (count > near / 2) return value.first;
    }
    return 0;
  };
  const int center = median(near_lengths);
  std::map<int, size_t> deviations;
  for (const auto& value : near_lengths) {
    deviations[std::abs(value.first - center)] += value.second;
  }
  const double fraction = static_cast<double>(near) / observations;
  return {center * 1e-4, std::max(0.002, median(deviations) * 1.4826e-4),
          fraction / std::max(0.01, 1 - fraction)};
}

EndpointModel fitEndpoints(const EndGaps& histogram) {
  struct Observation {
    size_t count;
    double uniform;
    std::array<std::array<double, endpoint_scales.size()>, 2> log_anchored;
  };
  std::vector<Observation> observations;
  observations.reserve(histogram.size());
  for (const auto& entry : histogram) {
    const auto available = entry.first.first + entry.first.second;
    if (available == 0) continue;  // All three components predict the same placement.
    Observation observation{entry.second, 1.0 / (available + 1.0), {}};
    for (size_t i = 0; i < endpoint_scales.size(); ++i) {
      const double scale = endpoint_scales[i];
      const double normalizer = std::log(
          -std::expm1(-1.0 / scale) / -std::expm1(-(available + 1.0) / scale));
      observation.log_anchored[0][i] = normalizer - entry.first.first / scale;
      observation.log_anchored[1][i] = normalizer - entry.first.second / scale;
    }
    observations.push_back(observation);
  }

  EndpointModel model;
  for (int iteration = 0; iteration < 20; ++iteration) {
    // One prior observation per component prevents numerical collapse.
    std::array<double, 3> assignments{{1, 1, 1}};
    std::array<std::array<double, endpoint_scales.size()>, 2> scale_scores{};
    for (const auto& obs : observations) {
      std::array<double, 3> probabilities{{
          model.weights[0] * obs.uniform,
          model.weights[1] * std::exp(obs.log_anchored[0][model.scales[0]]),
          model.weights[2] * std::exp(obs.log_anchored[1][model.scales[1]])}};
      const double denominator = probabilities[0] + probabilities[1] + probabilities[2];
      for (size_t component = 0; component < assignments.size(); ++component) {
        const double responsibility = obs.count * probabilities[component] / denominator;
        assignments[component] += responsibility;
        if (component == 0 || responsibility == 0.0) continue;
        for (size_t i = 0; i < endpoint_scales.size(); ++i) {
          scale_scores[component - 1][i] += responsibility * obs.log_anchored[component - 1][i];
        }
      }
    }
    const double total = assignments[0] + assignments[1] + assignments[2];
    for (size_t i = 0; i < assignments.size(); ++i) model.weights[i] = assignments[i] / total;
    for (size_t i = 0; i < model.scales.size(); ++i) {
      model.scales[i] = std::max_element(scale_scores[i].begin(), scale_scores[i].end()) -
                        scale_scores[i].begin();
    }
  }
  return model;
}

}

LongReadModel::LongReadModel(const KmerIndex& index, const ProgramOptions& options)
    : index_(index),
      strand_(options.strand_specific ? options.strand : ProgramOptions::StrandType::None),
      endpoints_(options.long_model != "sequence"),
      adaptive_((options.long_model.empty() && options.platform == "ONT") ||
                options.long_model == "adaptive" ||
                options.long_model == "presence"),
      presence_(options.long_model == "presence"),
      pacbio_(options.platform != "ONT"),
      accelerate_(options.long_solver != "em"),
      audit_path_(options.long_audit ? options.output + "/long_audit.tsv" : ""),
      transcripts_(options.long_reference.empty() ? index.target_seqs_ : external_transcripts_) {
  if (options.long_reference.empty()) {
    usable_transcript_.reserve(transcripts_.size());
    for (const auto& seq : transcripts_) {
      // Graphs may omit clipped tails or filtered blocks. Fall back to the
      // compatibility class when any candidate lacks sufficient coverage.
      usable_transcript_.push_back(!seq.empty() &&
          std::count(seq.begin(), seq.end(), ' ') <= seq.size() / 10);
    }
    return;
  }
  external_transcripts_.resize(index.target_names_.size());
  const auto input = gzopen(options.long_reference.c_str(), "rb");
  if (!input) throw std::runtime_error("Could not open --long-reference FASTA");
  std::unique_ptr<kseq_t, decltype(&kseq_destroy)> parser(kseq_init(input), kseq_destroy);
  u_map_<std::string, size_t> targets;
  for (size_t i = 0; i < index.target_names_.size(); ++i) {
    targets.emplace(index.target_names_[i], i);
  }
  int length;
  std::string error;
  while ((length = kseq_read(parser.get())) >= 0) {
    auto target = targets.find(parser->name.s);
    if (target == targets.end()) {
      error = "Unexpected target in --long-reference: " + std::string(parser->name.s);
      break;
    }
    auto& sequence = external_transcripts_[target->second];
    if (!sequence.empty() || length == 0 || static_cast<uint32_t>(length) != index.target_lens_[target->second]) {
      error = "Duplicate target or reference length mismatch: " + std::string(parser->name.s);
      break;
    }
    sequence.assign(parser->seq.s, length);
    for (auto& base : sequence) {
      const auto normalized = std::toupper(static_cast<unsigned char>(base));
      base = normalized == 'U' ? 'T' : normalized;
    }
  }
  if (error.empty() && (length < -1 ||
      std::any_of(transcripts_.begin(), transcripts_.end(), [](const auto& seq) { return seq.empty(); }))) {
    error = "--long-reference must contain every indexed transcript";
  }
  parser.reset();
  gzclose(input);
  if (!error.empty()) throw std::runtime_error(error);
}

Roaring LongReadModel::shortlistBySeeds(const std::string& read, const Roaring& targets,
                                      const Roaring& near, size_t limit, Strand strand) const {
  u_map_<uint32_t, size_t> seed_hits;
  if (strand != Strand::RF) {
    for (const auto& seed : readSeeds(read)) seed_hits.emplace(seed.first, 0);
  }
  if (strand != Strand::FR) {
    for (const auto& seed : readSeeds(revcomp(read))) seed_hits.emplace(seed.first, 0);
  }
  std::vector<std::pair<size_t, uint32_t>> ranked;
  size_t stamp = 0;
  for (const auto target : targets) {
    if (!usable_transcript_.empty() && !usable_transcript_[target]) continue;
    ++stamp;
    size_t support = 0;
    visitSeeds(transcripts_[target], [&](uint32_t word, int) {
      const auto hit = seed_hits.find(word);
      if (hit != seed_hits.end() && hit->second != stamp) {
        hit->second = stamp;
        ++support;
      }
    });
    if (support > 0) ranked.emplace_back(support, target);
  }
  std::sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) {
    return a.first != b.first ? a.first > b.first : a.second < b.second;
  });
  Roaring selected;
  for (const auto& hit : ranked) {
    if (near.contains(hit.second)) selected.add(hit.second);
    if (selected.cardinality() == limit / 2) break;
  }
  for (const auto& hit : ranked) {
    selected.add(hit.second);
    if (selected.cardinality() == limit) break;
  }
  return selected;
}

bool LongReadModel::hasReadBodySupport(const char* read, int length, const Roaring& targets) const {
  if (!pacbio_ || !endpoints_) return true;
  const auto sequence = normalizedRead(read, length);
  const auto bounds = readBody(sequence);
  if (bounds.second <= bounds.first) return false;
  const auto body = sequence.substr(bounds.first, bounds.second - bounds.first);
  if (body.size() < 2 * seed_length) return false;
  const auto candidates = targets.cardinality() <= max_candidates ? targets
      : shortlistBySeeds(body, targets, {}, max_candidates, strand_);
  const auto has_support = [&](const std::string& query) {
    const SeedLookup seeds(query);
    for (const auto target : candidates) {
      const auto& transcript = transcripts_[target];
      const auto chain = chainSeeds(transcript, seeds);
      if (chain.score < 0.35 * query.size() || chain.span() < 0.6 * query.size()) continue;
      if (query.size() > 20000) return true;
      const auto aligned = refine(target, query, transcript, chain);
      if (aligned.query_span >= 0.6 * query.size() && aligned.score >= 0.6 * query.size()) return true;
    }
    return false;
  };
  return (strand_ != Strand::RF && has_support(body)) ||
      (strand_ != Strand::FR && has_support(revcomp(body)));
}

LongReadModel::Evidence LongReadModel::score(const char* read, int length, const Roaring& targets,
                                            bool refine_all) const {
  const auto n = targets.cardinality();
  if (length < 2 * seed_length || n == 0 || (n == 1 && !endpoints_)) return {};
  const auto length_only = [&]() {
    return n > 1 && endpoints_ ? Evidence{{}, length, targets} : Evidence{};
  };
  if (length > 20000) return length_only();
  if (n > max_candidates) {
    if (!endpoints_) return {};
    Roaring shortlist;
    for (const auto target : targets) {
      const auto target_length = static_cast<int>(transcripts_[target].size());
      if (std::abs(target_length - length) <= 0.06 * length &&
          (usable_transcript_.empty() || usable_transcript_[target])) {
        shortlist.add(target);
      }
    }
    if (!pacbio_) {
      // Length is an effective guide for intact molecules, but can omit
      // the source when a read is truncated or the annotation has changed.
      // Supplement it with candidates supported by distinct sequence seeds.
      constexpr size_t max_shortlist = 64;
      if (n <= max_shortlist) {
        for (const auto target : targets) {
          if (usable_transcript_.empty() || usable_transcript_[target]) shortlist.add(target);
        }
      } else {
        // Preserve the original seed alphabet for the ONT shortlist.
        std::string sequence(read, length);
        for (auto& base : sequence) base = std::toupper(static_cast<unsigned char>(base));
        shortlist = shortlistBySeeds(sequence, targets, shortlist, max_shortlist, strand_);
      }
    }
    // Keep the full compatibility class, including unscored targets.
    auto evidence = length_only();
    const auto candidates = shortlist.cardinality();
    if (candidates >= 2 && candidates <= 64) {
      evidence = scoreCandidates(read, length, shortlist, true, strand_);
      evidence.length_candidates = targets;
    }
    if (pacbio_) {
      const auto sequence = normalizedRead(read, length);
      // A terminal tail suggests orientation. Keep both orientations when
      // the suggested strand does not support most of the read body.
      const auto preferred = strand_ == Strand::None ? tailStrand(sequence) : strand_;
      const auto score_broad = [&](Strand strand) {
        const auto selected = shortlistBySeeds(sequence, targets, {}, max_candidates, strand);
        return selected.isEmpty() ? std::vector<Candidate>{} :
            scoreCandidates(read, length, selected, true, strand, true).hits;
      };
      evidence.broad_hits = score_broad(preferred);
      if (strand_ == Strand::None && preferred != Strand::None &&
          std::none_of(evidence.broad_hits.begin(), evidence.broad_hits.end(), [&](const Candidate& hit) {
            return hit.query_span >= 0.6 * length && hit.score >= 0.6 * length;
          })) {
        evidence.broad_hits = score_broad(Strand::None);
      }
    }
    return evidence;
  }
  if (!usable_transcript_.empty()) {
    for (const auto target : targets) {
      if (!usable_transcript_[target]) return length_only();
    }
  }
  return scoreCandidates(read, length, targets, refine_all, strand_);
}

LongReadModel::Evidence LongReadModel::scoreCandidates(const char* read, int length,
                                                       const Roaring& targets, bool refine_all,
                                                       Strand strand, bool broad) const {
  const auto n = targets.cardinality();
  const auto no_strand = ProgramOptions::StrandType::None;
  const auto forward_strand = ProgramOptions::StrandType::FR;
  const auto reverse_strand = ProgramOptions::StrandType::RF;
  const auto forward = normalizedRead(read, length);
  const std::string reverse = strand != forward_strand ? revcomp(forward) : std::string{};
  const auto forward_seeds = strand != reverse_strand ? SeedLookup(forward) : SeedLookup{};
  const auto reverse_seeds = strand != forward_strand ? SeedLookup(reverse) : SeedLookup{};

  std::vector<Chain> chains;
  int best_score = 0;
  int second_score = 0;
  bool thinned = false;
  for (const auto target : targets) {
    const auto& sequence = transcripts_[target];
    auto chain = chainSeeds(sequence, forward_seeds);
    if (strand == no_strand || strand == reverse_strand) {
      auto other = chainSeeds(sequence, reverse_seeds);
      if (other.score > chain.score) {
        chain = other;
        chain.reverse = true;
      }
    }
    chains.push_back(chain);
    thinned |= chain.thinned;
    if (chain.score > best_score) {
      second_score = best_score;
      best_score = chain.score;
    } else {
      second_score = std::max(second_score, chain.score);
    }
  }
  if (best_score < 2 * seed_length && (n == 1 || !endpoints_)) return {};

  const int margin = std::max(24, best_score / 8);
  const auto try_end_to_end = [length, best_score, margin](const std::string& target, const Chain& chain) {
    const int target_length = static_cast<int>(target.size());
    return std::abs(target_length - length) <= 0.05 * length &&
        (chain.score < 2 * seed_length || chain.span() < 0.85 * length ||
         chain.score < best_score - margin);
  };
  bool needs_end_to_end = false;
  if (n > 1 && endpoints_ && !broad) {
    size_t i = 0;
    for (const auto target : targets) {
      needs_end_to_end |= try_end_to_end(transcripts_[target], chains[i++]);
    }
  }
  const bool refine_ties = (n > 1 || broad) && (refine_all || thinned || best_score - second_score <= margin);
  Evidence result{{}, length, {}, {}};
  if (needs_end_to_end) result.anchored_hits.reserve(n);
  size_t i = 0;
  for (const auto target : targets) {
    const auto& chain = chains[i++];
    const auto& sequence = transcripts_[target];
    Candidate candidate{target};
    Candidate anchored{target};
    if (chain.score >= 2 * seed_length) {
      const bool refine_candidate = refine_ties &&
          (refine_all || thinned || chain.score >= best_score - 2 * margin);
      if (refine_candidate || needs_end_to_end) {
        candidate = refine(target, chain.reverse ? reverse : forward, sequence, chain);
      }
      if (refine_candidate) {
        anchored = candidate;
      } else if (!refine_ties) {
        anchored.score = 2 * chain.score;
        anchored.start = std::max(0, chain.first.target - std::min(8, chain.first.query));
        const int query_end = chain.last.query + seed_length;
        anchored.end = std::min(static_cast<int>(sequence.size()),
            chain.last.target + seed_length + std::min(8, length - query_end));
        anchored.query_span = chain.span();
      }
      if (n == 1 && !broad && pacbio_ && endpoints_ && anchored.query_span >= 0.7 * length) {
        const auto refined = refine(target, chain.reverse ? reverse : forward, sequence, chain);
        if (refined.query_span >= 0.7 * length) {
          result.refined_end_gaps = {refined.start, static_cast<int>(sequence.size()) - refined.end};
        }
      }
    }
    if (needs_end_to_end) result.anchored_hits.push_back(anchored);
    else candidate = anchored;
    if (needs_end_to_end && try_end_to_end(sequence, chain) && candidate.query_span < 0.90 * length) {
      // A weak chain can center the band on a short repeated segment.
      // Also test the diagonal between the two transcript ends.
      const Chain end_to_end{{0, 0}, {length - 1, static_cast<int>(sequence.size()) - 1}};
      if (strand != reverse_strand) {
        const auto other = refine(target, forward, sequence, end_to_end);
        if (other.score > candidate.score) candidate = other;
      }
      if (strand != forward_strand) {
        const auto other = refine(target, reverse, sequence, end_to_end);
        if (other.score > candidate.score) candidate = other;
      }
    }
    result.hits.push_back(candidate);
  }
  // Only well-covered singleton reads are endpoint training observations.
  if (n == 1 && !broad && result.hits.front().query_span < 0.7 * length) return {};
  return result;
}

void LongReadModel::add(std::vector<Evidence>& observations, std::vector<AuditRead>& audit) {
  std::lock_guard<std::mutex> lock(mutex_);
  std::vector<size_t> scored(audit.empty() ? 0 : observations.size(), unscored);
  for (size_t i = 0; i < observations.size(); ++i) {
    auto& read = observations[i];
    if (read.hits.size() == 1 && read.length_candidates.isEmpty()) {
      const auto& hit = read.hits.front();
      const int transcript_length = transcripts_[hit.target].size();
      const int gap3 = transcript_length - hit.end;
      // Preserve single-base resolution at the ends and bin distant placements.
      const auto bin = [](int gap) { return gap < 128 ? gap : (gap / 32) * 32; };
      auto& end_gaps = read.expansion ? expanded_singleton_end_gaps_ : singleton_end_gaps_;
      auto& near_lengths = read.expansion ? expanded_singleton_near_lengths_ : singleton_near_lengths_;
      auto& count = read.expansion ? expanded_singleton_count_ : singleton_count_;
      ++end_gaps[{bin(hit.start), bin(gap3)}];
      if (!read.expansion && read.refined_end_gaps.first >= 0) {
        const auto& gaps = read.refined_end_gaps;
        ++refined_singleton_end_gaps_[{bin(gaps.first), bin(gaps.second)}];
      }
      const double ratio = static_cast<double>(read.read_length) / transcript_length - 1.0;
      if (std::abs(ratio) <= 0.05) ++near_lengths[std::lround(1e4 * ratio)];
      ++count;
      if (!read.expansion) continue;
    }
    if (!scored.empty()) scored[i] = ambiguous_.size();
    ambiguous_.push_back(std::move(read));
  }
  for (auto& read : audit) {
    if (read.scored_index != unscored) read.scored_index = scored[read.scored_index];
    audit_.push_back(std::move(read));
  }
}

std::vector<double> LongReadModel::quantify(const std::vector<uint32_t>& counts, bool verbose) const {
  auto singleton_count = singleton_count_;
  auto end_gaps = singleton_end_gaps_;
  auto length_model = endpoints_ ? fitReadLengths(singleton_near_lengths_, singleton_count) : LengthModel{};
  // Use unchanged singleton classes to decide whether expanded candidates
  // are applicable. Otherwise fit the original classes and all their singletons.
  const bool use_expansion = length_model.odds > 0;
  if (!use_expansion && expanded_singleton_count_ > 0) {
    singleton_count += expanded_singleton_count_;
    for (const auto& entry : expanded_singleton_end_gaps_) end_gaps[entry.first] += entry.second;
    auto near_lengths = singleton_near_lengths_;
    for (const auto& entry : expanded_singleton_near_lengths_) near_lengths[entry.first] += entry.second;
    length_model = fitReadLengths(near_lengths, singleton_count);
  }
  const bool learn_endpoints = endpoints_ && singleton_count >= 20;
  const auto endpoint_model = learn_endpoints ? fitEndpoints(end_gaps) : EndpointModel{};
  if (verbose && length_model.odds > 0) {
    std::cerr << "[long] near-full-length calibration, relative offset " << length_model.center
              << ", scale " << length_model.sigma << '\n';
  }
  // High-accuracy libraries can contain a substantial full-length component.
  double full_length_fraction = 0.0;
  if (pacbio_ && learn_endpoints) {
    size_t full_length = 0;
    for (const auto& observation : end_gaps) {
      if (observation.first.first <= 25 && observation.first.second <= 25) {
        full_length += observation.second;
      }
    }
    full_length_fraction = (full_length + 1.0) / (singleton_count + 2.0);
    if (verbose) {
      std::cerr << "[long] PacBio singleton near-full-length fraction: " << full_length_fraction << '\n';
    }
  }
  if (verbose && endpoints_) {
    std::cerr << "[long] endpoint training reads: " << singleton_count;
    if (learn_endpoints) {
      std::cerr << ", fitted diffuse, 5-prime and 3-prime weights: "
                << endpoint_model.weights[0] << ", " << endpoint_model.weights[1] << ", "
                << endpoint_model.weights[2];
    }
    std::cerr << '\n';
  }

  struct WeightedClass {
    std::vector<uint32_t> targets;
    std::vector<double> evidence;
    uint32_t count;
    double regularization;
  };
  std::vector<WeightedClass> classes;
  std::vector<size_t> scored_classes;
  std::vector<size_t> grouped_classes;
  if (!audit_path_.empty()) {
    scored_classes.reserve(ambiguous_.size());
    grouped_classes.resize(counts.size(), unscored);
  }
  std::vector<double> support(presence_ ? transcripts_.size() : 0, 0.0);
  auto residual = counts;
  const bool calibrated_lengths = length_model.odds > 0;
  // Small sequence-score differences can distinguish isoforms in an ONT
  // library with a strong near-full-length component.
  const bool calibrated_ont = calibrated_lengths && !pacbio_;
  // Train the two-end model only on high-coverage, unexpanded singletons
  // from a near-full-length PacBio library.
  bool calibrated_full_ends = false;
  FullReadEnds full_ends;
  if (pacbio_ && use_expansion && !refined_singleton_end_gaps_.empty()) {
    size_t refined_count = 0;
    size_t near_full = 0;
    for (const auto& entry : refined_singleton_end_gaps_) {
      refined_count += entry.second;
      if (entry.first.first <= 25 && entry.first.second <= 25) near_full += entry.second;
    }
    calibrated_full_ends = refined_count >= 20 && near_full >= refined_count - near_full;
    if (calibrated_full_ends) {
      full_ends.fit(refined_singleton_end_gaps_);
      if (verbose) {
        std::cerr << "[long] using calibrated PacBio two-end likelihood from "
                  << refined_count << " singleton alignments\n";
      }
    }
  }
  double temperature = calibrated_lengths ? 4.0 : 8.0;
  if (calibrated_ont) temperature = 1.0;
  if (calibrated_full_ends) temperature = 2.0;
  for (const auto& original : ambiguous_) {
    const bool expanded = use_expansion && original.expansion;
    const auto& observation = expanded ? *original.expansion : original;
    if (!expanded && observation.hits.size() == 1 && observation.length_candidates.isEmpty()) {
      if (!audit_path_.empty()) scored_classes.push_back(unscored);
      continue;
    }
    const auto& scores = observation.scores(calibrated_lengths);
    std::vector<Candidate> length_hits;
    if (!observation.length_candidates.isEmpty()) {
      if (!calibrated_lengths && observation.broad_hits.empty()) {
        if (!audit_path_.empty()) scored_classes.push_back(unscored);
        continue;
      }
      length_hits.reserve(observation.length_candidates.cardinality());
      auto hit = scores.begin();
      for (const auto target : observation.length_candidates) {
        if (hit != scores.end() && hit->target == target) length_hits.push_back(*hit++);
        else length_hits.push_back({target});
      }
    }
    const auto& read = length_hits.empty() ? scores : length_hits;
    Roaring ec;
    int best_score = 0;
    for (const auto& hit : read) {
      ec.add(hit.target);
      best_score = std::max(best_score, hit.score);
    }
    const bool usable = best_score > 0 || (length_model.odds > 0 && !read.empty());
    if (!audit_path_.empty()) scored_classes.push_back(usable ? classes.size() : unscored);
    if (!usable) continue;
    const auto found = index_.ecmapinv.find(expanded ? original.original_targets : ec);
    if (found == index_.ecmapinv.end() || residual.at(found->second) == 0) {
      throw std::runtime_error("Long-read evidence exceeds its compatibility-class count");
    }
    --residual[found->second];

    WeightedClass weighted{{}, {}, 1, 0.0};
    std::vector<double> pacbio_placement(pacbio_ && learn_endpoints && best_score > 0 ? read.size() : 0);
    const double min_relative_placement = -std::log(calibrated_full_ends ? 64.0 : 4.0);
    double best_placement = -std::numeric_limits<double>::infinity();
    double weakest_placement = 0.0;
    for (size_t i = 0; i < read.size(); ++i) {
      const auto& hit = read[i];
      const auto score = hit.score > 0 ? hit.score : std::max(0, best_score - 40);
      double log_likelihood = (score - best_score) / temperature;
      if (length_model.odds > 0) {
        log_likelihood += length_model.logWeight(
            observation.read_length, transcripts_[hit.target].size(), pacbio_);
      }
      if (learn_endpoints && hit.score > 0) {
        const int gap3 = static_cast<int>(transcripts_[hit.target].size()) - hit.end;
        double placement = calibrated_full_ends ? full_ends.logWeight(hit.start, gap3)
            : std::log(endpoint_model.likelihood(hit.start, gap3));
        if (pacbio_) {
          if (!calibrated_full_ends) {
            const double near_full = std::exp(-(hit.start + gap3) / 25.0);
            placement += std::log1p(3.0 * full_length_fraction * near_full);
          }
          pacbio_placement[i] = placement;
          best_placement = std::max(best_placement, placement);
        } else {
          log_likelihood += placement;
          weakest_placement = std::min(weakest_placement, placement);
        }
      }
      weighted.targets.push_back(hit.target);
      weighted.evidence.push_back(log_likelihood);
    }
    // Missing sequence evidence must not gain an advantage from skipping the placement term.
    for (size_t i = 0; i < read.size(); ++i) {
      if (pacbio_ && learn_endpoints && best_score > 0) {
        weighted.evidence[i] += read[i].score > 0
            ? std::max(min_relative_placement, pacbio_placement[i] - best_placement)
            : min_relative_placement;
      } else if (read[i].score == 0) {
        weighted.evidence[i] += weakest_placement;
      }
    }
    const double maximum = *std::max_element(weighted.evidence.begin(), weighted.evidence.end());
    double sum = 0;
    for (auto& weight : weighted.evidence) {
      weight = std::exp(weight - maximum);
      sum += weight;
    }
    for (auto& weight : weighted.evidence) weight /= sum;
    const double n = read.size();
    const double confidence = (n * *std::max_element(weighted.evidence.begin(), weighted.evidence.end()) - 1) / (n - 1);
    weighted.regularization = adaptive_ ? 0.5 * confidence * confidence : 0.0;
    if (presence_) {
      // Evidence above the equal-share baseline can support an isoform
      // even if every read has multiple compatible transcripts.
      for (size_t i = 0; i < read.size(); ++i) {
        if (read[i].score > 0) {
          support[read[i].target] += std::max(0.0, (n * weighted.evidence[i] - 1) / (n - 1));
        }
      }
    }
    classes.push_back(std::move(weighted));
  }
  const auto weighted_observations = classes.size();

  std::vector<double> unique(transcripts_.size(), 0.0);
  for (const auto& entry : index_.ecmapinv) {
    const auto count = residual[entry.second];
    const auto n = entry.first.cardinality();
    if (count == 0 || n == 0) continue;
    if (n == 1) {
      unique[entry.first.maximum()] += count;
    } else {
      WeightedClass weighted{{}, std::vector<double>(n, 1.0/n), count, 0.0};
      weighted.targets.resize(n);
      entry.first.toUint32Array(weighted.targets.data());
      if (!grouped_classes.empty()) grouped_classes[entry.second] = classes.size();
      classes.push_back(std::move(weighted));
    }
  }

  if (presence_) {
    for (size_t i = 0; i < support.size(); ++i) {
      const double evidence = support[i] + unique[i];
      // Leave positive weight for isoforms with exclusively shared evidence.
      support[i] = (evidence + 0.05) / (evidence + 0.5);
    }
    for (auto& ec : classes) {
      double sum = 0.0;
      for (size_t i = 0; i < ec.targets.size(); ++i) {
        ec.evidence[i] *= support[ec.targets[i]];
        sum += ec.evidence[i];
      }
      for (auto& probability : ec.evidence) probability /= sum;
    }
  }

  // Iterate only over targets in observed ambiguous classes. Unique-only
  // targets never change, and absent targets are zero in the final output.
  std::vector<uint32_t> active_targets;
  constexpr uint32_t inactive = std::numeric_limits<uint32_t>::max();
  std::vector<uint32_t> compact_id(unique.size(), inactive);
  for (auto& ec : classes) {
    for (auto& target : ec.targets) {
      auto& id = compact_id[target];
      if (id == inactive) {
        id = active_targets.size();
        active_targets.push_back(target);
      }
      target = id;
    }
  }
  std::vector<double> fixed;
  fixed.reserve(active_targets.size());
  for (const auto target : active_targets) fixed.push_back(unique[target]);
  std::vector<double> abundances(active_targets.size(), 1.0);
  std::vector<double> next;
  const auto update = [&](const std::vector<double>& current, std::vector<double>& result,
                          bool regularize) {
    result = fixed;
    for (const auto& ec : classes) {
      double denominator = 0;
      for (size_t i = 0; i < ec.targets.size(); ++i) {
        denominator += current[ec.targets[i]] * ec.evidence[i];
      }
      const double mix = regularize ? ec.regularization : 0.0;
      for (size_t i = 0; i < ec.targets.size(); ++i) {
        const auto target = ec.targets[i];
        const double evidence = ec.evidence[i];
        const double posterior = denominator > 0
            ? current[target] * evidence / denominator : evidence;
        result[target] += ec.count * ((1 - mix) * posterior + mix * evidence);
      }
    }
  };
  const double tolerance = 1e-7 * std::max(1.0, std::accumulate(counts.begin(), counts.end(), 0.0));
  const auto distance = [](const std::vector<double>& a, const std::vector<double>& b) {
    double change = 0;
    for (size_t i = 0; i < a.size(); ++i) change += std::abs(a[i] - b[i]);
    return change;
  };
  const auto log_likelihood = [&](const std::vector<double>& current) {
    double result = 0;
    for (size_t i = 0; i < fixed.size(); ++i) {
      if (fixed[i] > 0) result += fixed[i] * std::log(current[i]);
    }
    for (const auto& ec : classes) {
      double mass = 0.0;
      for (size_t i = 0; i < ec.targets.size(); ++i) {
        mass += current[ec.targets[i]] * ec.evidence[i];
      }
      result += ec.count * std::log(mass);
    }
    return result;
  };
  const double ambiguous_count = std::accumulate(classes.begin(), classes.end(), 0.0,
      [](double sum, const WeightedClass& ec) { return sum + ec.count; });
  constexpr int max_iterations = 10000;
  std::vector<double> first, extrapolated;
  int iteration = 0;
  int accepted = 0;
  double residual_change = 0.0;
  const auto start = std::chrono::steady_clock::now();
  while (!abundances.empty() && iteration < max_iterations) {
    update(abundances, next, false);
    ++iteration;
    residual_change = distance(next, abundances);
    if (residual_change < tolerance) {
      abundances.swap(next);
      break;
    }
    if (!accelerate_ || iteration == 1 || iteration == max_iterations) {
      abundances.swap(next);
      continue;
    }

    first.swap(next);
    update(first, next, false);
    ++iteration;
    residual_change = distance(next, first);
    if (residual_change < tolerance) {
      abundances.swap(next);
      break;
    }

    // SQUAREM uses two EM displacements to extrapolate. Compare on the
    // same count simplex and fall back to the two ordinary EM steps.
    double r2 = 0.0, v2 = 0.0;
    for (size_t i = 0; i < next.size(); ++i) {
      const double r = first[i] - abundances[i];
      const double v = next[i] - first[i] - r;
      r2 += r * r;
      v2 += v * v;
    }
    const double step = v2 > 0 ? std::min(64.0, std::sqrt(r2 / v2)) : 64.0;
    if (step > 1.0 && iteration < max_iterations) {
      extrapolated.resize(next.size());
      double excess = 0.0;
      for (size_t i = 0; i < next.size(); ++i) {
        const double r = first[i] - abundances[i];
        const double v = next[i] - first[i] - r;
        const double trial = abundances[i] + 2 * step * r + step * step * v;
        extrapolated[i] = std::max(1e-8 * (next[i] - fixed[i]), trial - fixed[i]);
        excess += extrapolated[i];
      }
      if (excess > 0 && std::isfinite(excess)) {
        for (size_t i = 0; i < next.size(); ++i) {
          extrapolated[i] = fixed[i] + ambiguous_count * (extrapolated[i] / excess);
        }
        // Stabilize with one EM step before evaluating the trial.
        update(extrapolated, first, false);
        ++iteration;
        const double trial_likelihood = log_likelihood(first);
        if (std::isfinite(trial_likelihood) && trial_likelihood >= log_likelihood(next)) {
          ++accepted;
          abundances.swap(first);
          continue;
        }
      }
    }
    abundances.swap(next);
  }
  const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  // The table and audit report assignments from the same final E step.
  update(abundances, next, adaptive_);
  if (!adaptive_) residual_change = distance(next, abundances);

  // Drop numerical tails at a fraction of a single molecule. Reallocate
  // within each class so no reads are discarded and singletons stay fixed.
  constexpr double minimum_reported_count = 1e-7;
  std::vector<bool> omitted(next.size());
  for (size_t i = 0; i < next.size(); ++i) {
    omitted[i] = next[i] < minimum_reported_count;
  }
  std::vector<double> fractions;
  const auto assign = [&](const WeightedClass& ec) {
    double denominator = 0.0;
    for (size_t i = 0; i < ec.targets.size(); ++i) {
      denominator += abundances[ec.targets[i]] * ec.evidence[i];
    }
    const double mix = adaptive_ ? ec.regularization : 0.0;
    fractions.resize(ec.targets.size());
    double kept = 0.0;
    for (size_t i = 0; i < ec.targets.size(); ++i) {
      const auto target = ec.targets[i];
      const double probability = ec.evidence[i];
      const double posterior = denominator > 0 ? abundances[target] * probability / denominator : probability;
      fractions[i] = (1 - mix) * posterior + mix * probability;
      if (!omitted[target]) kept += fractions[i];
    }
    if (kept > 0.0) {
      for (size_t i = 0; i < ec.targets.size(); ++i) {
        fractions[i] = omitted[ec.targets[i]] ? 0.0 : fractions[i] / kept;
      }
    }
  };
  next = fixed;
  for (const auto& ec : classes) {
    assign(ec);
    for (size_t i = 0; i < ec.targets.size(); ++i) {
      next[ec.targets[i]] += ec.count * fractions[i];
    }
  }

  if (!audit_path_.empty()) {
    std::ofstream out(audit_path_);
    out << "read_id\ttarget_id\tsequence_score\tlikelihood\tassigned_mass\tunmatched_kmer_fraction\n"
        << std::setprecision(12);
    for (const auto& read : audit_) {
      const auto size = read.targets.cardinality();
      const auto scored = read.scored_index == unscored ? unscored : scored_classes[read.scored_index];
      if (size == 0) {
        out << read.name << "\t\t\t\t0\t" << read.unmatched_kmer_fraction << '\n';
      } else if (size == 1 && scored == unscored) {
        out << read.name << '\t' << index_.target_names_[read.targets.maximum()] << "\t\t1\t1\t"
            << read.unmatched_kmer_fraction << '\n';
      } else {
        const auto class_id = scored != unscored ? scored
            : grouped_classes.at(index_.ecmapinv.at(read.targets));
        const auto& ec = classes.at(class_id);
        assign(ec);
        const std::vector<Candidate>* scores = nullptr;
        if (scored != unscored) {
          const auto& original = ambiguous_[read.scored_index];
          const auto& observation = use_expansion && original.expansion ? *original.expansion : original;
          scores = &observation.scores(calibrated_lengths);
        }
        size_t hit = 0;
        for (size_t i = 0; i < ec.targets.size(); ++i) {
          const auto target = active_targets[ec.targets[i]];
          out << read.name << '\t' << index_.target_names_[active_targets[ec.targets[i]]] << '\t';
          if (scores && hit < scores->size() && (*scores)[hit].target == target) {
            out << (*scores)[hit++].score;
          }
          out << '\t' << ec.evidence[i] << '\t' << fractions[i] << '\t'
              << read.unmatched_kmer_fraction << '\n';
        }
      }
    }
    out.close();
    if (!out) throw std::runtime_error("Could not write long-read audit " + audit_path_);
  }
  if (verbose) {
    std::cerr << "[long] used read-specific evidence for " << weighted_observations
              << " ambiguous reads, " << iteration << " EM evaluations, " << accepted
              << " accepted extrapolations, " << seconds << " s in solver, residual "
              << residual_change << " (target " << tolerance << ")\n";
  }
  for (size_t i = 0; i < active_targets.size(); ++i) {
    unique[active_targets[i]] = next[i];
  }
  return unique;
}
