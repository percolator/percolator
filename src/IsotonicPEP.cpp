#include "Globals.h"
#include <vector>
#include <limits>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <numeric>    // for std::iota
#include <functional> // for std::greater
#include <cassert>
#include <iostream>
#include <chrono>
using clock_type = std::chrono::high_resolution_clock;


#include "MonotoneRegressor.h"
#include "IsotonicPEP.h"

namespace {
std::vector<double> q_values_to_raw_pep(const std::vector<double>& q_values) {
  const size_t n = q_values.size();
  std::vector<double> raw_pep(n);
  if (n == 0) {
    return raw_pep;
  }

  double prev_qn = 0.0;
  for (size_t i = 0; i < n; ++i) {
    assert((i + 1 == n) || (q_values[i] <= q_values[i + 1]));
    const double qn = q_values[i] * static_cast<double>(i + 1);
    raw_pep[i] = qn - prev_qn;
    prev_qn = qn;
  }
  return raw_pep;
}

// The lower bound of the I-spline fits of the PEPs from q values: the
// smallest q value, the lowest local FDR that the decoys support. PAVA does
// not go below it: its first block is the smallest q value plus the
// pseudocount. An I-spline can, at the top of the list.
double q_value_floor(const std::vector<double>& q_values, double eps) {
  if (q_values.empty()) return eps;
  return std::max(eps, *std::min_element(q_values.begin(), q_values.end()));
}

// The lower bound of the I-spline fit of the decoy rate in tdc_to_pep: the
// value of the first PAVA block of the same labels, the smallest mean label
// of a prefix of the list (best first) that includes the anchor decoy and
// ends at the end of a group of tied scores, (decoys + 1) / (PSMs + 1).
// Without scores (by rank) every position ends a prefix.
double decoy_rate_floor(const std::vector<double>& is_decoy,
                        const std::vector<double>& scores) {
  const size_t n = is_decoy.size();
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), size_t{0});
  if (!scores.empty() &&
      !std::is_sorted(scores.begin(), scores.end(), std::greater<double>())) {
    std::stable_sort(order.begin(), order.end(), [&scores](size_t a, size_t b) {
      return scores[a] > scores[b];
    });
  }
  double decoys = 1.0, count = 1.0;  // the anchor
  double best = 1.0;
  for (size_t j = 0; j < n; ++j) {
    const size_t i = order[j];
    decoys += is_decoy[i];
    count += 1.0;
    const bool group_end =
        scores.empty() || j + 1 == n || scores[order[j + 1]] != scores[i];
    if (group_end) best = std::min(best, decoys / count);
  }
  return best;
}
}  // namespace

InferPEP::InferPEP(bool use_ispline) : use_ispline_(use_ispline)
{
    if (use_ispline) {
        regressor_ptr_ = make_monotone_regressor(RegressorType::ISPLINE_TRR);
        if (VERB > 1) {
            std::cerr << "Performing isotonic regression using I-Splines" << std::endl;
        }                
    } else {
        regressor_ptr_ = make_monotone_regressor(RegressorType::PAVA);
        if (VERB > 1) {
            std::cerr << "Performing isotonic regression using PAVA" << std::endl;
        }
    }
}

std::vector<double> InferPEP::q_to_pep(const std::vector<double>& q_values) {
    qs = q_values;
    std::vector<double> raw_pep = q_values_to_raw_pep(q_values);
    // Bayesian pseudocount: spread half a false discovery uniformly across
    // all peptides.  This prevents exact-zero PEPs in the leading tail
    // (where q = 0) and gives the monotone smoother something to fit.
    if (!raw_pep.empty()) {
      const double pseudo = 0.5 / static_cast<double>(raw_pep.size());
      for (auto& v : raw_pep) v += pseudo;
    }
    const double eps = 1e-10;
    const double lo = use_ispline_ ? q_value_floor(q_values, eps) : eps;
    return regressor_ptr_->fit_y(raw_pep, /*clip_lo=*/lo);
}

std::vector<double> InferPEP::qns_to_pep(const std::vector<double>& q_values, const std::vector<double>& scores) {
    if (q_values.size() != scores.size()) {
      throw std::invalid_argument("InferPEP::qns_to_pep: q_values and scores size mismatch");
    }
    qs = q_values;
    std::vector<double> raw_pep = q_values_to_raw_pep(q_values);
    if (!raw_pep.empty()) {
      const double pseudo = 0.5 / static_cast<double>(raw_pep.size());
      for (auto& v : raw_pep) v += pseudo;
    }
    const double eps = 1e-10;
    const double lo = use_ispline_ ? q_value_floor(q_values, eps) : eps;
    return regressor_ptr_->fit_xy(scores, raw_pep, /*clip_lo=*/lo);
}

std::vector<double>
InferPEP::tdc_to_pep(const std::vector<double>& is_decoy,
                     const std::vector<double>& scores,
                     double oddsFactor) {
  if (!scores.empty() && scores.size() != is_decoy.size()) {
    throw std::invalid_argument("InferPEP::tdc_to_pep: scores and is_decoy size mismatch");
  }
  const bool print_timing = (VERB > 2);
  const auto start = print_timing ? clock_type::now() : clock_type::time_point{};
  if (VERB > 2) std::cerr << "[TIMING] entering tdc_to_pep\n";

  if (is_decoy.empty()) {
    return {};
  }

  const double epsilon = 1e-20;

  // Fit against the score, or against the rank without scores (--rank-pep).
  const bool will_use_fit_xy = !scores.empty();

  // One decoy is added at the top of the list, as an anchor, in both
  // branches: it is the +1 of the q values (decoys + 1) / targets. The
  // fitted decoy rate of the best PSMs is then no smaller than one decoy in
  // the PSMs above them, and with PAVA the PEP of the first block is
  // min over cut-offs of (decoys + 1) / targets times oddsFactor, the q value
  // of the best target. The odds factor is that of the real counts, without
  // the anchor.
  std::vector<double> is_dec;
  std::vector<double> sc;
  is_dec.reserve(is_decoy.size() + 1);
  is_dec.push_back(1.0);
  is_dec.insert(is_dec.end(), is_decoy.begin(), is_decoy.end());
  if (will_use_fit_xy) {
    assert(scores.size() == is_decoy.size());
    // the anchor's score is just above the best observed score
    const auto mm = std::minmax_element(scores.begin(), scores.end());
    const double score_span = *mm.second - *mm.first;
    const double delta = std::max(score_span * 1e-6, 1e-12);
    sc.reserve(scores.size() + 1);
    sc.push_back(*mm.second + delta);
    sc.insert(sc.end(), scores.begin(), scores.end());
  }
  // without scores the input is sorted best first (Scores::calcPep,
  // PosteriorEstimator::estimateMonotonePEP), so the anchor is the top rank

  // With I-splines the decoy rate is kept at or above the first PAVA block
  // of the same labels (decoy_rate_floor): a smooth fit can drop below the
  // anchor's share at the top of the list, PAVA cannot.
  const double lo = use_ispline_
      ? std::min(std::max(epsilon, decoy_rate_floor(is_decoy, scores)), 1.0 - epsilon)
      : epsilon;

  // Fit decoy rate p(decoy | x)
  const std::vector<double> decoy_rate = will_use_fit_xy
      ? regressor_ptr_->fit_xy(sc, is_dec, /*clip_lo=*/lo, /*clip_hi=*/1.0 - epsilon)
      : regressor_ptr_->fit_y(is_dec,      /*clip_lo=*/lo, /*clip_hi=*/1.0 - epsilon);

  const size_t offset = 1u;  // the anchor
  std::vector<double> pep_iso(is_decoy.size());
  for (size_t i = 0; i < pep_iso.size(); ++i) {
    double p = decoy_rate[i + offset];
    double pep = oddsFactor * p / (1.0 - p);
    pep = std::max(0.0, std::min(1.0, pep));
    pep_iso[i] = pep;
  }

  if (print_timing) {
    const double duration = std::chrono::duration_cast<std::chrono::duration<double>>(clock_type::now() - start).count();
    std::cerr << "[TIMING] tdc_to_pep duration: " << duration << " seconds\n";
  }

  return pep_iso;
}
