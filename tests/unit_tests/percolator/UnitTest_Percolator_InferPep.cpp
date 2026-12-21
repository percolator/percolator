#include <gtest/gtest.h>
#include <algorithm>
#include <iostream> // for std::cerr, std::endl
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#include <vector>
#include <tuple>
#include <string>

#include "IsotonicPEP.h"          // your class (InferPEP)
#include "MonotoneRegressor.h"    // RegressorType, MonotoneParams factory
#include "PosteriorEstimator.h"   // getQValues, for the q values

namespace {

// Generate synthetic data as specified:
// - Top 1000 highest scores: all targets (non-decoy)
// - Next 1000: decoy prob ramps linearly 0 -> 0.5
// - Last 1000: decoy prob = 0.5
struct SynthData {
  std::vector<double> scores;   // larger is better (descending order)
  std::vector<double> is_decoy; // 1 for decoy, 0 for target
};

SynthData make_synth_data(unsigned seed = 1337) {
  const int n_block = 1000;
  const int N = 3 * n_block;

  // Scores: strictly decreasing, top are best
  std::vector<double> scores(N);
  for (int i = 0; i < N; ++i) scores[i] = double(N - i);

  std::mt19937 rng(seed);
  std::vector<double> is_decoy; is_decoy.reserve(N);

  // Block 1: prob=0 (all targets)
  for (int i = 0; i < n_block; ++i) is_decoy.push_back(0.0);

  // Block 2: prob ramps 0 -> 0.5
  for (int i = 0; i < n_block; ++i) {
    double p = 0.5 * (double(i) / (n_block - 1));
    std::bernoulli_distribution bern(p);
    is_decoy.push_back(bern(rng) ? 1.0 : 0.0);
  }

  // Block 3: prob = 0.5
  std::bernoulli_distribution bern_half(0.5);
  for (int i = 0; i < n_block; ++i)
    is_decoy.push_back(bern_half(rng) ? 1.0 : 0.0);

  return {scores, is_decoy};
}

SynthData make_sparse_top_decoy_data(unsigned seed = 2025) {
  const int n_top = 400;
  const int n_ramp = 1200;
  const int n_tail = 1200;
  const int N = n_top + n_ramp + n_tail;

  std::vector<double> scores(N);
  for (int i = 0; i < N; ++i) scores[i] = double(N - i);

  std::mt19937 rng(seed);
  std::vector<double> is_decoy; is_decoy.reserve(N);

  for (int i = 0; i < n_top; ++i) is_decoy.push_back(0.0);

  for (int i = 0; i < n_ramp; ++i) {
    double p = 0.20 * (double(i) / std::max(1, n_ramp - 1));
    std::bernoulli_distribution bern(p);
    is_decoy.push_back(bern(rng) ? 1.0 : 0.0);
  }

  std::bernoulli_distribution bern_tail(0.5);
  for (int i = 0; i < n_tail; ++i) {
    is_decoy.push_back(bern_tail(rng) ? 1.0 : 0.0);
  }

  return {scores, is_decoy};
}

// Given pep[i] for i=0..M-1 (aligned with scores/is_decoy),
// evaluate calibration at each prefix i where the i-th item is a TARGET:
//   fdr_hat(i)  = (# decoys up to i) / (# targets up to i)
//   pep_mean(i) = (sum of pep_j for targets j <= i) / (# targets up to i)
// We assert relative deviation <= rel_tol after a warmup (to reduce noise).
void check_calibration_q(const std::vector<double>& pep,
                         const std::vector<double>& is_decoy,
                         double rel_tol = 0.20)
{
  const size_t N = pep.size();

  // prefix counts
  std::vector<int> D(N,0), T(N,0);
  for (size_t i=0;i<N;++i) {
    D[i] = (i?D[i-1]:0) + (is_decoy[i] > 0.5 ? 1:0);
    T[i] = (i?T[i-1]:0) + (is_decoy[i] > 0.5 ? 0:1);
  }

  // raw fdrs with +0.5 offset
  std::vector<double> fdr(N,0.0);
  for (size_t i=0;i<N;++i) {
    fdr[i] = (T[i]>0) ? ( (double)D[i] + 0.5 ) / (double)T[i] : 0.0;
    if (fdr[i] > 1.0) fdr[i] = 1.0;
  }

  // backward smoothing into q-values
  std::vector<double> q(N,1.0);
  double run_min = 1.0;
  for (ptrdiff_t i=(ptrdiff_t)N-1; i>=0; --i) {
    run_min = std::min(run_min, fdr[(size_t)i]);
    q[(size_t)i] = run_min;
  }

  // compare mean PEP vs q
  constexpr int kWarmupTargets = 25;
  constexpr double kAbsTol = 2e-3;

  int targets=0; double pep_sum=0.0;
  for (size_t i=0;i<N;++i) {
    if (is_decoy[i] > 0.5) continue;
    pep_sum += pep[i];
    targets++;

    if (targets < kWarmupTargets) {
      continue;
    }

    double pep_mean = pep_sum / (double)targets;
    double qi = q[i];
    double denom = std::max(1e-6, std::min(pep_mean,qi));
    double rel_err = std::abs(pep_mean - qi)/denom;
    double abs_err = std::abs(pep_mean - qi);
    ASSERT_TRUE(rel_err < rel_tol || abs_err < kAbsTol)
        << "Poor calibration at index " << i
        << " pep_mean=" << pep_mean
        << " vs q[i]=" << qi
        << " rel_err=" << rel_err
        << " abs_err=" << abs_err;
  }

  EXPECT_NEAR(q.back(),
              pep_sum/std::max(1,targets),
              0.15); // soft tail check
}
} // namespace

// ------------------------------------------------------------------
// Parameterization: (use_ispline, use_fit_xy)
//   false = PAVA, true = ISPLINE
//   false = fit_y, true = fit_xy
// ------------------------------------------------------------------
class TdcToPepCalibrationTest
    : public ::testing::TestWithParam<std::tuple<bool, bool>> {};

// Custom parameter name generator for friendly test names
static std::string ParamNameGen(
    const ::testing::TestParamInfo<std::tuple<bool, bool>>& info) {
  const auto [use_ispline, use_fit_xy] = info.param;
  const char* reg = use_ispline ? "ISpline" : "Pava";
  const char* fit = use_fit_xy   ? "FitXY"   : "FitY";
  return std::string(reg) + "_" + fit;
}

INSTANTIATE_TEST_SUITE_P(
    AllMonoRegressors,
    TdcToPepCalibrationTest,
    ::testing::Combine(::testing::Bool(), ::testing::Bool()),
    ParamNameGen);

// --- Tests ---------------------------------------------------------

TEST_P(TdcToPepCalibrationTest, SyntheticRamp_CalibratedPEPs) {
  // 1) Synthesize
  auto data = make_synth_data(/*seed=*/1337);
  auto [use_ispline, use_fit_xy] = GetParam();
  InferPEP infer(use_ispline);

  // 2) Fit using chosen method

  std::vector<double> pep;
  if (use_fit_xy) {
    pep = infer.tdc_to_pep(data.is_decoy, data.scores);
  } else {
    pep = infer.tdc_to_pep(data.is_decoy);
  }

  // 4) Compare cumulative mean PEP among targets vs TDC FDR
  check_calibration_q(pep, data.is_decoy, /*rel_tol=*/3.0); // tighten as needed
}

TEST_P(TdcToPepCalibrationTest, GetParam_Sane_AfterFit) {
  auto data = make_synth_data(/*seed=*/42);
  auto [use_ispline, use_fit_xy] = GetParam();
  InferPEP infer(use_ispline);

  if (use_fit_xy) {
    infer.tdc_to_pep(data.is_decoy, data.scores);
  } else {
    infer.tdc_to_pep(data.is_decoy);
  }

  // Smoke: model remains usable
  auto pep = infer.tdc_to_pep(data.is_decoy, data.scores);
}

TEST_P(TdcToPepCalibrationTest, SparseHighScoreDecoys_DoNotForceLargeTailFloor) {
  auto data = make_sparse_top_decoy_data();
  auto [use_ispline, use_fit_xy] = GetParam();
  InferPEP infer(use_ispline);

  std::vector<double> pep = use_fit_xy
      ? infer.tdc_to_pep(data.is_decoy, data.scores)
      : infer.tdc_to_pep(data.is_decoy);

  double top_target_sum = 0.0;
  int top_target_count = 0;
  for (size_t i = 0; i < pep.size() && top_target_count < 100; ++i) {
    if (data.is_decoy[i] > 0.5) continue;
    top_target_sum += pep[i];
    ++top_target_count;
  }

  ASSERT_EQ(top_target_count, 100);
  EXPECT_LT(top_target_sum / top_target_count, 0.05);
}

// PAVA with tied x: observations with the same x are one block, so they
// get the same fitted value whatever their order in the input. They used
// to be fed one by one, in input order, and a run of equal x was split
// where its y values happened to be ordered.
TEST(PavaTiesTest, EqualXGetsOneValue) {
  auto pava = make_monotone_regressor(RegressorType::PAVA);
  // decreasing in x (the default): three observations at x = 3 with mean
  // 1/3, two at x = 2 with mean 1/2, one at x = 1
  const std::vector<double> x = {3.0, 3.0, 3.0, 2.0, 2.0, 1.0};
  const std::vector<double> y = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  const std::vector<double> fit = pava->fit_xy(x, y);
  ASSERT_EQ(6u, fit.size());
  // fed one by one this gave 0, 0.5, 0.5, 0.5, 0.5, 1
  const std::vector<double> expected = {1.0 / 3, 1.0 / 3, 1.0 / 3,
                                        0.5, 0.5, 1.0};
  for (size_t i = 0; i < fit.size(); ++i) {
    EXPECT_DOUBLE_EQ(expected[i], fit[i]) << "observation " << i;
  }

  // a tie block that violates the order is merged with its neighbour as a
  // whole, weighted by its size: (1 + 1 + 0) at x = 3 and (0) at x = 2
  const std::vector<double> fit2 =
      pava->fit_xy({3.0, 3.0, 3.0, 2.0, 1.0}, {1.0, 1.0, 0.0, 0.0, 1.0});
  for (size_t i = 0; i < 4; ++i) {
    EXPECT_DOUBLE_EQ(0.5, fit2[i]) << "observation " << i;
  }
  EXPECT_DOUBLE_EQ(1.0, fit2[4]);
}

TEST(PavaTiesTest, FitDoesNotDependOnTheOrderOfTiedObservations) {
  std::mt19937 rng(7);
  const int n = 2000;
  // scores on a coarse grid, so that most of them are tied; decoys are
  // more likely at low scores
  std::vector<double> x(n), y(n);
  for (int i = 0; i < n; ++i) {
    const int level = static_cast<int>(rng() % 40);
    x[i] = 0.25 * level;
    y[i] = (rng() % 80) < static_cast<unsigned>(40 - level) ? 1.0 : 0.0;
  }
  auto pava = make_monotone_regressor(RegressorType::PAVA);
  const std::vector<double> fit = pava->fit_xy(x, y);
  // equal x, equal fit; and the fit does not increase with x
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](int a, int b) { return x[a] > x[b]; });
  int distinct = 1;
  for (int k = 1; k < n; ++k) {
    if (x[order[k]] == x[order[k - 1]]) {
      EXPECT_EQ(fit[order[k - 1]], fit[order[k]]) << "x " << x[order[k]];
    } else {
      EXPECT_LE(fit[order[k - 1]], fit[order[k]]) << "x " << x[order[k]];
      ++distinct;
    }
  }
  EXPECT_EQ(40, distinct);
  // the fit keeps the sum of y
  EXPECT_NEAR(std::accumulate(y.begin(), y.end(), 0.0),
              std::accumulate(fit.begin(), fit.end(), 0.0), 1e-9);
  // another input order of the same observations gives the same fit
  std::vector<int> perm(n);
  std::iota(perm.begin(), perm.end(), 0);
  std::shuffle(perm.begin(), perm.end(), rng);
  std::vector<double> xp(n), yp(n);
  for (int i = 0; i < n; ++i) {
    xp[i] = x[perm[i]];
    yp[i] = y[perm[i]];
  }
  const std::vector<double> fitp = pava->fit_xy(xp, yp);
  for (int i = 0; i < n; ++i) {
    EXPECT_EQ(fit[perm[i]], fitp[i]) << "observation " << perm[i];
  }
}

// Without ties the fit is what it was: that of the y values in the order
// of x, one block per observation.
TEST(PavaTiesTest, DistinctXIsTheFitOfTheSortedValues) {
  std::mt19937 rng(11);
  const int n = 500;
  std::vector<double> x(n), y(n);
  for (int i = 0; i < n; ++i) {
    x[i] = n - i;  // descending, distinct
    y[i] = (rng() % n) < static_cast<unsigned>(i) ? 1.0 : 0.0;
  }
  auto pava = make_monotone_regressor(RegressorType::PAVA);
  EXPECT_EQ(pava->fit_y(y), pava->fit_xy(x, y));
}

// --tdc-pep --pava-pep: PSMs with the same score get the same PEP.
TEST(PavaTiesTest, TdcPepsOfEqualScoresAreEqual) {
  std::mt19937 rng(3);
  const int n = 3000;
  std::vector<double> scores(n), is_decoy(n);
  for (int i = 0; i < n; ++i) {
    const int level = 60 - i / 50;  // 50 PSMs per score, best first
    scores[i] = 0.5 * level;
    is_decoy[i] = (rng() % 120) < static_cast<unsigned>(60 - level) ? 1.0
                                                                     : 0.0;
  }
  InferPEP infer(/*use_ispline=*/false);
  const std::vector<double> pep = infer.tdc_to_pep(is_decoy, scores);
  ASSERT_EQ(static_cast<size_t>(n), pep.size());
  for (int i = 1; i < n; ++i) {
    if (scores[i] == scores[i - 1]) {
      EXPECT_EQ(pep[i - 1], pep[i]) << "PSM " << i;
    } else {
      EXPECT_LE(pep[i - 1], pep[i]) << "PSM " << i;
    }
  }
}

// --- The decoy anchor of tdc_to_pep -------------------------------------
//
// tdc_to_pep adds one decoy above the best PSM, the +1 of the q values
// (decoys + 1) / targets. With PAVA the first block of the fitted decoy rate
// is then the smallest mean of a prefix that includes the anchor,
// (d_k + 1) / (t_k + d_k + 1), and its odds are (d_k + 1) / t_k: the PEP of
// the first block is the q value of the best target, as Percolator and
// qvality calculate it (FdrWalk), times the odds factor.

namespace {

// A concatenated search, best first: decoys get more likely down the list.
// With tiesAtTop the first 30 PSMs share three scores, targets and decoys
// mixed.
SynthData make_tdc_list(unsigned seed, int n, bool tiesAtTop) {
  std::mt19937 rng(seed);
  SynthData data;
  for (int i = 0; i < n; ++i) {
    const double level = tiesAtTop && i < 30 ? 3.0 * n - 10.0 * (i / 10)
                                             : static_cast<double>(n - i);
    data.scores.push_back(level);
    std::bernoulli_distribution decoy(0.5 * i / n + (i < 30 ? 0.1 : 0.0));
    data.is_decoy.push_back(decoy(rng) ? 1.0 : 0.0);
  }
  return data;
}

// the q value of the best target, from the code behind the reported q values
double qOfBestTarget(const SynthData& data, double nullTargetWinProb) {
  std::vector<std::pair<double, bool> > combined;
  for (size_t i = 0; i < data.scores.size(); ++i) {
    combined.emplace_back(data.scores[i], data.is_decoy[i] < 0.5);
  }
  std::vector<double> q;
  PosteriorEstimator::getQValues(1.0, combined, q, false, nullTargetWinProb);
  return q.front();
}

// min over cut-offs at the ends of tie groups of (decoys + 1) / targets
double minDecoysPlusOneOverTargets(const SynthData& data) {
  double best = std::numeric_limits<double>::infinity();
  int t = 0, d = 0;
  const size_t n = data.scores.size();
  for (size_t i = 0; i < n; ++i) {
    (data.is_decoy[i] > 0.5 ? d : t) += 1;
    const bool groupEnd = i + 1 == n || data.scores[i + 1] != data.scores[i];
    if (groupEnd && t > 0) best = std::min(best, (d + 1.0) / t);
  }
  return best;
}

}  // namespace

TEST(TdcPepAnchorTest, FirstPavaBlockIsTheQValueOfTheBestTarget) {
  for (unsigned seed : {1u, 2u, 3u, 4u, 5u}) {
    for (bool tiesAtTop : {false, true}) {
      const SynthData data = make_tdc_list(seed, 2000, tiesAtTop);
      const double q = qOfBestTarget(data, 0.5);
      ASSERT_NEAR(minDecoysPlusOneOverTargets(data), q, 1e-12 * q);
      InferPEP infer(/*use_ispline=*/false);
      const std::vector<double> pep = infer.tdc_to_pep(data.is_decoy,
                                                       data.scores);
      // the first PSM is in the first block, targets and decoys alike
      EXPECT_NEAR(q, pep.front(), 1e-12 * q)
          << "seed " << seed << " ties " << tiesAtTop;
      // the rank branch has no ties to pool, so only without them
      if (!tiesAtTop) {
        const std::vector<double> rankPep = infer.tdc_to_pep(data.is_decoy);
        EXPECT_NEAR(q, rankPep.front(), 1e-12 * q) << "seed " << seed;
      }
    }
  }
}

// RESET: each decoy stands for two incorrect targets, in the q values
// (nullTargetWinProb 2/3) and in the odds factor of the PEPs.
TEST(TdcPepAnchorTest, FirstPavaBlockWithTwoTargetsPerDecoy) {
  const SynthData data = make_tdc_list(11, 3000, false);
  const double q = qOfBestTarget(data, 2.0 / 3.0);
  ASSERT_NEAR(2.0 * minDecoysPlusOneOverTargets(data), q, 1e-12 * q);
  InferPEP infer(/*use_ispline=*/false);
  const std::vector<double> pep =
      infer.tdc_to_pep(data.is_decoy, data.scores, /*oddsFactor=*/2.0);
  EXPECT_NEAR(q, pep.front(), 1e-12 * q);
}

TEST(TdcPepAnchorTest, EdgeCases) {
  for (bool ispline : {false, true}) {
    SCOPED_TRACE(ispline ? "I-spline" : "PAVA");
    InferPEP infer(ispline);
    // no PSMs
    EXPECT_TRUE(infer.tdc_to_pep({}).empty());
    EXPECT_TRUE(infer.tdc_to_pep({}, {}).empty());
    // a single target or decoy: the anchor and the PSM, one decoy in two
    for (double label : {0.0, 1.0}) {
      for (bool withScores : {false, true}) {
        const std::vector<double> pep =
            withScores ? infer.tdc_to_pep({label}, {5.0})
                       : infer.tdc_to_pep({label});
        ASSERT_EQ(1u, pep.size());
        EXPECT_GE(pep[0], 0.0);
        EXPECT_LE(pep[0], 1.0);
        if (!ispline) {
          EXPECT_DOUBLE_EQ(1.0, pep[0]);
        }
      }
    }
    // only decoys: PEP 1
    const std::vector<double> decoys(20, 1.0);
    std::vector<double> scores(20);
    for (int i = 0; i < 20; ++i) scores[i] = 20.0 - i;
    for (double pep : infer.tdc_to_pep(decoys, scores)) {
      EXPECT_DOUBLE_EQ(1.0, pep);
    }
    // only targets: the anchor is the only decoy. PAVA gives every target
    // 1 / n, the q value (0 + 1) / n of the last cut-off; before, PEP 1e-20.
    const std::vector<double> targets(50, 0.0);
    std::vector<double> tscores(50);
    for (int i = 0; i < 50; ++i) tscores[i] = 50.0 - i;
    for (bool withScores : {false, true}) {
      const std::vector<double> pep = withScores
                                          ? infer.tdc_to_pep(targets, tscores)
                                          : infer.tdc_to_pep(targets);
      ASSERT_EQ(50u, pep.size());
      for (double v : pep) {
        EXPECT_GE(v, 1e-4);
        EXPECT_LE(v, 1.0);
        if (!ispline) {
          EXPECT_NEAR(1.0 / 50, v, 1e-12);
        }
      }
    }
  }
}

// With PAVA the fit at a PSM is max over blocks starting at or above it of
// min over their ends of the mean label. The anchor adds one more start, so
// no PEP decreases, and below the first block (the anchor and the prefix
// with the smallest mean) the fit is the one without the anchor.
TEST(TdcPepAnchorTest, OnlyTheFirstPavaBlockChanges) {
  const SynthData data = make_tdc_list(21, 2000, false);
  InferPEP infer(/*use_ispline=*/false);
  const std::vector<double> pep = infer.tdc_to_pep(data.is_decoy,
                                                   data.scores);
  // the fit without the anchor, from the regressor directly
  auto pava = make_monotone_regressor(RegressorType::PAVA);
  const std::vector<double> p0 =
      pava->fit_xy(data.scores, data.is_decoy, 1e-20, 1.0 - 1e-20);
  size_t firstBlockEnd = 1;
  while (firstBlockEnd < pep.size() &&
         pep[firstBlockEnd] == pep[firstBlockEnd - 1]) {
    ++firstBlockEnd;
  }
  ASSERT_LT(firstBlockEnd, pep.size());
  for (size_t i = 0; i < firstBlockEnd; ++i) {
    EXPECT_GE(pep[i], p0[i] / (1.0 - p0[i])) << "PSM " << i;
  }
  for (size_t i = firstBlockEnd; i < pep.size(); ++i) {
    EXPECT_DOUBLE_EQ(std::min(1.0, p0[i] / (1.0 - p0[i])), pep[i])
        << "PSM " << i;
  }
}

// --- The floor of the I-spline fits ------------------------------------
//
// PAVA does not go below the value of its first block: the smallest q value
// plus the pseudocount in q_to_pep and qns_to_pep, and the q value of the
// best target in tdc_to_pep. A smooth I-spline fit can, at the top of the
// list, where there are few decoys. The I-spline fits are therefore kept at
// or above the smallest q value (q_to_pep, qns_to_pep) and the first PAVA
// block of the decoy rate (tdc_to_pep).

namespace {

// best first: nClean targets, then a decoy rate that rises linearly from 0
// to 0.5 over nRamp PSMs, then nTail PSMs at 0.5
SynthData make_clean_top_list(unsigned seed, int nClean, int nRamp, int nTail) {
  std::mt19937 rng(seed);
  SynthData data;
  const int n = nClean + nRamp + nTail;
  for (int i = 0; i < n; ++i) {
    double p = 0.5;
    if (i < nClean) {
      p = 0.0;
    } else if (i < nClean + nRamp) {
      p = 0.5 * (i - nClean) / nRamp;
    }
    std::bernoulli_distribution decoy(p);
    data.is_decoy.push_back(decoy(rng) ? 1.0 : 0.0);
    data.scores.push_back(static_cast<double>(n - i));
  }
  return data;
}

// the q values and scores of the targets, best first
void targetQValues(const SynthData& data, std::vector<double>& q,
                   std::vector<double>& scores) {
  std::vector<std::pair<double, bool> > combined;
  for (size_t i = 0; i < data.scores.size(); ++i) {
    combined.emplace_back(data.scores[i], data.is_decoy[i] < 0.5);
  }
  PosteriorEstimator::getQValues(1.0, combined, q, false, 0.5);
  scores.clear();
  for (size_t i = 0; i < data.scores.size(); ++i) {
    if (data.is_decoy[i] < 0.5) scores.push_back(data.scores[i]);
  }
}

struct CleanTopCase {
  int nClean, nRamp, nTail;
};

// lists where the I-spline fits went below the floor before it was added
const CleanTopCase kCleanTopCases[] = {{5000, 200, 3000},
                                       {2000, 500, 2000},
                                       {0, 2000, 2000}};

}  // namespace

TEST(PepFloorTest, QToPepIsNotBelowTheSmallestQValue) {
  for (bool ispline : {false, true}) {
    for (const CleanTopCase& c : kCleanTopCases) {
      for (unsigned seed : {1u, 2u, 3u}) {
        SCOPED_TRACE(::testing::Message()
                     << (ispline ? "I-spline" : "PAVA") << " " << c.nClean
                     << " " << c.nRamp << " " << c.nTail << " seed " << seed);
        const SynthData data =
            make_clean_top_list(seed, c.nClean, c.nRamp, c.nTail);
        std::vector<double> q, scores;
        targetQValues(data, q, scores);
        const double qMin = q.front();
        InferPEP infer(ispline);
        const std::vector<double> byRank = infer.q_to_pep(q);
        const std::vector<double> byScore = infer.qns_to_pep(q, scores);
        ASSERT_EQ(q.size(), byRank.size());
        ASSERT_EQ(q.size(), byScore.size());
        for (size_t i = 0; i < q.size(); ++i) {
          ASSERT_GE(byRank[i], qMin * (1.0 - 1e-12)) << "target " << i;
          ASSERT_GE(byScore[i], qMin * (1.0 - 1e-12)) << "target " << i;
          if (i > 0) {
            ASSERT_GE(byRank[i], byRank[i - 1]) << "target " << i;
            ASSERT_GE(byScore[i], byScore[i - 1]) << "target " << i;
          }
        }
      }
    }
  }
}

TEST(PepFloorTest, TdcPepIsNotBelowTheQValueOfTheBestTarget) {
  for (bool ispline : {false, true}) {
    for (const CleanTopCase& c : kCleanTopCases) {
      for (unsigned seed : {1u, 2u, 3u}) {
        SCOPED_TRACE(::testing::Message()
                     << (ispline ? "I-spline" : "PAVA") << " " << c.nClean
                     << " " << c.nRamp << " " << c.nTail << " seed " << seed);
        const SynthData data =
            make_clean_top_list(seed, c.nClean, c.nRamp, c.nTail);
        InferPEP infer(ispline);
        for (double oddsFactor : {1.0, 2.0}) {
          // the q value of the best target, with one or two incorrect
          // targets per decoy
          const double q = qOfBestTarget(
              data, oddsFactor == 1.0 ? 0.5 : 2.0 / 3.0);
          const double floor = std::min(1.0, q) * (1.0 - 1e-12);
          const std::vector<double> byScore =
              infer.tdc_to_pep(data.is_decoy, data.scores, oddsFactor);
          const std::vector<double> byRank =
              infer.tdc_to_pep(data.is_decoy, {}, oddsFactor);
          for (size_t i = 0; i < data.is_decoy.size(); ++i) {
            ASSERT_GE(byScore[i], floor) << "odds " << oddsFactor << " PSM " << i;
            ASSERT_GE(byRank[i], floor) << "odds " << oddsFactor << " PSM " << i;
          }
        }
      }
    }
  }
}

// With tied scores the first PAVA block ends at the end of a tie group, and
// so does the floor of the I-spline fit. Here PSMs 4995 to 5004 share a
// score, five targets and then five decoys, after 4995 targets: the q value
// of the best target is 1 / 4995, not the 1 / 5000 of the cut-off between
// the tied targets and decoys.
TEST(PepFloorTest, TdcPepFloorEndsAtATieGroup) {
  for (unsigned seed : {1u, 2u, 3u}) {
    SynthData data = make_clean_top_list(seed, 5000, 200, 3000);
    for (size_t i = 4995; i < 5005; ++i) {
      data.scores[i] = data.scores[4995];
      data.is_decoy[i] = i < 5000 ? 0.0 : 1.0;
    }
    const double q = qOfBestTarget(data, 0.5);
    ASSERT_NEAR(1.0 / 4995, q, 1e-12 * q);
    for (bool ispline : {false, true}) {
      InferPEP infer(ispline);
      const std::vector<double> pep = infer.tdc_to_pep(data.is_decoy,
                                                       data.scores);
      for (double v : pep) {
        ASSERT_GE(v, q * (1.0 - 1e-12))
            << (ispline ? "I-spline" : "PAVA") << " seed " << seed;
      }
    }
  }
}
