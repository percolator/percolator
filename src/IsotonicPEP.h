#ifndef ISOTONIC_REGRESSION_H_
#define ISOTONIC_REGRESSION_H_

#include <chrono>
#include <iostream> // for std::cerr, std::endl
#include <memory>   // for std::unique_ptr, std::make_unique
#include <algorithm>
#include <cmath>
#include "MonotoneRegressor.h"

class MonotoneRegressor;

class InferPEP {
    public:
        InferPEP(bool use_ispline);
    
        // PEPs from the target q values, by rank (q_to_pep) or by score
        // (qns_to_pep). With I-splines no PEP is below the smallest q value,
        // the lowest local FDR the decoys support; PAVA never goes below it.
        std::vector<double> q_to_pep(const std::vector<double>& q_values);
        std::vector<double> qns_to_pep(const std::vector<double>& q_values, const std::vector<double>& scores);
        // PEP = oddsFactor * p / (1 - p) for the fitted decoy rate p, clamped
        // to [0, 1]; oddsFactor corrects for unequal null sizes (mix-max).
        // The fit includes one decoy above the best PSM, the +1 of the q
        // values; without scores, is_decoy must be sorted best first. With
        // I-splines p is no smaller than the first PAVA block of the same
        // labels, so that no PEP is below oddsFactor * min over cut-offs of
        // (decoys + 1) / targets, the q value of the best target.
        std::vector<double> tdc_to_pep(const std::vector<double>& is_decoy, const std::vector<double>& scores = {},
                                       double oddsFactor = 1.0);

        double interpolate(const double q_value, const double q1, const double q2, const double pep1, const double pep2) const {
            if (std::abs(q2 - q1) <= 1e-12) {
                return std::max(0.0, std::min(1.0, pep2));
            }
            double interp_pep = pep1 + (q_value - q1) * (pep2 - pep1) / (q2 - q1);
            return std::max(0.0, std::min(1.0, interp_pep));
        }
        
    private:
        std::unique_ptr<MonotoneRegressor> regressor_ptr_;
        bool use_ispline_;
        std::vector<double> qs;
        // std::vector<double> pep_iso;
    };

    #endif /* ISOTONICPEP_H_ */
