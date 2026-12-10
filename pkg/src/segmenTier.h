#ifndef SEGMENTIER_H
#define SEGMENTIER_H

#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <string>

// Ties: two scores are treated as equal if they differ by less than
// TIE_TOL relative to their magnitude (at least 1). The two solvers
// sum the same terms in a different order, so exact ties in real
// arithmetic differ by rounding errors in floating point; with a
// tolerance both apply the "multi" rule to the same candidates.
const double TIE_TOL = 1e-9;
inline double tie_tol(double x) {
  return TIE_TOL * std::max(1.0, std::fabs(x));
}

// argument checks shared by calculateScore and calculateScoreViterbi;
// score must already be "icor" or "ccor" (ccls mapped to ccor)
void check_score_input(const Rcpp::NumericVector& seq, int L,
		       const std::string& score,
		       const Rcpp::NumericMatrix& csim,
		       const Rcpp::String& multi);

#endif
