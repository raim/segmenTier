#include <Rcpp.h>
#include <limits>
#include "segmenTier.h"
using namespace Rcpp;

// Viterbi (position-level) solver for segmenTier's recursion.
//
// All of segmenTier's scoring functions (icor, ccor, ccls) are sums of
// position scores, s(j,i,c) = sum_{k=j}^{i} sigma(k,c). Then the
// segment-level recursion of calculateScore(),
//
//   S(i,c) = max_{j <= i-m+1} [ max_{d!=c} S(j-1,d) + s(j,i,c) - M_c ],
//
// with minimal segment length m, which takes O(n^2 L) time or more,
// has the same values as a recursion over positions with m states per
// cluster: runs of length r = 1..m-1 (R_r), and S itself (length >= m):
//
//   R_1(i,c) = sigma(i,c) - M_c + max_{d!=c} S(i-1,d)
//   R_r(i,c) = sigma(i,c) + R_{r-1}(i-1,c)                 1 < r < m
//   S  (i,c) = sigma(i,c) + max( S(i-1,c), R_{m-1}(i-1,c) )    (m > 1)
//   S  (i,c) = sigma(i,c) + max( S(i-1,c), max_{d!=c} S(i-1,d) - M_c )
//                                                               (m = 1)
//
// The max over d!=c needs only the best and second-best entry of row
// i-1, so the whole pass is O(n L m). The legacy rule of versions
// <= 0.1.4 is m = 2, except that a first segment of length 1 already
// counts as complete. See viterbi_math.pdf, Prop. 1 and 2.
//
// The returned S and K equal those of calculateScore() (up to floating
// point rounding), so backtrace() is used unchanged. K(i,c) is the
// 1-based start of the segment ending at i in cluster c, and it is
// propagated along the run: staying in c keeps K(i-1,c), completing a
// run that started at i-m+1 sets K(i,c) = i-m+2.

//' segmenTier's dynamic programming routine as a Viterbi pass
//'
//' @details Computes the total score matrix \code{S(i,c)} and the
//' back-tracing matrix \code{K(i,c)} of \code{\link{calculateScore}},
//' but in \eqn{O(nL\,m)} instead of \eqn{O(n^2L^2)} time, for \eqn{n}
//' positions, \eqn{L} clusters and minimal segment length \eqn{m}
//' (\code{minlen}). This is exact for all scoring functions of
//' segmenTier ("icor", "ccor", "ccls"), since their segment scores are
//' sums of position scores: then the segment-level recursion is a
//' Viterbi recursion over positions, where a new segment pays the
//' penalty of its cluster, and \code{minlen} is handled by run-length
//' states (lengths \eqn{1, \dots, m-1} and \eqn{\geq m}) for each
//' cluster. The maximum over the previous cluster only needs the best
//' and the second-best score of the previous position.
//'
//' With \code{legacy=FALSE} (default) every segment must have at
//' least length \code{minlen}. With \code{legacy=TRUE} it reproduces
//' the recursion of versions <= 0.1.4: a minimal length of 2, except
//' for the first segment, which may have length 1. Arguments and
//' return value are as in \code{\link{calculateScore}}, which is kept
//' as the reference implementation (option \code{solver="recursion"}
//' of \code{\link{segmentClusters}}). \code{S} agrees up to floating
//' point rounding, since the sums are accumulated in a different
//' order. Both solvers therefore treat scores within a relative
//' tolerance of \eqn{10^{-9}} as ties when they choose \code{K} by the
//' \code{multi} rule, so that they choose the same start.
//' @inheritParams calculateScore
//' @return Returns the total score matrix \code{S(i,c)}, the
//' back-tracing matrix \code{K(i,c)}, and the cumulative scores
//' \code{S1(i,c)} of a first segment from 1 to \code{i}, as
//' \code{\link{calculateScore}}. \code{S(i,c)} is \code{-Inf} (and
//' \code{K(i,c)} is \code{NA}) where no segmentation of
//' \code{1..i} ends in cluster \code{c}.
//' @references Machne, Murray & Stadler (2017)
//'     <doi:10.1038/s41598-017-12401-8>
//' @export
// [[Rcpp::export]]
List calculateScoreViterbi(NumericVector seq, NumericVector C,
			   std::string score, NumericMatrix csim,
			   double M, double Mn,
			   String multi="max", int nuisance=0,
			   bool fixMn=true, int minlen=1, bool legacy=false) {

  const double NEGINF = -std::numeric_limits<double>::infinity();
  const int N = seq.length();
  const int L = C.length();

  if ( score=="ccls" ) score = "ccor";
  // scoring function, multi, dimensions (csim is accessed without
  // bounds checks) and NA in csim
  check_score_input(seq, L, score, csim, multi);
  if ( !legacy && minlen<1 ) stop("'minlen' must be >= 1");
  const bool isicor = score=="icor";
  const bool shorter = multi=="max"; // on ties take the later start

  NumericMatrix S(N,L);  // best score of 1..i, last segment complete
  NumericMatrix K(N,L);  // 1-based start of that last segment
  NumericMatrix S1(N,L); // s(1,i,c) - penalty of the first segment

  // penalties: pf for the first segment, ps for every later segment
  // fixMn=FALSE: behaviour of versions <= 0.1.4, where Mn is
  // only used for column 0, and only for the first segment
  std::vector<double> pf(L, M), ps(L, M);
  if ( fixMn ) {
    if ( nuisance>=0 && nuisance<L ) pf[nuisance] = ps[nuisance] = Mn;
  } else if ( L>0 ) pf[0] = Mn;

  // run-length states: R[r][c] is the best score of 1..i whose last
  // segment has cluster c and length exactly r+1, for r < R-1;
  // S(i,c) itself is the state "length >= Lm".
  // legacy: Lm = 2, but a first segment of length 1 already counts as
  // complete (it may precede another segment, and is stored in S)
  const int Lm = legacy ? 2 : minlen;
  const int nR = Lm-1; // number of incomplete run-length states
  // the nuisance cluster is exempt from minlen (gaps may be short)
  std::vector<int> Lmc(L, Lm);
  if ( !legacy && nuisance>=0 && nuisance<L ) Lmc[nuisance] = 1;
  std::vector< std::vector<double> > R(nR, std::vector<double>(L, NEGINF));
  std::vector< std::vector<double> > Rn = R;

  for ( int i=0; i<N; i++ ) {

    if ( i>0 && (i & 0xfff)==0 ) Rcpp::checkUserInterrupt();

    // best and second-best entry of row i-1, for max_{d!=c} S(i-1,d)
    double best = NEGINF, second = NEGINF;
    int ibest = -1;
    if ( i>0 ) 
      for ( int d=0; d<L; d++ ) {
	const double v = S(i-1,d);
	if ( v>best ) { second = best; best = v; ibest = d; }
	else if ( v>second ) second = v;
      }

    const int row = isicor ? i : (int)seq[i]-1;
    for ( int c=0; c<L; c++ ) {

      const double sig = csim(row, c);

      // first segment from position 1 to i
      S1(i,c) = (i==0 ? -pf[c] : S1(i-1,c)) + sig;

      // score of opening a new segment of c at i
      double open;
      if ( i==0 ) open = sig - pf[c];   // after the empty prefix
      else {
	const double pre = (c==ibest) ? second : best;
	open = pre==NEGINF ? NEGINF : sig - ps[c] + pre;
      }
      // the complete state from the previous position (stay in c)
      const double stay = i==0 ? NEGINF : S(i-1,c) + sig;

      if ( legacy ) {
	// legacy: the first segment of length 1 is complete; later
	// length-1 segments are not
	if ( i==0 ) {
	  S(i,c) = open; K(i,c) = 1;
	  Rn[0][c] = NEGINF;
	  continue;
	}
      }
      // a complete segment (length >= Lm) ending at i: extend one, or
      // complete the run of length Lm-1 that started at i-Lm+1;
      // ties as in calculateScore: "max" takes the later start
      // (shorter segment), "min" the earlier one
      // scores within the tie tolerance count as ties
      const int m = Lmc[c];
      const double cmp = m==1 ? open : (i==0 ? NEGINF : R[m-2][c] + sig);
      bool take;
      if ( cmp==NEGINF ) take = false;
      else if ( stay==NEGINF ) take = true;
      else {
	const double tol = tie_tol(std::max(cmp, stay));
	take = shorter ? cmp >= stay - tol : cmp > stay + tol;
      }
      S(i,c) = std::max(cmp, stay);
      if ( take ) K(i,c) = i - m + 2; // 1-based start i-m+1 +1
      else K(i,c) = (stay==NEGINF) ? NA_REAL : K(i-1,c);
      // incomplete runs: length 1 opens at i, length r+1 extends r
      if ( nR>0 ) {
	Rn[0][c] = (legacy && i==0) ? NEGINF : open;
	for ( int r=1; r<nR; r++ )
	  Rn[r][c] = i==0 ? NEGINF : R[r-1][c] + sig;
      }
    }
    R.swap(Rn);
  }
  return Rcpp::List::create(Rcpp::Named("S1") = S1, /* scoring fnc s(0,i,c)*/
			    Rcpp::Named("S") = S,   /* scoring mat S(i,c) */
			    Rcpp::Named("K") = K);  /* back-tracing matrix */
}
