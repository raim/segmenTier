#include <Rcpp.h>
#include <limits>
#include "segmenTier.h"
using namespace Rcpp;


/// INDIVIDUAL SCORING FUNCTIONS
// only scorecls_c is actually used in algorithm, others for testing

// define function pointer to switch scoring function
typedef double (*scorefun)(int k, int j, int c, NumericVector seq,
			   double M, NumericMatrix csim);

// s(i, j, C) = -M + sum_{k=i}^j( \sigma(x_k, C)  )
// [[Rcpp::export]]
double icor(int k, int j, int c, NumericVector seq,
	    double M, NumericMatrix csim) {
  
  // sum of similarities of positions i:j to cluster c
  // where k is the running index from k=i to k<=j
  // TODO: see https://akhikolla.github.io./packages-folders/segmenTier.html
  // -> convert k and c to unsigned int?
  double scr = -M;
  for ( ; k <= j; k++ ) 
    scr += csim( k, c ); 
  return scr;
}

// s(i, j, C) = -M + sum_{k=i}^j( \Delta(C_k, C)  )
// note that the simplest scoring function `ccls' is reflected by
// a similarity matrix `csim' where only the diagonal is 1 and the
// rest is 0
// [[Rcpp::export]]
double ccor(int k, int j, int c, NumericVector seq,
	    double M, NumericMatrix csim) {

  // sum of similarities of clusters at positions i:j to cluster c
  // where k is the running index from k=i to k<=j
  // TODO: see https://akhikolla.github.io./packages-folders/segmenTier.html
  // -> convert seq(k)-1 and c to unsigned int?
  double scr = -M;
  for ( ; k <= j; k++ ) 
    scr += csim( seq( k )-1, c );  // TODO: in segmentClusters, don't decrease seqr
  return scr;
}

// handles the switch between scoring functions, based on the
// string passed to \code{\link{calculateScoring}}.
XPtr<scorefun> getScorefun(std::string fstr) {
    if (fstr == "icor")
        return(XPtr<scorefun>(new scorefun(&icor)));
    else if (fstr == "ccor")
        return(XPtr<scorefun>(new scorefun(&ccor)));
    else
        return XPtr<scorefun>(R_NilValue); // runtime error as NULL no XPtr
}






// argument checks shared with calculateScoreViterbi, see segmenTier.h
void check_score_input(const NumericVector& seq, int L,
		       const std::string& score, const NumericMatrix& csim,
		       const String& multi) {
  const int N = seq.length();
  if ( score!="icor" && score!="ccor" )
    stop("unknown scoring function '%s'", score);
  if ( multi!="max" && multi!="min" )
    stop("'multi' must be \"max\" or \"min\"");
  if ( score=="icor" ) {
    if ( csim.nrow()<N || csim.ncol()<L )
      stop("'csim' must have at least length(seq) rows and length(C) columns");
    for ( int c=0; c<L; c++ )
      for ( int i=0; i<N; i++ )
	if ( !R_finite(csim(i,c)) )
	  stop("'csim' has NA or infinite values");
  } else {
    if ( csim.ncol()<L )
      stop("'csim' must have at least length(C) columns");
    for ( int i=0; i<N; i++ )
      if ( !(seq[i]>=1 && seq[i]<=csim.nrow()) )
	stop("'seq' must contain cluster indices 1..nrow(csim)");
    for ( int c=0; c<L; c++ )
      for ( int r=0; r<csim.nrow(); r++ )
	if ( !R_finite(csim(r,c)) )
	  stop("'csim' has NA or infinite values");
  }
}

// Segment-level recursion with a minimal length for every segment:
// S(i,c) = max_{j <= i-minlen+1} [ P(j-1,c) + s(j,i,c) - M_c ],
// with P(-1,c) = 0 (empty prefix) and P(j-1,c) = max_{d!=c} S(j-1,d).
// S(i,c) = -Inf if no segmentation of 1..i ends in a segment of c.
// Used by calculateScore(legacy=FALSE), as the O(n^2 L) reference for
// calculateScoreViterbi().
List calculateScoreMinlen(NumericVector seq, NumericVector C,
			  std::string score, NumericMatrix csim,
			  double M, double Mn, String multi, int nuisance,
			  bool fixMn, int minlen) {

  const double NEGINF = -std::numeric_limits<double>::infinity();
  const int N = seq.length();
  const int L = C.length();
  if ( minlen<1 ) stop("'minlen' must be >= 1");
  if ( score=="ccls" ) score = "ccor";
  check_score_input(seq, L, score, csim, multi);
  const bool isicor = score=="icor";
  const bool shorter = multi=="max";

  NumericMatrix S(N,L), K(N,L), S1(N,L);
  std::fill( S.begin(), S.end(), NEGINF );
  std::fill( K.begin(), K.end(), NA_REAL );

  // penalties of the first (pf) and all later (ps) segments
  std::vector<double> pf(L, M), ps(L, M);
  if ( fixMn ) {
    if ( nuisance>=0 && nuisance<L ) pf[nuisance] = ps[nuisance] = Mn;
  } else if ( L>0 ) pf[0] = Mn;

  // cumulative position scores, S1(i,c) = s(1,i,c) - pf[c]
  for ( int c=0; c<L; c++ ) 
    for ( int i=0; i<N; i++ ) {
      const int row = isicor ? i : (int)seq[i]-1;
      S1(i,c) = (i==0 ? -pf[c] : S1(i-1,c)) + csim(row, c);
    }

  // best and second-best of each row, and the best column
  std::vector<double> best(N, NEGINF), second(N, NEGINF);
  std::vector<int> ibest(N, -1);

  std::vector<double> v(N);
  for ( int i=0; i<N; i++ ) {
    if ( (i & 0xff)==0 ) Rcpp::checkUserInterrupt();
    for ( int c=0; c<L; c++ ) {
      // scores of all allowed starts j, and their maximum
      // the nuisance cluster is exempt from minlen (gaps may be short)
      const int jmax = i - (c==nuisance ? 1 : minlen) + 1;
      double mx = NEGINF;
      for ( int j=0; j<=jmax; j++ ) {
	if ( j==0 ) v[j] = S1(i,c);
	else {
	  const double pre = (c==ibest[j-1]) ? second[j-1] : best[j-1];
	  v[j] = pre==NEGINF ? NEGINF : pre + S1(i,c) - S1(j-1,c) - ps[c];
	}
	if ( v[j]>mx ) mx = v[j];
      }
      S(i,c) = mx;
      if ( mx==NEGINF ) continue; // K stays NA
      // the latest ("max") or earliest ("min") start within the
      // tie tolerance of the maximum
      const double lim = mx - tie_tol(mx);
      if ( shorter ) {
	for ( int j=jmax; j>=0; j-- )
	  if ( v[j]>=lim ) { K(i,c) = j+1; break; }
      } else {
	for ( int j=0; j<=jmax; j++ )
	  if ( v[j]>=lim ) { K(i,c) = j+1; break; }
      }
    }
    for ( int d=0; d<L; d++ ) {
      const double v = S(i,d);
      if ( v>best[i] ) { second[i] = best[i]; best[i] = v; ibest[i] = d; }
      else if ( v>second[i] ) second[i] = v;
    }
  }
  return Rcpp::List::create(Rcpp::Named("S1") = S1,
			    Rcpp::Named("S") = S,
			    Rcpp::Named("K") = K);
}

// TODO: rm dependency on seq, since on seq.length is required here!
// Note that \code{seq} is defined differently here then
// then in the wrapper interfaces and MUST be a sequence of positive
// integers

//' segmenTier's core dynamic programming routine in Rcpp
//' 
//' @details This is \code{\link{segmenTier}}'s core dynamic programming
//' routine. It constructs the total score matrix S(i,c), based on
//' the passed scoring function ("icor" or "ccor"), and length penalty
//' \code{M}. "Nuisance" cluster "0" can have a smaller penalty \code{Mn}
//' to allow for shorter distances between "real" segments.
//'
//' Scoring function "icor" calculates the sum of similarities of
//' data at positions k:i to cluster centers c over all k and i.
//' The similarities are calculated e.g., as a (Pearson) correlation between
//' the data at individual positions and the tested cluster c center.
//'
//' Scoring function "ccor" calculates the sum of similarities
//' between the clusters at positions k:i to cluster c over all k and i.
//'
//' Scoring function "ccls" is a special case of "ccor" and is NOT handled
//' here, but is reflected in the cluster similarity matrix \code{csim}. It
//' is handled and automatically constructed in the R wrapper 
//' \code{\link{segmentClusters}}, and merely counts the 
//' number of clusters in sequence k:i, over all k and i, that are identical
//' to the tested cluster \code{c}, and sub-tracts 
//' a penalty for the count of non-identical clusters.
//' @param seq the cluster sequence (where clusters at positions k:i are
//' considered). Note, that unlike the R wrapper, clustering numbers
//' here are 0-based, where 0 is the nuisance cluster.
//' @param C the list of clusters, including nuisance cluster '0', see 
//' \code{seq}
//' @param score the scoring function to be used, one of "ccor" or "icor",
//' an apt similarity matrix must be supplied via option \code{csim}
//' @param M minimal sequence length; Note, that this is not a strict
//' cut-off but defined as an accumulating penalty that must be
//' "overcome" by good score
//' @param Mn minimal sequence length for nuisance cluster, Mn<M will allow
//' shorter distances between segments
//' @param csim a matrix, providing either the cluster-cluster (scoring 
//' function "ccor") or the position-cluster similarity function
//' (scoring function "icor")
//' @param multi if multiple \code{k} are found which return the same maximal
//' score, should the "max" (shorter segment) or "min" (longer segment) be used?
//' Scores within a relative tolerance of \eqn{10^{-9}} count as ties.
//' Default is "max".
//' @param nuisance 0-based column index of the nuisance cluster in
//' \code{csim}, or -1 if no nuisance cluster is present. Its segments
//' are penalized by \code{Mn} if \code{fixMn=TRUE}, and are exempt
//' from \code{minlen} if \code{legacy=FALSE}. Note the default 0: pass
//' -1 when there is no nuisance cluster.
//' @param fixMn if \code{FALSE} (behaviour of versions <= 0.1.4),
//' \code{Mn} is only applied to column 0 and only for segments starting
//' at the first position, while all other segments, including nuisance
//' segments, are penalized by \code{M}. If \code{TRUE} (default since
//' 0.2, as in \code{\link{segmentClusters}}), every segment of
//' the nuisance cluster (column \code{nuisance}) is penalized by \code{Mn},
//' and segments of all other clusters by \code{M}.
//' @param minlen minimal length of every segment, except segments of
//' the nuisance cluster (column \code{nuisance}), which may be shorter;
//' only used if \code{legacy=FALSE}.
//' @param legacy if \code{TRUE}, the recursion of versions
//' <= 0.1.4 is used (the default until 0.1.4), where segments must have a length of at least 2,
//' except the first segment, which may have length 1 (\code{minlen} is
//' ignored). If \code{FALSE}, every segment must have length
//' \code{minlen} or more, using the recursion of eq. 3 in Machne,
//' Murray & Stadler (2017) with a minimal length; the maximum over the
//' previous cluster then uses the best and second-best score of the
//' previous position, which takes \eqn{O(n^2L)} time.
//' @return Returns the total score matrix \code{S(i,c)} and the matrix 
//' \code{K(i,c)} which stores the position \code{k} which delivered
//' the maximal score at position \code{i}. This is used in the back-tracing
//' phase.
//' @references Machne, Murray & Stadler (2017)
//'     <doi:10.1038/s41598-017-12401-8>
//' @export
// [[Rcpp::export]]
List calculateScore(NumericVector seq, NumericVector C, 
		    std::string score, NumericMatrix csim, double M, double Mn,
		    String multi="max", int nuisance=0, bool fixMn=true,
		    int minlen=1, bool legacy=false) {

  if ( !legacy )
    return calculateScoreMinlen(seq, C, score, csim, M, Mn, multi,
				nuisance, fixMn, minlen);

  // result matrices S(i,c) and K(i,c)
  int N = seq.length();  // TODO: get N and M from SM
  int L = C.length();
  NumericMatrix S(N,L); // total score matrix
  NumericMatrix K(N,L); // for backtracing
  NumericMatrix S1(N,L); // S(k,i,c) dynamically constructed
  
  // initialize matrix to 0 and first seq cluster to 1
  // S(0,-1) = 0  wins over S(0,c) = -Inf; 
  std::fill( S.begin(), S.end(), 0.0 );
  std::fill( K.begin(), K.end(), 1 ) ;

  // scoring function "ccls" is a special case of "ccor"
  // and should be handled externally, i.e., an appropriate
  // csim should have been defined! See function 
  // clusterSegments in segment.R
  if ( score=="ccls" ) 
    score = "ccor";
  check_score_input(seq, L, score, csim, multi);

  // get scoring function
  XPtr<scorefun> xpfun = getScorefun(score);
  scorefun scoref = *xpfun;
  
  // calculate score function s(1, i, C) from 1 to i
  // TODO: can this be done dynamically below?
  //       -> would avoid L loops over N
  // per-cluster length penalty, used for all segments if fixMn
  std::vector<double> Mc(L, M);
  if ( fixMn && nuisance>=0 && nuisance<L ) Mc[nuisance] = Mn;

  for ( int c=0; c<L; c++ )  {
    
    double m;
    if ( fixMn ) m = Mc[c];
    else if ( c==0 ) m = Mn; // old behaviour: column 0 at the first position
    else m = M;

    // Rcpp::Rcout << "HALLO: " << m << std::endl;

    //TODO: is nuisance used? it seems that Mn has
    // no effect and the passed cluster sequence starts at 1!?
    for ( int i=0; i<N; i++ ) 
      S1(i,c) = scoref(0, i, c, seq, m, csim); // s(1, i, C)

    // initialization (basis case) 
    // S(1,C) = s(1, 1, C) = −M + ∆(x1 , C) for C = C and S(1,C0) = 0. 
    if ( N>0 ) S(0,c) = S1(0,c); //note: this was 0 in prev. implementation !?
    // S(2,C) = s(1, 2, C); since no max_{D!=C} S(j−1, D) is defined yet
    // (until 0.1.4 this was written out of bounds for N=1)
    if ( N>1 ) S(1,c) = S1(1,c);
  }

  //S(i,C) = max_{j<=i} max_{D!=C} ( S(j−1, D) + s(j, i, C) )
  // go through sequence of clusters
  // start at index 2, since 0&1 were initialized already
  for ( int i=2; i<N; i++ ) {
    for ( int c=0; c<L; c++ ) {
      
      int jmax = i; // j<=i
      NumericVector scr(jmax); // store values from j=0 to j=i-1

      // max_D ( S(j-1,D) + score(j,i,c) )

      scr[0] = S1(i, c); // s(1,i,c)  for j=0
      for ( int j=1; j<jmax; j++ ) {
	
	// s(j,i,C) = -M + s(1,i,C) - s(1,j-1,C)
	// (without fixMn, M is used for all clusters, see fixMn)
	scr[j] = -(fixMn ? Mc[c] : M) + S1(i, c) - S1(j-1, c);
	
	// + max_D S(j-1,D) : add this sub-max on the fly 
	double mxsj = - std::numeric_limits<double>::infinity();
	for ( int cp=0; cp<L; cp++ ) 
	  if ( cp!=c ) 
	    if ( S(j-1,cp) > mxsj ) mxsj = S(j-1,cp);
	scr[j] += mxsj;
      }
      // max_j ( max_D ( S(j-1,D) + score(j,i,c) ) )
      // NOTE: until 0.1.4 this was stored via a float, which rounded
      // S(i,c) to single precision
      const double mx = max( scr );
      S(i,c) = mx;

      // store which j was used for back-tracing; scores within the
      // tie tolerance of the maximum count as ties (until 0.1.4: exact)
      const double lim = mx - tie_tol(mx);
      if ( multi=="max" ) { 
	// "max" means the closest j from the left - shorter
	// i.e. min(i-j)
	for ( int j=jmax-1; j>=0; j-- )
	  if ( scr[j]>=lim ) { K(i,c) = j+1; break; }
      } else {
	for ( int j=0; j<jmax; j++ )
	  if ( scr[j]>=lim ) { K(i,c) = j+1; break; }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("S1") = S1, /* scoring fnc s(0,i,c)*/
			    Rcpp::Named("S") = S,   /* scoring mat S(i,c) */
			    Rcpp::Named("K") = K);  /* back-tracing matrix */
}

