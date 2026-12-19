#include <Rcpp.h>
#include <cmath>

// DESCRIPTION
// Calculate the modified chi-square error per observation.
// INPUT
// bin_probs      [1:b] Numeric mixture probabilities for b bins. Read only.
// observed_bins  [1:b] Numeric counts in the same bin order.
// n              Positive finite sample size including any count offset.
// OUTPUT
// Double scalar. Sum of the bin errors divided by n.
// DETAILS
// The expected count is n times the bin probability. Ignore absolute count
// differences below two. Divide each squared difference by the larger of
// the expected count and one.
// [[Rcpp::export]]
double chi_square_coefficient(
    const Rcpp::NumericVector& bin_probs,
    const Rcpp::NumericVector& observed_bins,
    double n) {
  if (bin_probs.size() != observed_bins.size()) {
    Rcpp::stop("bin_probs and observed_bins must have the same length.");
  }

  if (!std::isfinite(n) || n <= 0.0) {
    Rcpp::stop("n must be finite and greater than zero.");
  }

  double chi_square_coef = 0.0;
  const R_xlen_t nr_rows = bin_probs.size();

  for (R_xlen_t i = 0; i < nr_rows; ++i) {
    const double expected = bin_probs[i] * n;

    // Calculate the squared count difference before setting the minimum denominator.
    double squared_diff = std::pow(observed_bins[i] - expected, 2);

    const double denominator = (expected < 1.0) ? 1.0 : expected;

    // Ignore absolute count differences smaller than two.
    if (squared_diff < 4.0) {
      squared_diff = 0.0;
    }

    chi_square_coef += squared_diff / denominator;
  }

  return chi_square_coef / n;
}
