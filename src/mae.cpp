#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// DESCRIPTION
// Calculate the mean absolute error on the Pareto density grid.
// INPUT
// pdf   [1:g] Numeric mixture density at g grid points.
// pde   [1:g] Numeric Pareto density at the same points in the same order.
// OUTPUT
// Double scalar. Mean of the absolute density differences.
// DETAILS
// The vectors must have the same positive length.
// [[Rcpp::export]]
double mae(NumericVector pdf, NumericVector pde) {
  if (pdf.size() == 0 || pdf.size() != pde.size())
    stop("pdf and pde must have the same positive length.");

  double mae = 0;

  for (R_xlen_t i = 0; i < pdf.size(); ++i) {
    mae += std::abs(pdf[i]-pde[i]);
  }

  return mae / static_cast<double>(pdf.size());

}
