#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// DESCRIPTION
// Calculate the root mean squared error on the Pareto density grid.
// INPUT
// pdf   [1:g] Numeric mixture density at g grid points.
// pde   [1:g] Numeric Pareto density at the same points in the same order.
// OUTPUT
// Double scalar. Square root of the mean of the squared density differences.
// DETAILS
// The vectors must have the same positive length.
// [[Rcpp::export]]
double rmse(NumericVector pdf, NumericVector pde) {
  if (pdf.size() == 0 || pdf.size() != pde.size())
    stop("pdf and pde must have the same positive length.");

  double rmse = 0;

  for (R_xlen_t i = 0; i < pdf.size(); ++i) {
    rmse += std::pow(pdf[i]-pde[i],2);
  }

  return std::sqrt(rmse / static_cast<double>(pdf.size()));

}
