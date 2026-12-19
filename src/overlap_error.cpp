#include <Rcpp.h>
using namespace Rcpp;

// DESCRIPTION
// Calculate the overlap error of weighted mixture components.
// INPUT
// pdfs     [1:g,1:k] Numeric matrix of weighted densities or bin probabilities.
//          Rows are g grid points or bins. Columns are k components.
// total    Boolean. false returns the maximum component error. true returns
//          the average of the maximum and the mean component errors.
// weights  [1:k] Numeric vector in column order. Supply it for both modes.
//          Only its length is used, as the divisor for the mean when total is true.
// OUTPUT
// Double scalar. Overlap error for the selected mode.
// DETAILS
// At each row, take the smaller of the component value and its largest
// competitor. Divide the sum of these minima by the component column sum.
// A component with zero mass contributes zero.
// [[Rcpp::export]]
double overlap_error(NumericMatrix pdfs, bool total, NumericVector weights) {

  int nr_rows = pdfs.nrow();
  int nr_cols = pdfs.ncol();

  std::vector<double> overlap_components(nr_cols, 0);
  std::vector<double> area_components(nr_cols, 0);

  std::vector<double> overlap_vals(nr_cols, 0);

  for(int i = 0; i < nr_rows; i++) {
    for(int j = 0; j < nr_cols; j++) {
      for(int k = 0; k < nr_cols; k++) {
        if(k != j) {
          if(pdfs(i,k) >= pdfs(i,j)) {
            overlap_vals[j] = pdfs(i,j);
            break;
          }
          if(pdfs(i,k) > overlap_vals[j]) overlap_vals[j] = pdfs(i,k);
        }
      }
      area_components[j] += pdfs(i,j);
      overlap_components[j] += overlap_vals[j];
      overlap_vals[j] = 0;
    }
  }

  double max_overlap = 0;
  if(total) {
    double total_overlap = 0;
    for(int j = 0; j < nr_cols; j++) {
      if(area_components[j] > 0) {
        double comp_overlap = overlap_components[j] / area_components[j];
        total_overlap += comp_overlap;
        if(comp_overlap > max_overlap) max_overlap = comp_overlap;
      }
    }
    max_overlap = 0.5*(max_overlap + (total_overlap/weights.size()));

  } else {
    double overlap_tmp = 0;
    for(int j = 0; j < nr_cols; j++) {
      if(area_components[j] > 0) overlap_tmp = overlap_components[j] / area_components[j];
      else overlap_tmp = 0;
      if(overlap_tmp > max_overlap) max_overlap = overlap_tmp;
    }
  }

  return max_overlap;
}
