#include <Rcpp.h>
#include "repair_chromosome_core.h"

namespace {

// DESCRIPTION
// Check chromosome and bound lengths before accessing the gene arrays.
// INPUT
// genes     Total number d of genes.
// lower     [1:d] Numeric lower bounds in gene order.
// upper     [1:d] Numeric upper bounds in the same order.
// nr_distr  Number k of component weights at the start of the chromosome.
// OUTPUT
// Void. Raise an R error unless 1 <= k < d and both vectors have length d.
void check_layout(R_xlen_t genes, const Rcpp::NumericVector& lower,
                  const Rcpp::NumericVector& upper, int nr_distr) {
    if (nr_distr < 1 || genes <= nr_distr || lower.size() != genes || upper.size() != genes)
        Rcpp::stop("Invalid chromosome layout: bounds must match all weights and parameters.");
}

// DESCRIPTION
// Check the storage type of an R object.
// INPUT
// x  R object of any shape.
// OUTPUT
// Boolean. Return true for integer or double storage and false otherwise.
bool numeric_input(SEXP x) {
    return TYPEOF(x) == REALSXP || TYPEOF(x) == INTSXP;
}

} // namespace

// DESCRIPTION
// Repair the weights and parameter values of one chromosome.
// INPUT
// x         [1:d] Finite numeric genes. The first k genes hold component weights.
// lower     [1:d] Finite lower bounds in gene order.
// upper     [1:d] Finite upper bounds in the same order.
// nr_distr  Number k of components, with 1 <= k < d.
// OUTPUT
// [1:d] Numeric copy in the original gene order. The weights sum to one
// within 1e-12. The input vector stays unchanged.
// DETAILS
// The caller supplies feasible bounds. Repair the weights within these bounds
// and clip each remaining gene to its interval.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector repair_chromosome_cpp(SEXP x, const Rcpp::NumericVector& lower,
                                        const Rcpp::NumericVector& upper, int nr_distr) {
    if (!numeric_input(x))
        Rcpp::stop("Invalid chromosome: expected one finite value per weight and parameter.");
    check_layout(Rf_xlength(x), lower, upper, nr_distr);
    Rcpp::NumericVector result = Rcpp::clone(Rcpp::as<Rcpp::NumericVector>(x));
    adaptlgt_repair::repair(result.begin(), 1, result.size(), nr_distr, lower.begin(), upper.begin());
    return result;
}

// DESCRIPTION
// Repair each chromosome in a population.
// INPUT
// population  [1:P,1:d] Numeric matrix of P individuals with d finite genes each.
//             The first k columns hold the component weights.
// lower       [1:d] Finite lower bounds in column order.
// upper       [1:d] Finite upper bounds in the same order.
// nr_distr    Number k of components, with 1 <= k < d.
// OUTPUT
// [1:P,1:d] Repaired numeric copy with the same row and column names.
// The input matrix stays unchanged.
// DETAILS
// The caller supplies feasible bounds. Each row has bounded weights that
// sum to one within 1e-12. Clip the remaining genes to their intervals.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix repair_population_cpp(SEXP population, const Rcpp::NumericVector& lower,
                                        const Rcpp::NumericVector& upper, int nr_distr) {
    if (!Rf_isMatrix(population) || !numeric_input(population))
        Rcpp::stop("Population must be a numeric matrix with one column per gene.");
    const int columns = Rf_ncols(population);
    check_layout(columns, lower, upper, nr_distr);
    Rcpp::NumericMatrix result = Rcpp::clone(Rcpp::as<Rcpp::NumericMatrix>(population));
    const int rows = result.nrow();
    for (int i = 0; i < rows; ++i) {
        if (i > 0 && i % 1024 == 0) Rcpp::checkUserInterrupt();
        adaptlgt_repair::repair(result.begin() + i, rows, columns, nr_distr, lower.begin(), upper.begin());
    }
    return result;
}

// DESCRIPTION
// Adjust the weights of the active components within their bounds.
// INPUT
// weights  [1:k] Finite numeric weights for k active components, k >= 1.
// lower    [1:k] Numeric lower bounds in active component order.
// upper    [1:k] Numeric upper bounds in the same order.
// OUTPUT
// [1:k] Numeric copy in input order. The weights sum to one within 1e-12.
// The input weights stay unchanged.
// DETAILS
// Require finite bounds with 0 <= lower <= upper <= 1 for each component.
// The bounds must allow a sum of one within 1e-12.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector repair_weights_cpp(SEXP weights, const Rcpp::NumericVector& lower,
                                     const Rcpp::NumericVector& upper) {
    if (!numeric_input(weights) || Rf_isMatrix(weights) || Rf_xlength(weights) == 0 ||
        lower.size() != Rf_xlength(weights) || upper.size() != Rf_xlength(weights))
        Rcpp::stop("Weights and bounds must be numeric vectors of equal, positive length.");
    long double lower_sum = 0.0L, upper_sum = 0.0L;
    for (R_xlen_t j = 0; j < lower.size(); ++j) {
        if (!std::isfinite(lower[j]) || !std::isfinite(upper[j]) ||
            lower[j] < 0.0 || upper[j] > 1.0 || lower[j] > upper[j])
            Rcpp::stop("Infeasible weight bounds: require finite 0 <= lower <= upper <= 1.");
        lower_sum += lower[j];
        upper_sum += upper[j];
    }
    const double tolerance = 1e-12;
    if (static_cast<double>(lower_sum) - 1.0 > tolerance ||
        1.0 - static_cast<double>(upper_sum) > tolerance)
        Rcpp::stop("Infeasible weight bounds: require sum(lower) <= 1 <= sum(upper).");
    // A private copy prevents repair from changing shared genotypes or diagnostics.
    Rcpp::NumericVector result = Rcpp::clone(Rcpp::as<Rcpp::NumericVector>(weights));
    // Use multiplication before division for the proportional weight adjustment.
    adaptlgt_repair::repair(result.begin(), 1, result.size(), result.size(),
                           lower.begin(), upper.begin(), true);
    return result;
}
