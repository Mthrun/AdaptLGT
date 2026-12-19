#include <Rcpp.h>
#include <climits>
#include <cstring>
#include "mixture_cdf_core.h"

namespace {

struct RMath {
    // DESCRIPTION
    // Evaluate the normal cumulative distribution function.
    // INPUT
    // x     Numeric evaluation point.
    // mean  Mean of the normal distribution.
    // sd    Positive standard deviation.
    // OUTPUT
    // Double scalar. Lower-tail probability P(X <= x).
    static double pnorm(double x, double mean, double sd) { return R::pnorm(x, mean, sd, true, false); }
    // DESCRIPTION
    // Evaluate the log-normal cumulative distribution function.
    // INPUT
    // x        Numeric evaluation point.
    // meanlog  Mean of log(X).
    // sdlog    Positive standard deviation of log(X).
    // OUTPUT
    // Double scalar. Lower-tail probability P(X <= x).
    static double plnorm(double x, double meanlog, double sdlog) { return R::plnorm(x, meanlog, sdlog, true, false); }
    // DESCRIPTION
    // Evaluate the standard Student t cumulative distribution function.
    // INPUT
    // x   Standardized evaluation point.
    // df  Positive degrees of freedom.
    // OUTPUT
    // Double scalar. Lower-tail probability P(X <= x).
    static double pt(double x, double df) { return R::pt(x, df, true, false); }
};

// DESCRIPTION
// Read the first component parameter with the specified name.
// INPUT
// values  [1:m] Numeric vector of m parameter values.
// names   [1:m] Parameter names in the same order. The caller checks the length.
// key     Exact parameter name as a C string.
// OUTPUT
// Double scalar. The matching value. A missing key raises an R error.
// DETAILS
// Read names directly from the component vector without calling R functions.
double field(const Rcpp::NumericVector& values, const Rcpp::CharacterVector& names,
             const char* key) {
    for (R_xlen_t j = 0; j < values.size(); ++j) {
        if (STRING_ELT(names, j) != NA_STRING &&
            std::strcmp(CHAR(STRING_ELT(names, j)), key) == 0) return values[j];
    }
    Rcpp::stop("Missing component parameter '%s'.", key);
    return NA_REAL;
}

} // namespace

// DESCRIPTION
// Calculate the mixture CDF or bin probabilities in the supplied component order.
// INPUT
// data                    [1:N] Numeric evaluation points for the CDF or
//                         [1:p] ordered numeric edges for bins.
// dist_params             [1:k] Named list of k numeric component vectors.
//                         Supply finite nonnegative Weight, finite Location
//                         and positive Spread for each component.
//                         "n" is normal, "lnls" is mirrored log-normal and
//                         "lnrs" is right-skewed log-normal.
//                         "t" (location-scale Student t) needs DegreesOfFreedom.
//                         "tn" (noncentral t) also needs Noncentrality.
//                         "sn" (skew-normal) needs Shape and the R package sn.
// return_components       Boolean. true includes weighted component columns.
//                         false sets the component matrix in the list to NULL.
// bins                    Boolean. false selects CDFs. true selects bins.
// limits_are_finite       Boolean. For bins, true uses adjacent edges (p >= 2).
//                         false adds both tails. Supply this flag in both modes.
// component_distribution  R function called with data, one component, its family
//                         code and "p". It returns one unweighted CDF value per point.
// OUTPUT
// With bins = false, the list contains
// CDFmixture         [1:N] Numeric mixture CDF.
// CDFsComponents     [1:N,1:k] Weighted component CDFs or NULL.
// With bins = true, the list contains
// BinProbabilities   [1:b] Numeric mixture probabilities.
// BinProbComponents  [1:b,1:k] Weighted component probabilities or NULL.
// Here b = p - 1 for adjacent edges and b = p + 1 with both tails.
// DETAILS
// Skip zero weights. Evaluate "n", "t", "lnls" and "lnrs" directly in C++
// for regular inputs. Use R for "tn" with nonzero noncentrality, "sn" and
// numerical fallbacks. Warnings from R propagate to the caller.
// The calculation preserves the inputs and draws no random numbers.
// [[Rcpp::export(rng = false)]]
Rcpp::List mixture_cdf_cpp(SEXP data, const Rcpp::List& dist_params,
                          bool return_components, bool bins, bool limits_are_finite,
                          Rcpp::Function component_distribution) {
    if ((TYPEOF(data) != REALSXP && TYPEOF(data) != INTSXP) || Rf_xlength(data) >= INT_MAX)
        Rcpp::stop("CDF positions/breaks must be numeric and fit an R matrix dimension.");
    const Rcpp::NumericVector x = Rcpp::as<Rcpp::NumericVector>(data);
    const int n = static_cast<int>(x.size());
    if (dist_params.size() > INT_MAX) Rcpp::stop("Too many mixture components.");
    const int k = static_cast<int>(dist_params.size());
    const bool padded = bins && !limits_are_finite;
    if (bins && !padded && n < 2)
        Rcpp::stop("At least two breaks are required when LimitsAreFinite=TRUE.");
    const int rows = bins ? (padded ? n + 1 : n - 1) : n;
    const SEXP type_names = dist_params.attr("names");
    const Rcpp::CharacterVector types = Rf_isNull(type_names) ?
        Rcpp::CharacterVector(0) : Rcpp::as<Rcpp::CharacterVector>(type_names);
    if (k > 0 && types.size() != k) Rcpp::stop("Every component needs a distribution-type name.");

    Rcpp::NumericVector mixture(n);
    Rcpp::RObject components(R_NilValue);
    if (return_components) components = Rcpp::NumericMatrix(rows, k);
    double* component_data = return_components && rows > 0 ? REAL(components) : nullptr;

    for (int i = 0; i < k; ++i) {
        Rcpp::checkUserInterrupt();
        SEXP input = dist_params[i];
        if ((TYPEOF(input) != REALSXP && TYPEOF(input) != INTSXP) || Rf_isMatrix(input))
            Rcpp::stop("Each component must be a named real numeric vector.");
        const Rcpp::NumericVector values = Rcpp::as<Rcpp::NumericVector>(input);
        const SEXP field_names = values.attr("names");
        const Rcpp::CharacterVector names = Rf_isNull(field_names) ?
            Rcpp::CharacterVector(0) : Rcpp::as<Rcpp::CharacterVector>(field_names);
        // Read the R string value directly.
        if (names.size() != values.size() || STRING_ELT(types, i) == NA_STRING)
            Rcpp::stop("Component parameter names and distribution types must be present.");
        const double weight = field(values, names, "Weight");
        if (!R_FINITE(weight) || weight < 0.0)
            Rcpp::stop("Component weights must be finite and nonnegative.");
        // Match CDF4Mixture: zero-weight components do not evaluate their family,
        // even at missing data positions; their pre-zeroed columns remain zero.
        if (weight == 0.0) continue;

        const std::string type = Rcpp::as<std::string>(types[i]);
        adaptlgt_cdf::Component c = {adaptlgt_cdf::external, weight,
            field(values, names, "Location"), field(values, names, "Spread"),
            0.0, 0.0, 0.0};
        if (type == "n") c.family = adaptlgt_cdf::normal;
        else if (type == "lnls" || type == "lnrs") {
            c.family = type == "lnls" ? adaptlgt_cdf::lognormal_left : adaptlgt_cdf::lognormal_right;
            adaptlgt_cdf::prepare_lognormal(c);
            // Use the R evaluator for extreme transformations.
            if (!R_FINITE(c.mu_log) || !R_FINITE(c.sigma_log)) c.family = adaptlgt_cdf::external;
        } else if (type == "t" || type == "tn") {
            c.df = field(values, names, "DegreesOfFreedom");
            const double ncp = type == "tn" ? field(values, names, "Noncentrality") : 0.0;
            // Keep the numerical checks of .checkTlsParameters; structure is not revalidated.
            if (ISNAN(c.df) || c.df <= 0.0 || !R_FINITE(c.location) ||
                !R_FINITE(c.spread) || c.spread <= 0.0 || !R_FINITE(ncp))
                Rcpp::stop("Invalid t parameters: require df > 0, finite location/noncentrality and finite positive scale.");
            if (ncp == 0.0) c.family = adaptlgt_cdf::student;
        }
        // Public validation rejects these; trusted-path numerical failures retain
        // the existing family-level behavior rather than gaining new approximations.
        if (!R_FINITE(c.location) || !R_FINITE(c.spread) || c.spread <= 0.0)
            c.family = adaptlgt_cdf::external;

        double* column = component_data != nullptr ? component_data +
            static_cast<R_xlen_t>(rows) * i : nullptr;
        auto interrupt = []() { Rcpp::checkUserInterrupt(); };
        if (c.family == adaptlgt_cdf::external) {
            Rcpp::NumericVector probabilities = component_distribution(data, input, type, "p");
            if (probabilities.size() != n) Rcpp::stop("Component CDF has the wrong length.");
            adaptlgt_cdf::add_component(n, weight, [&](int j) { return probabilities[j]; },
                mixture.begin(), column, bins, padded, interrupt);
        } else {
            adaptlgt_cdf::add_component(n, weight,
                [&](int j) { return adaptlgt_cdf::component_cdf<RMath>(x[j], c); },
                mixture.begin(), column, bins, padded, interrupt);
        }
    }

    if (bins) {
        Rcpp::NumericVector probabilities(rows);
        adaptlgt_cdf::difference_mixture(mixture.begin(), n, padded, probabilities.begin());
        return Rcpp::List::create(Rcpp::Named("BinProbabilities") = probabilities,
            Rcpp::Named("BinProbComponents") = components);
    }
    return Rcpp::List::create(Rcpp::Named("CDFmixture") = mixture,
        Rcpp::Named("CDFsComponents") = components);
}
