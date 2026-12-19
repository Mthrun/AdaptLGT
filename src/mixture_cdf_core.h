#ifndef ADAPTLGT_MIXTURE_CDF_CORE_H
#define ADAPTLGT_MIXTURE_CDF_CORE_H

#include <cmath>
#include <limits>

namespace adaptlgt_cdf {

// Calculate the family parameters once per component.
enum Family { normal, lognormal_left, lognormal_right, student, external };

struct Component {
    Family family;
    double weight, location, spread, df, mu_log, sigma_log;
};

// DESCRIPTION
// Convert a log-normal component to parameters on the log scale.
// INPUT
// c  One component with finite location and positive spread on the data scale.
// OUTPUT
// Void. Set c.mu_log and c.sigma_log in place. Replace a zero location
// with machine epsilon before the conversion.
inline void prepare_lognormal(Component& c) {
    // Use the same zero-location convention and transformation as psymln.
    if (c.location == 0.0) c.location = std::numeric_limits<double>::epsilon();
    const double variance = std::log(1.0 + (c.spread * c.spread) /
                                           (c.location * c.location));
    c.sigma_log = std::sqrt(variance);
    c.mu_log = std::log(std::fabs(c.location)) - 0.5 * variance;
}

// DESCRIPTION
// Evaluate one unweighted component CDF.
// INPUT
// x  Numeric evaluation point.
// c  Prepared component. normal uses location and spread. student also uses df.
//    lognormal_left and lognormal_right use the log-scale parameters and location.
// OUTPUT
// Double scalar. Lower-tail probability at x. The external family returns NaN.
// DETAILS
// The Math template supplies pnorm, plnorm and pt. The caller evaluates
// external families in R.
template<class Math>
inline double component_cdf(double x, const Component& c) {
    switch (c.family) {
    case normal:
        return Math::pnorm(x, c.location, c.spread);
    case student:
        return Math::pt((x - c.location) / c.spread, c.df);
    case lognormal_left: {
        const double z = c.location < 0.0 ? -x : 2.0 * c.location - x;
        return 1.0 - Math::plnorm(z, c.mu_log, c.sigma_log);
    }
    case lognormal_right: {
        const double z = c.location < 0.0 ? -2.0 * c.location + x : x;
        return Math::plnorm(z, c.mu_log, c.sigma_log);
    }
    default:
        return std::numeric_limits<double>::quiet_NaN(); // External columns use their R evaluator.
    }
}

// DESCRIPTION
// Add one weighted component to the mixture CDF and write its requested column.
// INPUT
// n                 Number of CDF points (N) or bin edges (p).
// weight            Nonnegative component weight.
// value_at          Function that returns the unweighted CDF for indices 0 to n - 1.
// mixture_cdf       [1:N] or [1:p] Running double sums in evaluation order.
// component_output  Writable double buffer or nullptr to skip the column.
// bins              Boolean. false writes CDF values. true writes bin probabilities.
// padded            Boolean. For bins, true includes both tails. false uses adjacent edges.
// interrupt         Function that checks for a user interrupt.
// OUTPUT
// Void. Update mixture_cdf in place. If supplied, component_output receives
// [1:N] weighted CDF values or [1:b] weighted bin probabilities.
// For bins, b = p + 1 with tails and b = p - 1 without tails.
// DETAILS
// Calculate successive differences in one pass. The component tail endpoints
// are zero and weight.
template<class ValueAt, class Interrupt>
inline void add_component(int n, double weight, ValueAt value_at,
                          double* mixture_cdf, double* component_output,
                          bool bins, bool padded, Interrupt interrupt) {
    double previous = 0.0;
    for (int j = 0; j < n; ++j) {
        if (j > 0 && (j & 16383) == 0) interrupt();
        const double current = weight * value_at(j);
        // Accumulate the weighted probabilities in component order.
        mixture_cdf[j] += current;
        if (component_output != nullptr) {
            if (!bins) component_output[j] = current;
            else if (padded) component_output[j] = current - previous;
            else if (j > 0) component_output[j - 1] = current - previous;
        }
        previous = current;
    }
    if (bins && padded && component_output != nullptr)
        component_output[n] = weight - previous;
}

// DESCRIPTION
// Calculate bin probabilities from successive mixture CDF values.
// INPUT
// cdf     [1:p] Double mixture CDF values at p ordered edges.
// n       Number p of edges.
// padded  Boolean. true adds both tails using endpoints zero and one.
//         false uses adjacent edges only.
// bins    [1:b] Writable double buffer in bin order.
// OUTPUT
// Void. Write b = p + 1 probabilities to bins with tails or b = p - 1 without tails.
inline void difference_mixture(const double* cdf, int n, bool padded, double* bins) {
    // Calculate bin probabilities from differences of the mixture CDF.
    // This order controls floating-point rounding.
    if (padded) {
        double previous = 0.0;
        for (int j = 0; j < n; ++j) {
            bins[j] = cdf[j] - previous;
            previous = cdf[j];
        }
        // Existing LimitsAreFinite=FALSE convention is an upper mixture CDF of 1.
        bins[n] = 1.0 - previous;
    } else {
        for (int j = 1; j < n; ++j) bins[j - 1] = cdf[j] - cdf[j - 1];
    }
}

} // namespace adaptlgt_cdf
#endif
