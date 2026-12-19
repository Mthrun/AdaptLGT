#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

enum CombinedFamily { normal, lognormal_left, lognormal_right, student };

struct CombinedComponent {
  CombinedFamily family;
  double weight, location, spread, df, mu, sigma;
};

// DESCRIPTION
// Evaluate the unweighted probability at one bin boundary.
// INPUT
// x          Numeric bin boundary.
// component  One prepared normal, Student t or left- or right-skewed log-normal component.
// lower      (Optional) true (default) returns P(X <= x). false returns P(X > x).
// OUTPUT
// Double scalar. Probability in the selected tail.
double combined_cdf(double x, const CombinedComponent& component, bool lower = true) {
  if (component.family == normal)
    return R::pnorm(x, component.location, component.spread, lower, 0);
  if (component.family == student)
    return R::pt((x - component.location) / component.spread, component.df, lower, 0);

  double z = component.family == lognormal_left
    ? (component.location < 0 ? -x : 2 * component.location - x)
    : (component.location < 0 ? x - 2 * component.location : x);
  return R::plnorm(z, component.mu, component.sigma,
    component.family == lognormal_left ? !lower : lower, 0);
}

// DESCRIPTION
// Calculate the unweighted probability of one bin.
// INPUT
// a          Numeric lower boundary.
// b          Numeric upper boundary.
// component  One prepared normal, Student t or left- or right-skewed log-normal component.
// OUTPUT
// Double scalar. P(a < X <= b) in [0,1]. Return zero if b <= a.
// DETAILS
// Use upper-tail differences when the CDF at a exceeds 0.5.
double combined_mass(double a, double b, const CombinedComponent& component) {
  if (b <= a) return 0;
  double fa = combined_cdf(a, component);
  double fb = combined_cdf(b, component);
  double probability = fa > .5
    ? combined_cdf(a, component, false) - combined_cdf(b, component, false)
    : fb - fa;
  return std::max(0., std::min(1., probability));
}

// DESCRIPTION
// Calculate bin probabilities, count error, component widths and bin ownership.
// INPUT
// params   [1:k] Named list of k numeric component vectors. Use "n" (normal),
//          "lnls" (mirrored log-normal), "lnrs" (right-skewed log-normal)
//          or "t" (location-scale Student t). Supply positive Weight and Spread,
//          finite Location and, for "t", DegreesOfFreedom.
// breaks   [1:(b+1)] Increasing numeric edges of b bins.
// counts   [1:b] Observed counts in bin order.
// n        Positive finite number of observations.
// details  (Optional) false (default) omits component values. true stores them.
// OUTPUT
// List in the input bin and component order.
// FWHM               [1:k] Full width at half maximum of each component.
// DensityError       Double scalar. Sum of the bin errors divided by n.
// OwnObservations    [1:k] Observations in bins assigned to each component.
// AllOwn             Boolean. true if every component owns an occupied bin.
// BinProbabilities   [1:b] Mixture probabilities.
// BinProbComponents  [1:b,1:k] Weighted probabilities if details is true.
//                    Otherwise, the matrix has zero rows and zero columns.
// DETAILS
// Divide each squared count difference by the larger of the expected count and one.
// Assign each occupied bin with positive mixture probability to the unique
// component with the largest weighted probability. Leave ties unassigned.
// The tie tolerance is 1e-12 times the mixture probability of the bin.
// [[Rcpp::export]]
List combined_histogram_cpp(List params, NumericVector breaks, NumericVector counts,
                            double n, bool details = false) {
  int component_count = params.size();
  int bin_count = counts.size();
  if (component_count < 1 || breaks.size() != bin_count + 1 || n <= 0 || !R_FINITE(n))
    stop("Invalid histogram dimensions or sample size.");

  CharacterVector names = params.names();
  std::vector<CombinedComponent> components(component_count);
  NumericVector own(component_count), mix(bin_count), width(component_count);
  NumericMatrix probabilities(details ? bin_count : 0, details ? component_count : 0);

  for (int i = 0; i < component_count; i++) {
    List parameters = params[i];
    std::string name = as<std::string>(names[i]);
    auto& component = components[i];

    if (name == "n") component.family = normal;
    else if (name == "lnls") component.family = lognormal_left;
    else if (name == "lnrs") component.family = lognormal_right;
    else if (name == "t") component.family = student;
    else stop("Unsupported family.");

    component.weight = as<double>(parameters["Weight"]);
    component.location = as<double>(parameters["Location"]);
    component.spread = as<double>(parameters["Spread"]);
    if (!R_FINITE(component.weight) || component.weight <= 0 ||
        !R_FINITE(component.location) || !R_FINITE(component.spread) || component.spread <= 0)
      stop("Invalid parameters.");

    if (component.family == student)
      component.df = as<double>(parameters["DegreesOfFreedom"]);
    if (component.family == lognormal_left || component.family == lognormal_right) {
      if (component.location == 0) component.location = std::numeric_limits<double>::epsilon();
      double z = 2 * (std::log(component.spread) - std::log(std::abs(component.location)));
      double variance = z > 0 ? z + std::log1p(std::exp(-z)) : std::log1p(std::exp(z));
      component.sigma = std::sqrt(variance);
      component.mu = std::log(std::abs(component.location)) - .5 * variance;
    }

    // Calculate full width at half maximum (FWHM).
    if (component.family == normal)
      width[i] = 2 * std::sqrt(2 * std::log(2.)) * component.spread;
    if (component.family == student)
      width[i] = 2 * component.spread * std::sqrt(component.df * std::expm1(2 * std::log(2.) / (component.df + 1)));
    if (component.family == lognormal_left || component.family == lognormal_right) {
      // The logarithm of the width avoids numerical underflow and overflow.
      double a = component.sigma * std::sqrt(2 * std::log(2.));
      double logwidth = component.mu - component.sigma * component.sigma + a +
        std::log(-std::expm1(-2 * a));
      width[i] = std::exp(logwidth);
    }
  }

  double error = 0;
  std::vector<double> bin_probabilities(component_count);
  for (int h = 0; h < bin_count; h++) {
    double total = 0, highest = 0;
    int winner = 0;
    for (int i = 0; i < component_count; i++) {
      bin_probabilities[i] = components[i].weight * combined_mass(breaks[h], breaks[h + 1], components[i]);
      total += bin_probabilities[i];
      if (bin_probabilities[i] > highest) {
        highest = bin_probabilities[i];
        winner = i;
      }
      if (details) probabilities(h, i) = bin_probabilities[i];
    }
    mix[h] = total;
    double expected = n * total;
    error += (counts[h] - expected) * (counts[h] - expected) / std::max(expected, 1.);

    // Assign an occupied bin to its unique component with the largest weighted probability.
    int ties = 0;
    for (int i = 0; i < component_count; i++)
      if (total > 0 && std::abs(bin_probabilities[i] - highest) <= 1e-12 * total) ties++;
    if (counts[h] > 0 && total > 0 && ties == 1) own[winner] += counts[h];
  }

  bool all_own = true;
  for (int i = 0; i < component_count; i++)
    if (own[i] <= 0) all_own = false;
  return List::create(_["FWHM"] = width, _["DensityError"] = error / n,
    _["OwnObservations"] = own, _["AllOwn"] = all_own,
    _["BinProbabilities"] = mix, _["BinProbComponents"] = probabilities);
}
