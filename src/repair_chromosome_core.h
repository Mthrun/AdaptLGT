#ifndef ADAPTLGT_REPAIR_CHROMOSOME_CORE_H
#define ADAPTLGT_REPAIR_CHROMOSOME_CORE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace adaptlgt_repair {

// DESCRIPTION
// Repair one chromosome or a vector of active weights in place.
// INPUT
// x                         [1:d] Finite double genes in a private output buffer.
//                           The first k genes hold weights.
// stride                    Step in doubles between genes. Use 1 for a vector
//                           or the row count for a row of a column-major matrix.
// genes                     Number d of genes.
// components                Number k of weights. Use k = d for weights only.
// lower                     [1:d] Contiguous lower bounds in gene order.
// upper                     [1:d] Contiguous upper bounds in the same order.
// multiply_before_division  (Optional) false (default) uses residual * (capacity / total).
//                           true uses (residual * capacity) / total.
// OUTPUT
// Void. Update x within the bounds. The weights sum to one within 1e-12.
// DETAILS
// The caller checks the bounds. Reject nonfinite genes and infeasible adjustments.
// Distribute the residual in proportion to each weight's capacity to change.
// Here total is the sum of these capacities.
inline void repair(double* x, std::size_t stride, std::size_t genes,
                   std::size_t components, const double* lower, const double* upper,
                   bool multiply_before_division = false) {
    // When genes equals components, repair weights only.
    // The multiplication order controls floating-point rounding near weight thresholds.
    const double tolerance = 1e-12;
    double largest = 0.0;
    for (std::size_t j = 0; j < genes; ++j) {
        double& value = x[j * stride];
        if (!std::isfinite(value))
            throw std::invalid_argument("Invalid chromosome: expected one finite value per weight and parameter.");
        if (j < components) {
            value = std::max(value, 0.0);
            largest = std::max(largest, value);
        } else {
            value = std::min(upper[j], std::max(lower[j], value));
        }
    }

    // Scale by the largest weight and divide by the sum. Then clip to the bounds.
    // Accumulate with extended precision.
    if (largest > 0.0) {
        long double accumulator = 0.0L;
        for (std::size_t j = 0; j < components; ++j) {
            x[j * stride] /= largest;
            accumulator += x[j * stride];
        }
        const double total = static_cast<double>(accumulator);
        for (std::size_t j = 0; j < components; ++j)
            x[j * stride] /= total;
    }
    long double accumulator = 0.0L;
    for (std::size_t j = 0; j < components; ++j) {
        double& value = x[j * stride];
        value = std::min(upper[j], std::max(lower[j], value));
        accumulator += value;
    }
    const double residual = 1.0 - static_cast<double>(accumulator);
    if (std::abs(residual) > tolerance) {
        // Calculate how much each weight can change within its bounds.
        accumulator = 0.0L;
        for (std::size_t j = 0; j < components; ++j)
            accumulator += residual > 0.0 ? upper[j] - x[j * stride] : x[j * stride] - lower[j];
        const double available = static_cast<double>(accumulator);
        if (!std::isfinite(available) || available <= 0.0)
            throw std::invalid_argument("Weight repair failed: no feasible capacity remains.");
        for (std::size_t j = 0; j < components; ++j) {
            double& value = x[j * stride];
            const double capacity = residual > 0.0 ? upper[j] - value : value - lower[j];
            const double adjustment = multiply_before_division ?
                (residual * capacity) / available : residual * (capacity / available);
            value = std::min(upper[j], std::max(lower[j], value + adjustment));
        }
    }

    // Check that the bounded weights sum to one within the numerical tolerance.
    accumulator = 0.0L;
    for (std::size_t j = 0; j < components; ++j) accumulator += x[j * stride];
    const double total = static_cast<double>(accumulator);
    if (!std::isfinite(total) || std::abs(total - 1.0) > tolerance)
        throw std::invalid_argument("Weight repair failed to achieve a sum of one within tolerance.");
}

} // namespace adaptlgt_repair

#endif
