// SPDX-License-Identifier: GPL-3.0-or-later
// Polynomial recurrence adapted from pytvfemd 0.3.14, Stefano Bianchi and
// Alessandro Longo (2022). TVF-EMD spline.
#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <vector>

// The polynomial recurrence uses distinct multiply and add steps.
#if defined(__clang__)
#pragma clang fp contract(off)
#endif

// Pairwise floating-point sum along a contiguous polynomial row, matching
// the reduction used for its normalization. Grouping matters at order 28.
static double polynomialSum(const double* row, int size) {
    if (size < 8) {
        double sum = -0.0;
        for (int j = 0; j < size; ++j) sum += row[j];
        return sum;
    }
    if (size > 128) {
        int half = (size / 2) / 8 * 8;
        return polynomialSum(row, half) + polynomialSum(row + half, size - half);
    }
    double lanes[8];
    std::copy(row, row + 8, lanes);
    int j = 8;
    for (; j + 7 < size; j += 8)
        for (int i = 0; i < 8; ++i) lanes[i] += row[j+i];
    double sum = ((lanes[0]+lanes[1]) + (lanes[2]+lanes[3])) +
                 ((lanes[4]+lanes[5]) + (lanes[6]+lanes[7]));
    for (; j < size; ++j) sum += row[j];
    return sum;
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix tvfPolynomials(Rcpp::NumericVector breaks, int order) {
    if (order < 1 || breaks.size() < 2 ||
        breaks.size() - 1 + 2LL * (order - 1) > INT_MAX / order)
        Rcpp::stop("Spline basis exceeds the supported matrix dimensions");
    const int pieces = breaks.size()-1, degree = order-1;
    const int extended = pieces + 2*degree;
    const int rows = extended*order;
    if (static_cast<size_t>(rows) > std::vector<double>().max_size() / order)
        Rcpp::stop("Spline coefficient array is too large");
    std::vector<double> width(rows), rowCoefficients(static_cast<size_t>(rows)*order, 0.0);
    for (int row=0; row<rows; ++row) {
        int span = std::min(row/order + row%order, extended-1) - degree;
        int interval = (span%pieces + pieces)%pieces;
        width[row] = breaks[interval+1] - breaks[interval];
        if (row%order==0) rowCoefficients[static_cast<size_t>(row)*order] = 1.0;
    }
    for (int k=1; k<order; ++k) {
        for (int group=0; group<rows; group+=order) {
            double running = 0;
            for (int local=0; local<order; ++local) {
                int i = group+local;
                double* row = &rowCoefficients[static_cast<size_t>(i)*order];
                for (int j=0; j<k; ++j) row[j] = row[j]*width[i]/(k-j);
                double sum = polynomialSum(row, order);
                row[k] = running;
                running += sum;
            }
            for (int local=0; local<order; ++local) {
                double* row = &rowCoefficients[static_cast<size_t>(group+local)*order];
                for (int j=0; j<=k; ++j) row[j] /= running;
            }
        }
        for (int i=0; i<rows-degree; ++i) {
            double* row = &rowCoefficients[static_cast<size_t>(i)*order];
            for (int j=0; j<=k; ++j) row[j] -= row[static_cast<size_t>(degree)*order+j];
        }
        for (int i=0; i<rows; i+=order) rowCoefficients[static_cast<size_t>(i)*order+k] = 0;
    }
    Rcpp::NumericMatrix result(pieces*order,order);
    for (int i=0; i<pieces; ++i)
        for (int local=0; local<order; ++local) {
            int from = order*(i+1)-1 + local*degree;
            const double* row = &rowCoefficients[static_cast<size_t>(from)*order];
            double scale = 1;
            for (int j=degree; j>=0; --j) {
                result(i*order+local,j) = scale*row[j];
                scale /= width[from];
            }
        }
    return result;
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix tvfCombine(Rcpp::NumericMatrix basis, Rcpp::NumericVector weights) {
    int pieces = weights.size(), order = basis.ncol();
    Rcpp::NumericMatrix result(pieces,order);
    for (int j=0; j<order; ++j)
        for (int i=0; i<pieces; ++i) {
            double total = 0;
            // The reference sparse matrix-vector product accumulates with
            // fused multiply-add on the architecture of the F125 test.
            for (int k=0; k<order; ++k)
                total = std::fma(weights[(i+k)%pieces], basis(i*order+k,j), total);
            result(i,j) = total;
        }
    return result;
}
