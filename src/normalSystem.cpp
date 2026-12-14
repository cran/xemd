// SPDX-License-Identifier: AGPL-3.0-or-later
#include <Rcpp.h>
#include <slu_ddefs.h>
#include <algorithm>
#include <cmath>
#include <vector>

// The CSC columns of basis contain the active weights of each sample.
// Its transpose gives the samples in ascending order for each weight.
// [[Rcpp::export(rng = false)]]
Rcpp::List tvfNormalSystem(Rcpp::S4 basis, Rcpp::S4 transpose, Rcpp::NumericVector signal) {
    Rcpp::IntegerVector samplePtr = basis.slot("p"), weightIndex = basis.slot("i");
    Rcpp::NumericVector basisValue = basis.slot("x");
    Rcpp::IntegerVector weightPtr = transpose.slot("p"), sampleIndex = transpose.slot("i");
    Rcpp::NumericVector transValue = transpose.slot("x");
    const int n = weightPtr.size() - 1;
    if (signal.size() != samplePtr.size() - 1) Rcpp::stop("signal and basis dimensions differ");

    Rcpp::NumericVector rhs(n);
    Rcpp::IntegerVector rowPtr(n + 1);
    std::vector<int> colIndex, used(n, -1), touched;
    std::vector<double> values, sums(n);
    for (int i = 0; i < n; ++i) {
        touched.clear();
        double right = 0;
        for (int k = weightPtr[i]; k < weightPtr[i+1]; ++k) {
            const int sample = sampleIndex[k];
            const double left = transValue[k];
            if (signal[sample] != 0) right = std::fma(left, signal[sample], right);
            for (int m = samplePtr[sample]; m < samplePtr[sample+1]; ++m) {
                const int j = weightIndex[m];
                if (used[j] != i) {
                    used[j] = i;
                    touched.push_back(j);
                    sums[j] = 0;
                }
                sums[j] = std::fma(left, basisValue[m], sums[j]);
            }
        }
        rhs[i] = right;
        std::sort(touched.begin(), touched.end());
        for (int j : touched) {
            if (sums[j] != 0) {
                colIndex.push_back(j);
                values.push_back(sums[j]);
            }
        }
        if (values.size() > INT_MAX) Rcpp::stop("Gram matrix exceeds 32-bit sparse index capacity");
        rowPtr[i+1] = static_cast<int>(values.size());
    }
    return Rcpp::List::create(Rcpp::_["p"]=rowPtr, Rcpp::_["j"]=colIndex,
                              Rcpp::_["x"]=values, Rcpp::_["rhs"]=rhs);
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector tvfSuperLU(Rcpp::List system) {
    Rcpp::IntegerVector ptr = system["p"], index = system["j"];
    Rcpp::NumericVector values = system["x"], rhs = system["rhs"];
    Rcpp::NumericVector answer = Rcpp::clone(rhs);
    const int n = rhs.size();
    std::vector<int> rowPermutation(n), colPermutation(n);
    NRformat csr = {static_cast<int>(values.size()), values.begin(), index.begin(), ptr.begin()};
    DNformat dense = {n, answer.begin()};
    SuperMatrix gram = {SLU_NR, SLU_D, SLU_GE, n, n, &csr};
    SuperMatrix b = {SLU_DN, SLU_D, SLU_GE, n, 1, &dense};
    SuperMatrix lower{}, upper{};
    superlu_options_t options;
    set_default_options(&options);
    SuperLUStat_t stats;
    StatInit(&stats);
    int info = 0;
    dgssv(&options, &gram, colPermutation.data(), rowPermutation.data(), &lower,
          &upper, &b, &stats, &info);
    StatFree(&stats);
    if (lower.Store) Destroy_SuperNode_Matrix(&lower);
    if (upper.Store) Destroy_CompCol_Matrix(&upper);
    if (info != 0) Rcpp::stop("SuperLU dgssv returned info=%d", info);
    return answer;
}
