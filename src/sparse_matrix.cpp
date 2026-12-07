// =============================================================================
// File: src/sparse_matrix.cpp
// Description: Implementation of SparseRowMap and CSRMatrix with sorted columns
//              and cache-friendly SpMV.
// =============================================================================

#include "ibm_thermal/sparse_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace ibm_thermal {

SparseRowMap::SparseRowMap(int n) : n_(n), rows_(static_cast<std::size_t>(n)) {}

CSRMatrix CSRMatrix::fromRowMap(const SparseRowMap& row_map, double drop_tol) {
  CSRMatrix csr;
  csr.n_ = row_map.size();
  csr.row_ptr_.assign(static_cast<std::size_t>(csr.n_ + 1), 0);
  csr.diag_.assign(static_cast<std::size_t>(csr.n_), 0.0);

  const auto& rows = row_map.rows();

  // First pass: estimate total nnz to avoid reallocations.
  std::size_t total_nnz = 0;
  for (int i = 0; i < csr.n_; ++i) {
    total_nnz += rows[static_cast<std::size_t>(i)].size();
  }
  csr.col_idx_.reserve(total_nnz);
  csr.values_.reserve(total_nnz);

  std::vector<std::pair<int, double>> sorted_row;
  for (int i = 0; i < csr.n_; ++i) {
    csr.row_ptr_[static_cast<std::size_t>(i)] =
        static_cast<int>(csr.col_idx_.size());

    sorted_row.clear();
    sorted_row.reserve(rows[static_cast<std::size_t>(i)].size());
    for (const auto& kv : rows[static_cast<std::size_t>(i)]) {
      if (kv.first == i || std::abs(kv.second) > drop_tol) {
        sorted_row.push_back(kv);
      }
    }
    std::sort(sorted_row.begin(), sorted_row.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });

    for (const auto& kv : sorted_row) {
      csr.col_idx_.push_back(kv.first);
      csr.values_.push_back(kv.second);
      if (kv.first == i) {
        csr.diag_[static_cast<std::size_t>(i)] = kv.second;
      }
    }
  }
  csr.row_ptr_[static_cast<std::size_t>(csr.n_)] =
      static_cast<int>(csr.col_idx_.size());
  return csr;
}

void CSRMatrix::multiply(const std::vector<double>& x,
                         std::vector<double>& y) const {
  if (static_cast<int>(x.size()) != n_) {
    throw std::invalid_argument("CSRMatrix::multiply: vector dimension mismatch.");
  }
  y.assign(static_cast<std::size_t>(n_), 0.0);
  for (int i = 0; i < n_; ++i) {
    double sum = 0.0;
    const int start = row_ptr_[static_cast<std::size_t>(i)];
    const int end = row_ptr_[static_cast<std::size_t>(i + 1)];
    for (int k = start; k < end; ++k) {
      sum += values_[static_cast<std::size_t>(k)] *
             x[static_cast<std::size_t>(col_idx_[static_cast<std::size_t>(k)])];
    }
    y[static_cast<std::size_t>(i)] = sum;
  }
}

std::vector<double> CSRMatrix::multiply(const std::vector<double>& x) const {
  std::vector<double> y;
  multiply(x, y);
  return y;
}

bool CSRMatrix::isSymmetric(double tol) const {
  for (int i = 0; i < n_; ++i) {
    const int start = row_ptr_[static_cast<std::size_t>(i)];
    const int end = row_ptr_[static_cast<std::size_t>(i + 1)];
    for (int k = start; k < end; ++k) {
      int j = col_idx_[static_cast<std::size_t>(k)];
      if (j <= i) continue;  // Only check upper triangle once.
      double a_ij = values_[static_cast<std::size_t>(k)];

      // Binary search for column i in sorted row j.
      const int j_start = row_ptr_[static_cast<std::size_t>(j)];
      const int j_end = row_ptr_[static_cast<std::size_t>(j + 1)];
      auto it = std::lower_bound(col_idx_.begin() + j_start,
                                 col_idx_.begin() + j_end, i);
      double a_ji = 0.0;
      if (it != col_idx_.begin() + j_end && *it == i) {
        a_ji = values_[static_cast<std::size_t>(it - col_idx_.begin())];
      }
      if (std::abs(a_ij - a_ji) > tol) return false;
    }
  }
  return true;
}

}  // namespace ibm_thermal
