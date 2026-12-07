// =============================================================================
// File: include/ibm_thermal/sparse_matrix.hpp
// Description: Sparse matrix assembly container (SparseRowMap) and cache-
//              friendly Compressed Sparse Row (CSR) matrix for fast SpMV.
// =============================================================================

#ifndef IBM_THERMAL_SPARSE_MATRIX_HPP
#define IBM_THERMAL_SPARSE_MATRIX_HPP

#include <unordered_map>
#include <vector>

namespace ibm_thermal {

/**
 * @brief Dynamic row-wise hash-map sparse matrix for flexible FEM assembly.
 *
 * Scientific Role:
 *   During element-by-element FEM stiffness assembly, nonzero entries (i, j)
 *   are accumulated in arbitrary order. SparseRowMap supports O(1) amortized
 *   entry accumulation and O(nnz) memory without precomputing the sparsity
 *   graph, before converting to immutable CSR format for high-throughput
 *   Krylov linear solves.
 */
class SparseRowMap {
 public:
  /**
   * @brief Constructs an n x n empty sparse matrix.
   *
   * Args:
   *   n: Matrix dimension (number of degrees of freedom).
   */
  explicit SparseRowMap(int n = 0);

  /**
   * @brief Accumulates value into entry A(i, j): A(i, j) += val.
   *
   * Args:
   *   i: Row index in [0, n).
   *   j: Column index in [0, n).
   *   val: Scalar contribution to add.
   */
  void add(int i, int j, double val) { rows_[static_cast<std::size_t>(i)][j] += val; }

  /// Matrix dimension n.
  int size() const { return n_; }

  /// Mutable access to row hash maps (used during Dirichlet elimination).
  std::vector<std::unordered_map<int, double>>& rows() { return rows_; }

  /// Const access to row hash maps.
  const std::vector<std::unordered_map<int, double>>& rows() const { return rows_; }

 private:
  int n_;
  std::vector<std::unordered_map<int, double>> rows_;
};

/**
 * @brief Compressed Sparse Row (CSR) matrix with sorted column indices per row.
 *
 * Memory & Performance:
 *   Stores only nonzero entries in three contiguous arrays (row_ptr, col_idx,
 *   values), providing optimal cache locality for Sparse Matrix-Vector
 *   multiplication (SpMV) and direct lower/diagonal/upper traversal for SSOR
 *   preconditioning.
 */
class CSRMatrix {
 public:
  CSRMatrix() = default;

  /**
   * @brief Converts a dynamic SparseRowMap into a sorted CSRMatrix.
   *
   * Entries with |val| <= drop_tol are omitted to keep the sparsity pattern
   * compact. Column indices within every row are sorted in ascending order,
   * and diagonal entry positions are cached for O(1) diagonal lookup.
   *
   * Args:
   *   row_map: Assembled SparseRowMap matrix.
   *   drop_tol: Threshold below which near-zero entries are dropped (default 0.0).
   *
   * Returns:
   *   Immutable CSRMatrix with sorted row entries.
   */
  static CSRMatrix fromRowMap(const SparseRowMap& row_map, double drop_tol = 0.0);

  /**
   * @brief Computes the sparse matrix-vector product y = A * x.
   *
   * Args:
   *   x: Input vector of length n.
   *   y: Output vector (resized to n and overwritten with A * x).
   */
  void multiply(const std::vector<double>& x, std::vector<double>& y) const;

  /**
   * @brief Convenience overload returning y = A * x by value.
   *
   * Args:
   *   x: Input vector of length n.
   *
   * Returns:
   *   Result vector y = A * x.
   */
  std::vector<double> multiply(const std::vector<double>& x) const;

  /**
   * @brief Checks whether the matrix is symmetric within absolute tolerance tol.
   *
   * Args:
   *   tol: Maximum allowed |A(i, j) - A(j, i)| (default 1e-10).
   *
   * Returns:
   *   True if |A(i, j) - A(j, i)| <= tol for all entries, false otherwise.
   */
  bool isSymmetric(double tol = 1e-10) const;

  /// Matrix dimension n.
  int size() const { return n_; }

  /// Total number of stored nonzero entries.
  int nnz() const { return static_cast<int>(values_.size()); }

  /// Raw CSR arrays (read-only).
  const std::vector<int>& rowPtr() const { return row_ptr_; }
  const std::vector<int>& colIdx() const { return col_idx_; }
  const std::vector<double>& values() const { return values_; }

  /// Diagonal value A(i, i) for row i (0.0 if absent).
  double diagonal(int i) const { return diag_[static_cast<std::size_t>(i)]; }

 private:
  int n_ = 0;
  std::vector<int> row_ptr_;
  std::vector<int> col_idx_;
  std::vector<double> values_;
  std::vector<double> diag_;
};

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_SPARSE_MATRIX_HPP
