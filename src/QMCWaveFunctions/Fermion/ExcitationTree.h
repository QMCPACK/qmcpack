//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_EXCITATION_TREE_H
#define QMCPLUSPLUS_EXCITATION_TREE_H

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include "OhmmsPETE/OhmmsMatrix.h"
#include "OhmmsPETE/OhmmsVector.h"

namespace qmcplusplus
{
/** Level-by-level (BFS) shared-prefix minor DAG ("excitation tree") for
 *  fast determinant, reverse-mode adjoint (cofactor), and forward-mode tangent
 *  evaluation over a multi-Slater determinant expansion.
 *
 *  Each node at excitation level l >= 1 represents a sorted (rows, cols) minor
 *  M(R, C) = det(T_{R, C}) of size l x l.
 *  Nodes at level l >= 2 expand along their last row r = R[l - 1]:
 *    M(R, C) = sum_{j=0}^{l-1} (-1)^{(l - 1) + j} * T(r, C[j]) * M(R \ {r}, C \ {C[j]})
 *  Deduplicating parent minors across determinants shares intermediate minors
 *  and reverse-mode adjoints across triples, quadruples, and higher excitations.
 *
 *  All topology arrays are flat, contiguous, and grouped by level (zero pointers
 *  or recursion), making the layout cache-friendly on CPU and ready for GPU offload.
 */
template<typename RealType>
class ExcitationTree
{
public:
  static constexpr int MaxTreeLevel = 6;

  void build(const std::vector<int>& det_data_packed, const std::vector<RealType>& det_signs)
  {
    const size_t ndets = det_signs.size();
    det_node_.assign(ndets, -1);
    det_tree_sign_.assign(ndets, RealType(0));

    // Find max excitation level handled by the Laplace DAG (<= MaxTreeLevel)
    max_level_ = 0;
    for (size_t k = 0, off = 0; k < ndets; ++k)
    {
      const int n = det_data_packed[off];
      if (n <= MaxTreeLevel)
        max_level_ = std::max(max_level_, n);
      off += static_cast<size_t>(3 * n + 1);
    }

    if (max_level_ == 0)
    {
      level_offsets_.assign(2, 0);
      node_last_row_.clear();
      node_col1_.clear();
      level_col_offsets_.assign(2, 0);
      node_cols_.clear();
      node_parents_.clear();
      num_nodes_ = 0;
      if (ndets > 0)
        det_tree_sign_[0] = det_signs[0];
      return;
    }

    // Key for deduplicating minors at each level: sorted (rows, cols)
    using MinorKey = std::pair<std::vector<int>, std::vector<int>>;
    struct TempNode
    {
      int last_row = 0;
      std::vector<int> cols;
      std::vector<int> parents; // local indices within level (l - 1)
    };

    std::vector<std::map<MinorKey, int>> level_maps(max_level_ + 1);
    std::vector<std::vector<TempNode>> level_nodes(max_level_ + 1);

    auto get_or_add = [&](int level, const MinorKey& key) -> int {
      auto& lmap = level_maps[level];
      auto it    = lmap.find(key);
      if (it != lmap.end())
        return it->second;
      const int local_id = static_cast<int>(level_nodes[level].size());
      lmap.emplace(key, local_id);
      TempNode tn;
      tn.last_row = key.first.back();
      tn.cols     = key.second;
      if (level >= 2)
        tn.parents.resize(level, -1);
      level_nodes[level].push_back(std::move(tn));
      return local_id;
    };

    auto sort_with_parity = [](std::vector<int>& v) -> RealType {
      RealType parity(1);
      for (size_t i = 1; i < v.size(); ++i)
      {
        const int key = v[i];
        size_t j      = i;
        while (j > 0 && v[j - 1] > key)
        {
          v[j] = v[j - 1];
          --j;
          parity = -parity;
        }
        v[j] = key;
      }
      return parity;
    };

    // 1. Insert all unique determinants at their excitation levels
    std::vector<int> det_local_id(ndets, -1);
    std::vector<int> det_level(ndets, 0);
    for (size_t k = 0, off = 0; k < ndets; ++k)
    {
      const int n  = det_data_packed[off];
      det_level[k] = n;
      if (n == 0)
      {
        det_tree_sign_[k] = det_signs[k];
      }
      else if (n <= MaxTreeLevel)
      {
        std::vector<int> rows(det_data_packed.begin() + off + 1, det_data_packed.begin() + off + 1 + n);
        std::vector<int> cols(det_data_packed.begin() + off + 1 + n, det_data_packed.begin() + off + 1 + 2 * n);
        const RealType p_r = sort_with_parity(rows);
        const RealType p_c = sort_with_parity(cols);
        det_tree_sign_[k]  = det_signs[k] * p_r * p_c;
        det_local_id[k]    = get_or_add(n, MinorKey{rows, cols});
      }
      off += static_cast<size_t>(3 * n + 1);
    }

    // 2. Top-down parent generation from max_level_ down to 2
    for (int l = max_level_; l >= 2; --l)
    {
      // Build key vector in local_id order so we can iterate deterministically
      std::vector<MinorKey> keys_l(level_nodes[l].size());
      for (const auto& [key, lid] : level_maps[l])
        keys_l[lid] = key;

      for (size_t u = 0; u < keys_l.size(); ++u)
      {
        const auto& rows = keys_l[u].first;
        const auto& cols = keys_l[u].second;
        std::vector<int> p_rows(rows.begin(), rows.end() - 1);
        std::vector<int> p_cols(l - 1);
        for (int j = 0; j < l; ++j)
        {
          int dst = 0;
          for (int c = 0; c < l; ++c)
            if (c != j)
              p_cols[dst++] = cols[c];
          level_nodes[l][u].parents[j] = get_or_add(l - 1, MinorKey{p_rows, p_cols});
        }
      }
    }

    // 3. Flatten into contiguous BFS level-by-level arrays
    level_offsets_.assign(max_level_ + 2, 0);
    for (int l = 1; l <= max_level_; ++l)
      level_offsets_[l + 1] = level_offsets_[l] + static_cast<int>(level_nodes[l].size());
    num_nodes_ = level_offsets_[max_level_ + 1];

    node_last_row_.resize(num_nodes_);
    node_col1_.resize(level_offsets_[2]);

    level_col_offsets_.assign(max_level_ + 2, 0);
    for (int l = 2; l <= max_level_; ++l)
      level_col_offsets_[l + 1] = level_col_offsets_[l] + static_cast<int>(level_nodes[l].size()) * l;
    const int total_edges = level_col_offsets_[max_level_ + 1];

    node_cols_.resize(total_edges);
    node_parents_.resize(total_edges);

    for (int u = 0; u < static_cast<int>(level_nodes[1].size()); ++u)
    {
      node_last_row_[u] = level_nodes[1][u].last_row;
      node_col1_[u]     = level_nodes[1][u].cols[0];
    }

    for (int l = 2; l <= max_level_; ++l)
    {
      const int base_u    = level_offsets_[l];
      const int base_par  = level_offsets_[l - 1];
      const int base_edge = level_col_offsets_[l];
      const int n_l       = static_cast<int>(level_nodes[l].size());
      for (int u = 0; u < n_l; ++u)
      {
        node_last_row_[base_u + u] = level_nodes[l][u].last_row;
        for (int j = 0; j < l; ++j)
        {
          node_cols_[base_edge + u * l + j]    = level_nodes[l][u].cols[j];
          node_parents_[base_edge + u * l + j] = base_par + level_nodes[l][u].parents[j];
        }
      }
    }

    for (size_t k = 0; k < ndets; ++k)
    {
      const int l = det_level[k];
      if (l >= 1 && l <= MaxTreeLevel)
        det_node_[k] = level_offsets_[l] + det_local_id[k];
    }
  }

  int getNumNodes() const { return num_nodes_; }
  int getMaxLevel() const { return max_level_; }

  /** Forward pass: compute minor values for all nodes in the DAG. */
  template<typename T>
  void evaluateForward(const Matrix<T>& table, std::vector<T>& node_val) const
  {
    if (num_nodes_ == 0)
      return;

    const int n1 = level_offsets_[2];
    for (int u = 0; u < n1; ++u)
      node_val[u] = table(node_last_row_[u], node_col1_[u]);

    for (int l = 2; l <= max_level_; ++l)
    {
      const int base_u    = level_offsets_[l];
      const int n_l       = level_offsets_[l + 1] - base_u;
      const int base_edge = level_col_offsets_[l];
      const bool start_pos = ((l - 1) & 1) == 0;

      for (int u = 0; u < n_l; ++u)
      {
        const T* T_row     = table[node_last_row_[base_u + u]];
        const int* cols    = node_cols_.data() + base_edge + u * l;
        const int* parents = node_parents_.data() + base_edge + u * l;

        T acc(0);
        bool pos = start_pos;
        for (int j = 0; j < l; ++j)
        {
          const T term = T_row[cols[j]] * node_val[parents[j]];
          acc          = pos ? (acc + term) : (acc - term);
          pos          = !pos;
        }
        node_val[base_u + u] = acc;
      }
    }
  }

  /** Forward pass + gather determinant ratios D_k / D_0. */
  template<typename T>
  void evaluateRatios(const Matrix<T>& table, std::vector<T>& node_val, Vector<T>& ratios_out) const
  {
    evaluateForward(table, node_val);
    const size_t ndets = det_node_.size();
    ratios_out[0]      = T(1);
    for (size_t k = 1; k < ndets; ++k)
      if (const int u = det_node_[k]; u >= 0)
        ratios_out[k] = static_cast<T>(det_tree_sign_[k]) * node_val[u];
  }

  /** Forward + reverse-mode AD pass: computes R = sum_k eff_C[k] * (D_k / D_0)
   *  and G_out(I, v) = dR / dT(I, v). Optionally updates ratios_out in the same pass.
   */
  template<typename T>
  T evaluateAdjoint(const Matrix<T>& table,
                    const Vector<T>& eff_C,
                    bool recompute_ratios,
                    std::vector<T>& node_val,
                    std::vector<T>& node_adj,
                    Vector<T>& ratios_out,
                    Matrix<T>& G_out) const
  {
    G_out = T(0);
    if (recompute_ratios)
      ratios_out[0] = T(1);

    T R_acc = eff_C[0];
    if (num_nodes_ == 0)
      return R_acc;

    evaluateForward(table, node_val);
    std::fill(node_adj.begin(), node_adj.end(), T(0));

    const size_t ndets = det_node_.size();
    for (size_t k = 1; k < ndets; ++k)
    {
      const int u = det_node_[k];
      if (u < 0)
        continue;
      const T s_k = static_cast<T>(det_tree_sign_[k]);
      const T r_k = s_k * node_val[u];
      if (recompute_ratios)
        ratios_out[k] = r_k;
      const T c_k = eff_C[k];
      if (c_k != T(0))
      {
        R_acc += c_k * r_k;
        node_adj[u] += c_k * s_k;
      }
    }

    // Reverse-mode AD from max_level_ down to 2
    for (int l = max_level_; l >= 2; --l)
    {
      const int base_u     = level_offsets_[l];
      const int n_l        = level_offsets_[l + 1] - base_u;
      const int base_edge  = level_col_offsets_[l];
      const bool start_pos = ((l - 1) & 1) == 0;

      for (int u = 0; u < n_l; ++u)
      {
        const T adj_u = node_adj[base_u + u];
        if (adj_u == T(0))
          continue;

        const int r        = node_last_row_[base_u + u];
        const T* T_row     = table[r];
        T* G_row           = G_out[r];
        const int* cols    = node_cols_.data() + base_edge + u * l;
        const int* parents = node_parents_.data() + base_edge + u * l;

        bool pos = start_pos;
        for (int j = 0; j < l; ++j)
        {
          const T w    = pos ? adj_u : -adj_u;
          const int pj = parents[j];
          G_row[cols[j]] += w * node_val[pj];
          node_adj[pj] += w * T_row[cols[j]];
          pos = !pos;
        }
      }
    }

    // Accumulate level-1 adjoints into G_out
    const int n1 = level_offsets_[2];
    for (int u = 0; u < n1; ++u)
      G_out(node_last_row_[u], node_col1_[u]) += node_adj[u];

    return R_acc;
  }

  /** Forward-mode AD (tangent) pass for a general one-body operator (k0, dT):
   *  Computes k_dets_out[k] = s_k * (det(T^{(k)}) * k0 + d/deps det(T^{(k)} + eps * dT^{(k)})|_{eps=0})
   *  for all unique determinants k in O(sum_l l * N_l).
   */
  template<typename T>
  void evaluateForwardTangent(const Matrix<T>& table,
                              const Matrix<T>& dT,
                              T k0,
                              std::vector<T>& node_val,
                              std::vector<T>& node_dval,
                              Vector<T>& k_dets_out) const
  {
    evaluateForwardTangentImpl(
        table, [&](int r, int c) { return dT(r, c); }, k0, node_val, node_dval, k_dets_out);
  }

  /** Forward-mode AD (tangent) pass for a rank-1 perturbation dT(r, c) = a[r] * b[c]
   *  with scalar reference factor r0, without materializing dT:
   *  Computes det_ratios_out[k] = s_k * (det(T^{(k)}) * r0 + tr(cof(T^{(k)})^T * (a b^T)^{(k)})).
   */
  template<typename T>
  void evaluateForwardRank1(const Matrix<T>& table,
                            const T* a,
                            const T* b,
                            T r0,
                            std::vector<T>& node_val,
                            std::vector<T>& node_dval,
                            Vector<T>& det_ratios_out) const
  {
    evaluateForwardTangentImpl(
        table, [a, b](int r, int c) { return a[r] * b[c]; }, r0, node_val, node_dval, det_ratios_out);
  }

private:
  template<typename T, typename DTElementFn>
  void evaluateForwardTangentImpl(const Matrix<T>& table,
                                  DTElementFn&& dT_at,
                                  T k0,
                                  std::vector<T>& node_val,
                                  std::vector<T>& node_dval,
                                  Vector<T>& k_dets_out) const
  {
    const size_t ndets = det_node_.size();
    k_dets_out.resize(ndets);
    k_dets_out[0] = k0;
    if (num_nodes_ == 0)
      return;

    const int n1 = level_offsets_[2];
    for (int u = 0; u < n1; ++u)
    {
      const int r  = node_last_row_[u];
      const int c  = node_col1_[u];
      node_val[u]  = table(r, c);
      node_dval[u] = dT_at(r, c);
    }

    for (int l = 2; l <= max_level_; ++l)
    {
      const int base_u     = level_offsets_[l];
      const int n_l        = level_offsets_[l + 1] - base_u;
      const int base_edge  = level_col_offsets_[l];
      const bool start_pos = ((l - 1) & 1) == 0;

      for (int u = 0; u < n_l; ++u)
      {
        const int r        = node_last_row_[base_u + u];
        const T* T_row     = table[r];
        const int* cols    = node_cols_.data() + base_edge + u * l;
        const int* parents = node_parents_.data() + base_edge + u * l;

        T val_acc(0);
        T dval_acc(0);
        bool pos = start_pos;
        for (int j = 0; j < l; ++j)
        {
          const int c  = cols[j];
          const int pj = parents[j];
          const T t_v  = T_row[c] * node_val[pj];
          const T t_dv = dT_at(r, c) * node_val[pj] + T_row[c] * node_dval[pj];
          val_acc      = pos ? (val_acc + t_v) : (val_acc - t_v);
          dval_acc     = pos ? (dval_acc + t_dv) : (dval_acc - t_dv);
          pos          = !pos;
        }
        node_val[base_u + u]  = val_acc;
        node_dval[base_u + u] = dval_acc;
      }
    }

    for (size_t k = 1; k < ndets; ++k)
      if (const int u = det_node_[k]; u >= 0)
        k_dets_out[k] = static_cast<T>(det_tree_sign_[k]) * (node_val[u] * k0 + node_dval[u]);
  }
  int max_level_ = 0;
  int num_nodes_ = 0;

  // level_offsets_[l]..level_offsets_[l+1] is the range of node IDs at level l (1 <= l <= max_level_)
  std::vector<int> level_offsets_;
  std::vector<int> node_last_row_;
  std::vector<int> node_col1_;

  // level_col_offsets_[l]..level_col_offsets_[l+1] stores flat (cols, parents) of stride l for level l >= 2
  std::vector<int> level_col_offsets_;
  std::vector<int> node_cols_;
  std::vector<int> node_parents_;

  // Per-determinant mapping into the DAG
  std::vector<int> det_node_;
  std::vector<RealType> det_tree_sign_;
};

} // namespace qmcplusplus
#endif
