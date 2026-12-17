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
 *  @par Mathematical formulation
 *  Given the packed table matrix \f$ T = M_0^{-1} M_{\text{virt}} \f$, each
 *  unique excited determinant \f$ k \ge 1 \f$ of excitation level \f$ n_k \f$
 *  has ratio \f$ D_k / D_0 = s_k \det(T^{(k)}) \f$.
 *  After ordering the row indices \f$ R_k = (r_0 \prec \dots \prec r_{n_k-1}) \f$
 *  by descending excitation frequency (ties broken by ascending index, so the
 *  most-frequently excited holes stay in shared lower-level prefixes and the
 *  least-frequently excited hole is peeled off first) and sorting the packed
 *  virtual column indices \f$ C_k = (c_0 < \dots < c_{n_k-1}) \f$ (folding the
 *  insertion-sort swap parities into \c det_tree_sign_[k]), each node at level
 *  \f$ l \ge 1 \f$ represents the \f$ l \times l \f$ minor
 *  \f$ M(R, C) = \det(T_{R, C}) \f$.
 *  Nodes at level \f$ l \ge 2 \f$ expand along their last row \f$ r = R[l - 1] \f$
 *  via division-free Laplace expansion:
 *  \f[
 *    M(R, C) = \sum_{j=0}^{l-1} (-1)^{(l - 1) + j}\, T(r, C[j])\,
 *              M\bigl(R \setminus \{r\},\, C \setminus \{C[j]\}\bigr).
 *  \f]
 *  Deduplicating parent minors across determinants shares intermediate minors
 *  and reverse-mode adjoints across determinants with common hole/particle prefixes.
 *
 *  @par Adaptive hybrid cutoff (\c MinDagLevel = 6)
 *  An isolated \f$ n \f$-fold excitation generates \f$ \sum_{l=1}^{n} \binom{n}{l} = 2^n - 1 \f$
 *  Laplace nodes and \f$ n 2^{n-1} - n \f$ edges, costing \f$ 6(n 2^{n-1} - n) \f$
 *  flops for forward + reverse-mode adjoint versus \f$ \sim 2 n^3 \f$ flops
 *  (plus LAPACK call and pivoting overhead) for LU + inverse. However, when
 *  \f$ M_l \f$ determinants at level \f$ l \f$ heavily share lower-level minors,
 *  the marginal DAG cost drops toward \f$ 6 l \f$ flops/det while LU stays
 *  \f$ 2 l^3 \f$ flops/det.
 *
 *  Therefore, \c build() always admits levels \f$ 1 \le l \le \text{MinDagLevel} \f$
 *  and tentatively expands each higher level \f$ l > \text{MinDagLevel} \f$ against
 *  an amortized LU-equivalent edge budget \f$ M_l \cdot \lfloor l^3 / 3 \rfloor \f$.
 *  If a level fits within its budget it is committed to the DAG; otherwise expansion
 *  aborts immediately and all determinants with \f$ n_k > \text{getMaxLevel()} \f$
 *  are left for the caller's \f$ O(n_k^3) \f$ LU fallback. Because unique determinants
 *  are ordered by non-decreasing excitation level and inserted before intermediate-only
 *  parent nodes, level-\f$ l \f$ determinants occupy a contiguous prefix of level
 *  \f$ l \f$ nodes (\c level_det_counts_[l]), avoiding a per-determinant node
 *  indirection array.
 *
 *  @par Data layout and thread safety
 *  All topology arrays are flat, contiguous, and grouped by BFS level (zero
 *  pointers or function recursion). After \c build(), the tree is immutable and
 *  safe to share across walker clones; callers supply per-walker scratch vectors
 *  (\c node_val, \c node_adj / \c node_dval) sized to \c getNumNodes().
 */
template<typename RealType>
class ExcitationTree
{
public:
  /** Excitation levels up to MinDagLevel are always routed to the Laplace DAG;
   *  higher levels are admitted only if their newly added DAG edges fit within
   *  the amortized LU-equivalent budget M_l * (l^3 / 3).
   */
  static constexpr int MinDagLevel = 6;

  /** Build the immutable BFS minor DAG from packed determinant excitation data.
   *
   *  @param det_data_packed Flat excitation list with unique determinants ordered
   *         by non-decreasing excitation level (reference det k = 0 first) and
   *         virtual column indices already packed into [0, n_virt). Each entry has
   *         format: [n, row_0..row_{n-1}, col_0..col_{n-1}, row_0..row_{n-1}].
   *  @param max_input_level Maximum excitation level present in det_data_packed.
   *  @param det_signs Fermionic sign s_k in {+1, -1} for each unique determinant k.
   */
  void build(const std::vector<int>& det_data_packed, int max_input_level, const std::vector<RealType>& det_signs)
  {
    const size_t ndets = det_signs.size();
    det_tree_sign_.assign(ndets, RealType(0));

    auto clear_empty = [&]() {
      max_level_ = 0;
      num_nodes_ = 0;
      level_offsets_.assign(2, 0);
      level_det_counts_.assign(1, 0);
      node_last_row_.clear();
      node_col1_.clear();
      level_col_offsets_.assign(2, 0);
      node_cols_.clear();
      node_parents_.clear();
    };

    if (max_input_level == 0)
    {
      if (ndets > 0)
        det_tree_sign_[0] = det_signs[0];
      clear_empty();
      return;
    }

    // Pass 1: group determinant offsets by level and count per-row excitation frequencies
    // for prefix-sharing row ordering.
    std::vector<size_t> row_freq;
    std::vector<std::vector<std::pair<size_t, size_t>>> dets_by_level(static_cast<size_t>(max_input_level + 1));
#ifndef NDEBUG
    int prev_n               = 0;
    int discovered_max_level = 0;
#endif
    for (size_t k = 0, off = 0; k < ndets; ++k)
    {
      const int n = det_data_packed[off];
#ifndef NDEBUG
      assert(n >= prev_n && n <= max_input_level);
      prev_n               = n;
      discovered_max_level = std::max(discovered_max_level, n);
#endif
      if (n == 0)
      {
        assert(k == 0);
        det_tree_sign_[k] = det_signs[k];
      }
      else
      {
        dets_by_level[n].emplace_back(k, off);
        for (int i = 0; i < n; ++i)
        {
          const size_t r = static_cast<size_t>(det_data_packed[off + 1 + i]);
          if (r >= row_freq.size())
            row_freq.resize(r + 1, 0);
          ++row_freq[r];
        }
      }
      off += static_cast<size_t>(3 * n + 1);
    }
    assert(discovered_max_level == max_input_level);

    // Order rows by descending excitation frequency (ties by ascending index) so
    // the most common holes stay in shared lower-level prefixes and rarer holes
    // are peeled off first at rows.back().
    auto row_less = [&row_freq](int a, int b) {
      return row_freq[a] > row_freq[b] || (row_freq[a] == row_freq[b] && a < b);
    };

    auto sort_with_parity = [](std::vector<int>& v, auto&& less) -> RealType {
      RealType parity(1);
      for (size_t i = 1; i < v.size(); ++i)
      {
        const int key = v[i];
        size_t j      = i;
        while (j > 0 && less(key, v[j - 1]))
        {
          v[j] = v[j - 1];
          --j;
          parity = -parity;
        }
        v[j] = key;
      }
      return parity;
    };

    // Key for deduplicating minors at each level: sorted (rows, cols)
    using MinorKey = std::pair<std::vector<int>, std::vector<int>>;
    struct TempNode
    {
      int last_row = 0;
      std::vector<int> cols;
      std::vector<int> parents; // local indices within level (l - 1)
    };

    std::vector<std::map<MinorKey, int>> level_maps(max_input_level + 1);
    std::vector<std::vector<TempNode>> level_nodes(max_input_level + 1);
    std::vector<int> level_det_cnt(max_input_level + 1, 0);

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

    // 1. Always admit levels 1..min(max_input_level, MinDagLevel)
    const int base_max = std::min(max_input_level, MinDagLevel);
    max_level_         = 0;
    for (int l = 1; l <= base_max; ++l)
    {
      if (dets_by_level[l].empty())
        continue;
      max_level_ = l;
      for (const auto& [k, off] : dets_by_level[l])
      {
        std::vector<int> rows(det_data_packed.begin() + off + 1, det_data_packed.begin() + off + 1 + l);
        std::vector<int> cols(det_data_packed.begin() + off + 1 + l, det_data_packed.begin() + off + 1 + 2 * l);
        const RealType p_r             = sort_with_parity(rows, row_less);
        const RealType p_c             = sort_with_parity(cols, std::less<int>{});
        det_tree_sign_[k]              = det_signs[k] * p_r * p_c;
        [[maybe_unused]] const int lid = get_or_add(l, MinorKey{rows, cols});
        assert(lid == level_det_cnt[l]);
        ++level_det_cnt[l];
      }
    }

    // Top-down parent generation for the unconditionally admitted levels
    for (int l = max_level_; l >= 2; --l)
    {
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

    // 2. Tentatively admit higher levels l > MinDagLevel when amortized edge cost beats O(l^3) LU
    for (int l = MinDagLevel + 1; l <= max_input_level; ++l)
    {
      if (dets_by_level[l].empty())
        continue;

      const size_t M_l         = dets_by_level[l].size();
      const size_t edge_budget = M_l * (static_cast<size_t>(l) * l * l / 3);
      size_t new_edges         = 0;
      bool aborted             = false;

      std::vector<std::map<MinorKey, int>> tent_maps(l + 1);
      std::vector<std::vector<TempNode>> tent_nodes(l + 1);
      std::vector<std::vector<MinorKey>> tent_keys(l + 1);
      std::vector<std::pair<size_t, RealType>> tent_signs;
      tent_signs.reserve(M_l);

      auto get_or_add_tent = [&](int lv, const MinorKey& key) -> int {
        if (auto it = level_maps[lv].find(key); it != level_maps[lv].end())
          return it->second;
        auto& tmap = tent_maps[lv];
        if (auto it = tmap.find(key); it != tmap.end())
          return it->second;

        if (lv >= 2)
        {
          new_edges += static_cast<size_t>(lv);
          if (new_edges > edge_budget)
          {
            aborted = true;
            return -1;
          }
        }
        const int local_id = static_cast<int>(level_nodes[lv].size() + tent_nodes[lv].size());
        tmap.emplace(key, local_id);
        tent_keys[lv].push_back(key);
        TempNode tn;
        tn.last_row = key.first.back();
        tn.cols     = key.second;
        if (lv >= 2)
          tn.parents.resize(lv, -1);
        tent_nodes[lv].push_back(std::move(tn));
        return local_id;
      };

      for (const auto& [k, off] : dets_by_level[l])
      {
        std::vector<int> rows(det_data_packed.begin() + off + 1, det_data_packed.begin() + off + 1 + l);
        std::vector<int> cols(det_data_packed.begin() + off + 1 + l, det_data_packed.begin() + off + 1 + 2 * l);
        const RealType p_r = sort_with_parity(rows, row_less);
        const RealType p_c = sort_with_parity(cols, std::less<int>{});
        tent_signs.emplace_back(k, det_signs[k] * p_r * p_c);
        get_or_add_tent(l, MinorKey{rows, cols});
        if (aborted)
          break;
      }

      for (int lv = l; lv >= 2 && !aborted; --lv)
      {
        for (size_t ti = 0; ti < tent_keys[lv].size() && !aborted; ++ti)
        {
          const auto& rows = tent_keys[lv][ti].first;
          const auto& cols = tent_keys[lv][ti].second;
          std::vector<int> p_rows(rows.begin(), rows.end() - 1);
          std::vector<int> p_cols(lv - 1);
          for (int j = 0; j < lv; ++j)
          {
            int dst = 0;
            for (int c = 0; c < lv; ++c)
              if (c != j)
                p_cols[dst++] = cols[c];
            tent_nodes[lv][ti].parents[j] = get_or_add_tent(lv - 1, MinorKey{p_rows, p_cols});
            if (aborted)
              break;
          }
        }
      }

      if (aborted)
        break;

      // Commit level l into the DAG
      for (int lv = 1; lv <= l; ++lv)
      {
        for (const auto& [key, lid] : tent_maps[lv])
          level_maps[lv].emplace(key, lid);
        for (auto& tn : tent_nodes[lv])
          level_nodes[lv].push_back(std::move(tn));
      }
      for (const auto& [k, s] : tent_signs)
        det_tree_sign_[k] = s;
      level_det_cnt[l] = static_cast<int>(M_l);
      max_level_       = l;
    }

    if (max_level_ == 0)
    {
      clear_empty();
      return;
    }

    // 3. Flatten into contiguous BFS level-by-level arrays
    level_offsets_.assign(max_level_ + 2, 0);
    level_det_counts_.assign(level_det_cnt.begin(), level_det_cnt.begin() + max_level_ + 1);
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
  }

  /** Total number of deduplicated minor nodes across levels 1..getMaxLevel(). */
  int getNumNodes() const { return num_nodes_; }
  /** Maximum excitation level present in the DAG (<= MaxTreeLevel). */
  int getMaxLevel() const { return max_level_; }

  /** Bottom-up forward pass (levels 1 -> max_level_): computes minor values M_u
   *  for every node u in the DAG in 2*l flops per level-l node.
   *
   *  @param table Packed table matrix T of shape (N_e, N_virt).
   *  @param node_val Per-walker output buffer of size >= getNumNodes().
   */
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

  /** Forward pass + gather determinant ratios D_k / D_0 for k = 0 and all
   *  determinants with 1 <= n_k <= getMaxLevel() (entries with n_k > getMaxLevel()
   *  are left untouched for the caller's LU path).
   *
   *  @param table Packed table matrix T of shape (N_e, N_virt).
   *  @param node_val Per-walker scratch buffer of size >= getNumNodes().
   *  @param ratios_out Output vector of length ndets.
   */
  template<typename T>
  void evaluateRatios(const Matrix<T>& table, std::vector<T>& node_val, Vector<T>& ratios_out) const
  {
    evaluateForward(table, node_val);
    ratios_out[0] = T(1);
    size_t base_k = 1;
    for (int l = 1; l <= max_level_; ++l)
    {
      const int base_u = level_offsets_[l];
      const int n_det  = level_det_counts_[l];
      for (int i = 0; i < n_det; ++i)
        ratios_out[base_k + i] = static_cast<T>(det_tree_sign_[base_k + i]) * node_val[base_u + i];
      base_k += static_cast<size_t>(n_det);
    }
  }

  /** Forward + reverse-mode AD pass over the DAG (n_k <= getMaxLevel()):
   *  computes R = eff_C[0] + sum_{k in DAG} eff_C[k] * (D_k / D_0) and
   *  G_out(I, v) = dR / dT(I, v) in 4*l flops per active level-l node (holomorphic,
   *  no conjugation for complex T, and division-free / safe on singular minors).
   *
   *  @param table Packed table matrix T of shape (N_e, N_virt).
   *  @param eff_C Effective CI coefficients per unique determinant (length ndets).
   *  @param recompute_ratios If true, also writes D_k / D_0 into ratios_out for DAG dets.
   *  @param node_val Per-walker scratch buffer of size >= getNumNodes().
   *  @param node_adj Per-walker scratch buffer of size >= getNumNodes().
   *  @param ratios_out Output vector of length ndets (updated when recompute_ratios is true).
   *  @param G_out Output adjoint matrix of shape (N_e, N_virt), zeroed on entry.
   *  @return Partial linear combination R over the reference det and all DAG determinants.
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

    size_t base_k = 1;
    for (int l = 1; l <= max_level_; ++l)
    {
      const int base_u = level_offsets_[l];
      const int n_det  = level_det_counts_[l];
      for (int i = 0; i < n_det; ++i)
      {
        const size_t k = base_k + i;
        const int u    = base_u + i;
        const T s_k    = static_cast<T>(det_tree_sign_[k]);
        const T r_k    = s_k * node_val[u];
        if (recompute_ratios)
          ratios_out[k] = r_k;
        const T c_k = eff_C[k];
        if (c_k != T(0))
        {
          R_acc += c_k * r_k;
          node_adj[u] = c_k * s_k;
        }
      }
      base_k += static_cast<size_t>(n_det);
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

  /** Batched forward-mode AD (tangent) pass for B rank-1 perturbations
   *  dT_m(r, c) = a_list[m][r] * b_list[m][c] with reference factors r0_list[m],
   *  reusing precomputed direction-independent node_val from evaluateForward().
   *  Writes out[k * B + m] for k = 0 and all DAG determinants (1 <= n_k <= getMaxLevel()).
   *  node_dval_batch is resized to at least getNumNodes() * B.
   */
  template<typename T>
  void evaluateForwardRank1Batch(const Matrix<T>& table,
                                 const std::vector<T>& node_val,
                                 int B,
                                 const T* const* a_list,
                                 const T* const* b_list,
                                 const T* r0_list,
                                 std::vector<T>& node_dval_batch,
                                 T* out) const
  {
    for (int m = 0; m < B; ++m)
      out[m] = r0_list[m];
    if (num_nodes_ == 0 || B == 0)
      return;

    const size_t need = static_cast<size_t>(num_nodes_) * static_cast<size_t>(B);
    if (node_dval_batch.size() < need)
      node_dval_batch.resize(need);

    const int n1 = level_offsets_[2];
    for (int u = 0; u < n1; ++u)
    {
      const int r = node_last_row_[u];
      const int c = node_col1_[u];
      T* dv_u     = node_dval_batch.data() + static_cast<size_t>(u) * B;
      for (int m = 0; m < B; ++m)
        dv_u[m] = a_list[m][r] * b_list[m][c];
    }

    std::vector<T> a_r(B);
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
        T* dv_u            = node_dval_batch.data() + static_cast<size_t>(base_u + u) * B;
        std::fill(dv_u, dv_u + B, T(0));
        for (int m = 0; m < B; ++m)
          a_r[m] = a_list[m][r];

        bool pos = start_pos;
        for (int j = 0; j < l; ++j)
        {
          const int c    = cols[j];
          const int pj   = parents[j];
          const T t_rc   = pos ? T_row[c] : -T_row[c];
          const T v_pj   = pos ? node_val[pj] : -node_val[pj];
          const T* dv_pj = node_dval_batch.data() + static_cast<size_t>(pj) * B;
          for (int m = 0; m < B; ++m)
            dv_u[m] += (a_r[m] * b_list[m][c]) * v_pj + t_rc * dv_pj[m];
          pos = !pos;
        }
      }
    }

    size_t base_k = 1;
    for (int l = 1; l <= max_level_; ++l)
    {
      const int base_u = level_offsets_[l];
      const int n_det  = level_det_counts_[l];
      for (int i = 0; i < n_det; ++i)
      {
        const size_t k = base_k + i;
        const int u    = base_u + i;
        const T s_k    = static_cast<T>(det_tree_sign_[k]);
        const T v_u    = node_val[u];
        const T* dvu   = node_dval_batch.data() + static_cast<size_t>(u) * B;
        T* out_k       = out + k * static_cast<size_t>(B);
        for (int m = 0; m < B; ++m)
          out_k[m] = s_k * (v_u * r0_list[m] + dvu[m]);
      }
      base_k += static_cast<size_t>(n_det);
    }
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
    const size_t ndets = det_tree_sign_.size();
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

    size_t base_k = 1;
    for (int l = 1; l <= max_level_; ++l)
    {
      const int base_u = level_offsets_[l];
      const int n_det  = level_det_counts_[l];
      for (int i = 0; i < n_det; ++i)
      {
        const size_t k = base_k + i;
        const int u    = base_u + i;
        k_dets_out[k]  = static_cast<T>(det_tree_sign_[k]) * (node_val[u] * k0 + node_dval[u]);
      }
      base_k += static_cast<size_t>(n_det);
    }
  }
  int max_level_ = 0;
  int num_nodes_ = 0;

  // level_offsets_[l]..level_offsets_[l+1] is the range of node IDs at level l (1 <= l <= max_level_)
  // The first level_det_counts_[l] nodes of level l correspond 1-to-1 to the level-l unique determinants.
  std::vector<int> level_offsets_;
  std::vector<int> level_det_counts_;
  std::vector<int> node_last_row_;
  std::vector<int> node_col1_;

  // level_col_offsets_[l]..level_col_offsets_[l+1] stores flat (cols, parents) of stride l for level l >= 2
  std::vector<int> level_col_offsets_;
  std::vector<int> node_cols_;
  std::vector<int> node_parents_;

  // Combined fermionic + row/col sort sign for each unique determinant
  std::vector<RealType> det_tree_sign_;
};

} // namespace qmcplusplus
#endif
