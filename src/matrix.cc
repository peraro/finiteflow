#include <fflow/matrix.hh>
#include <fflow/primes.hh>
#include <fflow/gcd.hh>
#include <algorithm>
#include <numeric>

namespace fflow {

  MatrixView & MatrixView::toRowEcholon(Mod mod)
  {
    unsigned r=0, p;
    Row eli, elr;
    UInt ielrk, elik, elik_mp;
    for (unsigned k=0; k<m_; ++k) {

      for (p=r; p<n_; ++p)
        if (el(p,k) != 0)
          break;

      if (p==n_)
        continue;

      if (r != p)
        swapRows(r,p);

      elr = row(r);
      ielrk = (elr[k] == 1) ? 1 : mul_inv(elr[k],mod);
      elr[k] = 1;
      for (unsigned j=k+1; j<m_; ++j)
        if (elr[j])
          elr[j] = mul_mod(elr[j], ielrk, mod);

      for (unsigned i=r+1; i<n_; ++i) {
        eli = row(i);
        elik = eli[k];
        eli[k] = 0;
        if (elik) {
          elik_mp = precomp_mul_shoup(elik, mod);
          for (unsigned j=k+1; j<m_; ++j)
            if (elr[j]) {
              eli[j] = sub_mod(eli[j],
                               mul_mod_shoup(elr[j], elik, elik_mp, mod), mod);
            }
        }
      }

      ++r;
    }
    return *this;
  }


  MatrixView & MatrixView::toReducedRowEcholon(Mod mod)
  {
    toRowEcholon(mod);

    unsigned p;
    UInt elip, elip_mp;
    Row elr, eli;
    for (int r=n_-1; r>=0; --r) {
      elr = row(r);

      for (p=0; p<m_; ++p)
        if (elr[p] != 0)
          break;

      if (p==m_)
        continue;

      for (int i=0; i<r; ++i) {
        eli = row(i);
        elip = eli[p];
        eli[p] = 0;
        if (elip) {
          elip_mp = precomp_mul_shoup(elip, mod);
          for (unsigned j=p+1; j<m_; ++j)
            if (elr[j])
              eli[j] = sub_mod(eli[j],
                               mul_mod_shoup(elr[j], elip, elip_mp, mod), mod);
        }
      }

    }
    return *this;
  }


  // Algorithm: find last non-zero r.h.s., and if the system is
  // impossible, the corresponding row should be of the form
  // {0,...,0,1}
  bool MatrixView::isImpossibleSystem()
  {
    int i=n_-1;
    for (; i>=0; --i)
      if (el(i,m_-1) != 0)
        break;

    if (i<0)
      return false;

    for (unsigned j=0; j<m_-1; ++j)
      if (el(i,j) != 0)
        return false;

    return true;
  }


  bool MatrixView::isZeroDimSystem()
  {
    const std::size_t n_vars = m_-1;
    for (unsigned j=0; j<n_; ++j)
      for (unsigned i=0; i<n_vars; ++i) {
        if (j!=i && el(j,i)!=0)
          return false;
        else if (j==i && el(j,i)!=1)
          return false;
      }
    return true;
  }


  void MatrixView::independent_vars(std::vector<std::size_t> & vars)
  {
    const std::size_t n_vars = m_-1;
    std::size_t current_col = 0;

    vars.clear();

    for (unsigned j=0; j<n_; ++j) {
      while (el(j,current_col) == 0) {
        vars.push_back(current_col);
        ++current_col;
        if (current_col == n_vars)
          return;
      }
      ++current_col;
      if (current_col == n_vars)
        return;
    }

    while (current_col < n_vars)
      vars.push_back(current_col++);
  }


  void MatrixView::dependent_vars(std::vector<std::size_t> & vars)
  {
    const std::size_t n_vars = m_-1;
    std::size_t current_col = 0;

    vars.clear();

    for (unsigned j=0; j<n_; ++j) {
      for (; current_col < n_vars; ++current_col)
        if (el(j,current_col) != 0) {
          vars.push_back(current_col++);
          break;
        }
    }
  }


  std::ostream & operator << (std::ostream & os,
                              const MatrixView & m)
  {
    for (unsigned i=0; i<m.nrows(); ++i) {
      for (unsigned j=0; j<m.ncolumns(); ++j)
        os << m(i,j) << "    ";
      os << "\n";
    }
    return os;
  }

  namespace {

    template<bool Shoup=false>
    struct GaussArithmetic {
      static UInt ambc(UInt a, UInt b, UInt c, UInt, Mod mod)
      {
        return ::fflow::ambc_mod(a, b, c, mod);
      }
      static UInt negmul(UInt a, UInt b, UInt, Mod mod)
      {
        return ::fflow::neg_mod(mul_mod(a, b, mod), mod);
      }
    };
    template<>
    struct GaussArithmetic<true> {
      static UInt ambc(UInt a, UInt b, UInt c, UInt sh_c, Mod mod)
      {
        return ::fflow::sub_mod(a, mul_mod_shoup(b, c, sh_c, mod), mod);
      }
      static UInt negmul(UInt a, UInt b, UInt sh_b, Mod mod)
      {
        return ::fflow::neg_mod(mul_mod_shoup(a, b, sh_b, mod), mod);
      }
    };
  }

  template<bool Shoup>
  void SparseMatrixRow::gauss_elimination_impl(const SparseMatrixRow & r1,
                                               const SparseMatrixRow & r2,
                                               std::size_t pivot,
                                               Mod mod)
  {
    resize(r1.size()+r2.size());

    auto * thisel = &el(0);
    const auto * r1el = &r1.el(0);
    const auto * r2el = &r2.el(0);

    while (r1el->col < pivot) {
      thisel->col = r1el->col;
      thisel->val = r1el->val;
      ++thisel;
      ++r1el;
    }

    // Assuming r1el->col == pivot now
    const UInt r1p = r1el->val.get();
    ++r1el;
    ++r2el;

    const UInt r1ps = Shoup ? precomp_mul_shoup(r1p, mod) : 0;

    typedef GaussArithmetic<Shoup> GA;

    while (1) {
      while (r1el->col < r2el->col) {
        thisel->col = r1el->col;
        thisel->val = r1el->val;
        ++thisel;
        ++r1el;
      }

      while (r1el->col == r2el->col && r1el->col != END) {
        UInt res = GA::ambc(r1el->val.get(), r2el->val.get(), r1p, r1ps, mod);
        if (res) {
          thisel->col = r1el->col;
          thisel->val.set(res);
          ++thisel;
        }
        ++r1el;
        ++r2el;
      }

      while(r1el->col > r2el->col) {
        thisel->col = r2el->col;
        thisel->val.set(GA::negmul(r2el->val.get(), r1p, r1ps, mod));
        ++thisel;
        ++r2el;
      }

      if (r1el->col == r2el->col && r1el->col == END) {
        thisel->col = END;
        size() = thisel - (&el(0));
        id() = r1.id();
        return;
      }
    }

  }

  // TODO: fine tune this using benchmarks on several machines
  const unsigned FF_GAUSS_SHOUP_THRESHOLD = 4;
  void SparseMatrixRow::gauss_elimination(const SparseMatrixRow & r1,
                                          const SparseMatrixRow & r2,
                                          std::size_t pivot,
                                          Mod mod)
  {
    if (r2.size() < FF_GAUSS_SHOUP_THRESHOLD)
      gauss_elimination_impl<false>(r1, r2, pivot, mod);
    else
      gauss_elimination_impl<true>(r1, r2, pivot, mod);
  }

  void SparseMatrixRow::normalize(Mod mod)
  {
    UInt elif = get_first();
    if (!elif || elif == 1)
      return;

    el(0).val.set(1);
    UInt ielif = mul_inv(elif, mod);

    if (size() < FF_GAUSS_SHOUP_THRESHOLD) {

      for (auto * c = &el(1); c->col != SparseMatrixRow::END; ++c)
        c->val.set(mul_mod(c->val.get(), ielif, mod));

    } else {

      UInt ielif_sh = precomp_mul_shoup(ielif, mod);
      for (auto * c = &el(1); c->col != SparseMatrixRow::END; ++c)
        c->val.set(mul_mod_shoup(c->val.get(), ielif, ielif_sh, mod));

    }
  }

  void SparseMatrixRow::debug_print(std::ostream & os)
  {
    os << "|" << data_[0].cap << "|" << data_[0].id << "|";
    for (SparseMatCell * c = data_ + 1; (*c).col != END; ++c)
      os << c->col << "," << c->val.get() << "|";
    os << std::endl;
  }

  void SparseMatrix::sortRows(const int * eq_weight)
  {
    std::vector<unsigned> ii(n_);
    std::iota(ii.begin(), ii.end(), 0);
    const SparseMatrixRow * r = rows_.get();
    std::sort(ii.begin(), ii.end(),
              [r, eq_weight](unsigned i, unsigned j) -> bool
              {
                int cmp;
                if (eq_weight) {
                  cmp = compare(eq_weight[i], eq_weight[j]);
                  if (cmp)
                    return cmp < 0;
                }
                cmp = compare<UInt>(r[i].el(0).col, r[j].el(0).col);
                if (cmp)
                  return cmp > 0;
                cmp = compare(r[i].size(), r[j].size());
                if (cmp)
                  return cmp < 0;
                unsigned size=r[i].size();
                for (unsigned idx=1; idx<size; ++idx)
                  if ((cmp = compare(r[i].el(idx).col, r[j].el(idx).col)))
                    return cmp > 0;
                return false;
              });
    std::unique_ptr<SparseMatrixRow[]> newrows(new SparseMatrixRow[n_+SparseMatrix::N_WORKING_ROWS]);
    for (unsigned j=0; j<n_; ++j)
      newrows[j] = std::move(rows_[ii[j]]);
    std::swap(rows_, newrows);
  }

  void SparseMatrix::toRowEcholon(Mod mod, unsigned maxrow, bool keep_all_outs,
                                  EqDeps * eqdeps)
  {
    std::fill(var_eq_.get(), var_eq_.get() + m_, NO_EQ_);
    UInt elif;
    for (unsigned i=0; i<n_; ++i) {
      elif = rows_[i].get_first();
      if (!elif)
        continue;

      {
        unsigned eq = NO_EQ_;
        bool first_sub = true;
        SparseMatrixRow * r = &rows_[i];
        while ((eq = r->eq_to_substitute(var_eq_.get(), maxrow)) != NO_EQ_) {
          if (first_sub) {
            rows_[i].copy_into(working_row(1));
            first_sub = false;
          }
          UInt first_col = rows_[eq].first_nonzero_column();
          working_row(0).gauss_elimination(working_row(1),
                                           rows_[eq],first_col,mod);
          swap_working_rows();
          r = &working_row(1);
          if (eqdeps)
            eqdeps[i].push_back(eq);
        }
        if (!first_sub)
          working_row(1).copy_into(rows_[i]);
      }

      elif = rows_[i].get_first();
      if (!elif)
        continue;

      if (maxrow == SparseMatrixRow::END ||
          var_eq_[rows_[i].first_nonzero_column()] == NO_EQ_) {
        var_eq_[rows_[i].first_nonzero_column()] = i;
      } else if (!keep_all_outs) {
        rows_[i].clear();
      }

      rows_[i].normalize(mod);
    }
  }

  void SparseMatrix::backSubstitution_(Mod mod,
                                       unsigned maxrow,
                                       bool reduced,
                                       flag_t * flags,
                                       EqDeps * eqdeps)
  {
    std::fill(var_eq_.get(), var_eq_.get() + m_, NO_EQ_);

    unsigned nindep = std::remove_if(rows_.get(), rows_.get()+n_,
                                     [](const SparseMatrixRow & r)
                                     {
                                       return r.is_zero();
                                     }) - rows_.get();

    for (unsigned i=0; i<nindep; ++i)
      var_eq_[rows_[i].first_nonzero_column()] = i;

    (void)(reduced);
    if (!reduced || nindep < 2)
      return;

    for (unsigned i=0; i<nindep-1; ++i) {
      if (flags) {
        unsigned this_var = rows_[i].first_nonzero_column();
        if (!(flags[this_var] & LSVar::IS_NEEDED))
          continue;
      }
      unsigned eq = NO_EQ_;
      bool first_sub = true;
      SparseMatrixRow * r = &rows_[i];
      while ((eq = r->eq_to_back_substitute(var_eq_.get(),maxrow)) != NO_EQ_) {
        if (first_sub) {
          rows_[i].copy_into(working_row(1));
          first_sub = false;
        }
        UInt first_col = rows_[eq].first_nonzero_column();
        working_row(0).gauss_elimination(working_row(1),
                                         rows_[eq],first_col,mod);
        swap_working_rows();
        r = &working_row(1);
        if (eqdeps)
          eqdeps[i].push_back(eq);
      }
      if (!first_sub)
        working_row(1).copy_into(rows_[i]);
    }
  }

  void SparseMatrix::toReducedRowEcholon(Mod mod,
                                         unsigned maxrow,
                                         bool reduced,
                                         bool keep_all_outs,
                                         flag_t * flags,
                                         EqDeps * eqdeps)
  {
    toRowEcholon(mod, maxrow, keep_all_outs, eqdeps);
    backSubstitution_(mod, maxrow, reduced, flags, eqdeps);
  }

  unsigned SparseMatrix::removeZeroDeps(bool remove_zerovars)
  {
    const unsigned rzv = remove_zerovars;
    unsigned neqs = std::remove_if(rows_.get(), rows_.get()+n_,
                                   [rzv](const SparseMatrixRow & r)
                                   {
                                     return r.size() <= rzv;
                                   }) - rows_.get();
    restrict_rows(neqs);
    return neqs;
  }

  bool SparseMatrix::isImpossibleSystem() const
  {
    return !(var_eq_[m_-1] == NO_EQ_);
  }

  namespace {

    unsigned add_used_cols(const SparseMatrixRow & r,
                           std::vector<unsigned> & used_cols)
    {
      unsigned new_used = 0;

      for (unsigned j=0; j<r.size(); ++j) {
        unsigned col = r.el(j).col;
        used_cols.push_back(col);
        ++new_used;
      }

      return new_used;
    }

    unsigned add_unmarked_used_cols(const unsigned * cols_beg,
                                    const unsigned * cols_end,
                                    std::vector<unsigned> & used_cols,
                                    bool * marked_used)
    {
      unsigned new_used = 0;

      for (; cols_beg<cols_end; ++cols_beg) {
        unsigned col = *cols_beg;
        if (!marked_used[col]) {
          marked_used[col] = true;
          used_cols.push_back(col);
          ++new_used;
        }
      }

      return new_used;
    }

    unsigned add_unmarked_used_cols(const SparseMatrixRow & r,
                                    std::vector<unsigned> & used_cols,
                                    bool * marked_used)
    {
      unsigned new_used = 0;

      for (unsigned j=0; j<r.size(); ++j) {
        unsigned col = r.el(j).col;
        if (!marked_used[col]) {
          marked_used[col] = true;
          used_cols.push_back(col);
          ++new_used;
        }
      }

      return new_used;
    }

    void clear_marks(const unsigned * begin, const unsigned * end,
                     bool * marked_used)
    {
      while (begin != end)
        marked_used[*(begin++)] = false;
    }

  }

  Ret SparseMatrix::createTrace_(bool fwd,
                                 std::unique_ptr<unsigned[]> & eq_subst,
                                 std::unique_ptr<unsigned[]> & eq_subst_offsets,
                                 std::vector<unsigned> & used_cols,
                                 std::unique_ptr<unsigned[]> & used_cols_offsets,
                                 unsigned * row_size,
                                 unsigned & wr_offset,
                                 Mod mod, unsigned maxrow,
                                 bool reduced, bool keep_all_outs,
                                 flag_t * flags)
  {
    std::unique_ptr<bool[]> marked_col(new bool[m_]());
    std::unique_ptr<EqDeps[]> eq_deps(new EqDeps[n_]);

    // save initial columns
    std::vector<unsigned> init_cols;
    std::unique_ptr<unsigned[]> init_cols_offsets(new unsigned[n_+1]);
    init_cols_offsets[0] = 0;
    for (unsigned i=0; i<n_; ++i) {
      unsigned n_cols = add_used_cols(rows_[i], init_cols);
      init_cols_offsets[i+1] = init_cols_offsets[i] + n_cols;
    }

    if (fwd)
      toRowEcholon(mod, maxrow, keep_all_outs, eq_deps.get());
    else
      backSubstitution_(mod, maxrow, reduced, flags, eq_deps.get());

    unsigned * eq_offsets = new unsigned[n_+1];
    eq_subst_offsets.reset(eq_offsets);
    eq_offsets[0] = 0;

    for (unsigned i=0; i<n_; ++i) {

      const SparseMatrixRow & r = rows_[i];
      if (r.is_zero())
        return FAILED;

      row_size[i] = std::max(row_size[i], r.size());
      const EqDeps & eqs = eq_deps[i];
      eq_offsets[i+1] = eq_offsets[i]+eqs.size();
    }

    unsigned * col_offsets = new unsigned[n_+1];
    used_cols_offsets.reset(col_offsets);
    col_offsets[0] = 0;

    unsigned * subst = new unsigned[eq_offsets[n_]];
    eq_subst.reset(subst);
    std::size_t eq_count = 0;

    used_cols.clear();
    used_cols.reserve(init_cols.size());

    for (unsigned i=0; i<n_; ++i) {

      unsigned n_used_cols = 0;

      // we directly skip equations with no substitution
      if (eq_deps[i].size() > 0) {

        for (unsigned j=init_cols_offsets[i]; j<init_cols_offsets[i+1]; ++j) {
          unsigned col = init_cols[j];
          used_cols.push_back(col);
          marked_col[col] = true;
        }

        n_used_cols = init_cols_offsets[i+1]-init_cols_offsets[i];
        wr_offset = std::min(wr_offset, init_cols[init_cols_offsets[i]]);

      }

      for (unsigned eq : eq_deps[i]) {
        subst[eq_count++] = eq;

        if (fwd) {

          // In the forward elimination, the substituted rows are
          // already forward-reduced
          n_used_cols += add_unmarked_used_cols(rows_[eq],
                                                used_cols,
                                                marked_col.get());
          wr_offset = std::min(wr_offset, rows_[eq].el(0).col);

        } else {

          // In the backward elimination, the substituted rows are
          // only forward-reduced but not backward-reduced and thus
          // their columns are those we recorded at the beginning
          const unsigned * cols_beg = &init_cols[init_cols_offsets[eq]];
          const unsigned * cols_end = &init_cols[init_cols_offsets[eq+1]];
          n_used_cols += add_unmarked_used_cols(cols_beg, cols_end,
                                                used_cols,
                                                marked_col.get());
          wr_offset = std::min(wr_offset, init_cols[init_cols_offsets[eq]]);

        }

      }

      col_offsets[i+1] = col_offsets[i] + n_used_cols;
      clear_marks(&used_cols[col_offsets[i]], &used_cols[col_offsets[i+1]],
                  marked_col.get());
      std::sort(&used_cols[col_offsets[i]], &used_cols[col_offsets[i+1]]);

    }

    return SUCCESS;
  }

  Ret SparseMatrix::createTrace(Trace & trace,
                                Mod mod, unsigned maxrow,
                                bool reduced, bool keep_all_outs,
                                flag_t * flags)
  {
    trace.wr_offset = m_;
    trace.row_size.reset(new unsigned[n_]());
    Ret ret = createTrace_(true, trace.fwd_eq_subst,
                           trace.fwd_eq_subst_offsets,
                           trace.fwd_used_cols, trace.fwd_used_cols_offsets,
                           trace.row_size.get(), trace.wr_offset,
                           mod, maxrow, reduced, keep_all_outs, flags);
    if (ret != SUCCESS)
      return ret;
    ret = createTrace_(false, trace.back_eq_subst,
                       trace.back_eq_subst_offsets,
                       trace.back_used_cols, trace.back_used_cols_offsets,
                       trace.row_size.get(), trace.wr_offset,
                       mod, maxrow, reduced, keep_all_outs, flags);
    return ret;
  }

  Ret SparseMatrix::reduceWithTrace_(const unsigned * eq_subst,
                                     const unsigned * eq_subst_offsets,
                                     const unsigned * used_cols,
                                     const unsigned * used_cols_offsets,
                                     const unsigned * row_size,
                                     unsigned wr_offset,
                                     UInt * wr, Mod mod)
  {
#define WR(col) wr[(col) - wr_offset]

    for (unsigned i=0; i<n_; ++i) {

      SparseMatrixRow & r = rows_[i];
      const unsigned * const eqs = eq_subst + eq_subst_offsets[i];
      const unsigned * const eqs_end = eq_subst + eq_subst_offsets[i+1];

      if (eqs == eqs_end) {
        r.normalize(mod);
        continue;
      }

      for (const auto * el = &r.el(0); el->col != SparseMatrixRow::END; ++el)
        WR(el->col) = el->val.get();

      for (const unsigned * eq = eqs; eq<eqs_end; ++eq) {

        const SparseMatrixRow & r_eq = rows_[*eq];
        const auto * eq_el = &r_eq.el(0);
        const UInt r1p = WR(eq_el->col);
        WR(eq_el->col) = 0;
        ++eq_el;

        if (r_eq.size() < FF_GAUSS_SHOUP_THRESHOLD) {

          for (; eq_el->col != SparseMatrixRow::END; ++eq_el) {
            UInt & wr_el = WR(eq_el->col);
            wr_el = ambc_mod(wr_el, eq_el->val.get(), r1p, mod);
          }

        } else {

          UInt r1p_shoup = precomp_mul_shoup(r1p, mod);
          for (; eq_el->col != SparseMatrixRow::END; ++eq_el) {
            UInt & wr_el = WR(eq_el->col);
            wr_el = sub_mod(wr_el, mul_mod_shoup(eq_el->val.get(),
                                                 r1p, r1p_shoup, mod), mod);
          }

        }

      }

      const unsigned max_size = row_size[i];
      unsigned cur_size = 0;

      r.resize(max_size);
      auto * r_el = &r.el(0);

      const unsigned * const cols = used_cols + used_cols_offsets[i];
      const unsigned * const cols_end = used_cols + used_cols_offsets[i+1];

      for (const unsigned * col = cols; col < cols_end; ++col) {

        UInt z = WR(*col);
        if (z) {
          if (cur_size < max_size) {
            r_el->col = *col;
            r_el->val.set(z);
            ++r_el;
          }
          ++cur_size;
          WR(*col) = 0;
        }

      }
      r_el->col = SparseMatrixRow::END;
      if (cur_size > max_size)
        return FAILED;
      r.size() = cur_size;

      if (!r.get_first() || r.first_nonzero_column() == m_-1)
        return FAILED;

      r.normalize(mod);

    }

    return SUCCESS;

#undef WR
  }

  Ret SparseMatrix::toReducedRowEcholonWithTrace(const Trace & trace,
                                                 UInt * wr, Mod mod)
  {
    Ret ret = reduceWithTrace_(trace.fwd_eq_subst.get(),
                               trace.fwd_eq_subst_offsets.get(),
                               trace.fwd_used_cols.data(),
                               trace.fwd_used_cols_offsets.get(),
                               trace.row_size.get(),
                               trace.wr_offset,
                               wr, mod);
    if (ret != SUCCESS)
      return ret;
    ret = reduceWithTrace_(trace.back_eq_subst.get(),
                           trace.back_eq_subst_offsets.get(),
                           trace.back_used_cols.data(),
                           trace.back_used_cols_offsets.get(),
                           trace.row_size.get(),
                           trace.wr_offset,
                           wr, mod);
    return ret;
  }


  std::ostream & operator << (std::ostream & os,
                              const SparseMatrix & m)
  {
    for (unsigned i=0; i<m.nrows(); ++i) {
      for (unsigned j=0; j<m.ncolumns(); ++j)
        os << m(i,j) << "    ";
      os << "(id:" << m.row(i).id() << ")";
      os << "\n";
    }
    return os;
  }

  void SparseMatrix::debug_print(std::ostream & os)
  {
    for (unsigned i =0; i<n_; ++i)
      rows_[i].debug_print(os);
  }


} // namespace fflow
