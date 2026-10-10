// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz; code written by
// Claude (Anthropic) under his supervision. Portions transcribed from FiniteFlow
// (fflowmlink.cc), Copyright (c) 2019 Tiziano Peraro, MIT License; see ../../THIRD_PARTY.md.
//
// fflowC_stream.cc — sibling extension TU for fflowcli_stream ONLY; it is
// not compiled into any stock target.
//
// Includes the stock wrapper TU verbatim (exact shared-code parity — any
// upstream fix flows into the sibling automatically), then appends the
// extension wrappers needed by the streaming/subgraph evalmany:
//
//   fflowml_solver_stats_st            solver shape/needed counters
//   fflowml_solver_needed_vars_st      learned needed dep/indep var id lists
//   fflowml_solver_reset_needed_st     restrict needed vars (fflowmlink.cc:
//                                      1908-1966, sparse branch)
//   fflowml_solver_mark_and_sweep_st   transitive-support equation sweep
//                                      (fflowmlink.cc:2093-2127) with honest
//                                      failure when eqdeps is unavailable
//   fflowml_solver_delete_unneeded_st  free analytic data of swept equations
//                                      (fflowmlink.cc:2130-2160)
//   fflowml_solver_dump_info_st        persist learned+swept solver info
//   fflowml_alg_json_sparse_system_with_info_st
//                                      SUBGRAPH BUILD: load solver info and
//                                      parse ONLY the transitively-needed
//                                      equations (fflow json.cc has_info path)
//
// Failure contract identical to the _st section of fflowC.cc: nonzero status
// on failure, never exits, never prints on the success path.

#include "fflowC.cc"

namespace {

  SparseLinearSolver * ffcs_sparse_solver_(unsigned id, unsigned nodeid)
  {
    if (!session.node_exists(id, nodeid))
      return nullptr;
    Algorithm * alg = session.node(id, nodeid)->algorithm();
    if (!alg)
      return nullptr;
    return dynamic_cast<SparseLinearSolver *>(alg);
  }

} // namespace

// Solver shape and learned-needed counters.  Valid after learn.
int fflowml_solver_stats_st(unsigned id, unsigned nodeid,
                            unsigned long long * neqs_out,
                            unsigned long long * nvars_out,
                            unsigned long long * n_indep_eqs_out,
                            unsigned long long * nndeps_out,
                            unsigned long long * nnindeps_out,
                            int * sparse_out_flag)
{
  SparseLinearSolver * ls = ffcs_sparse_solver_(id, nodeid);
  if (!ls)
    return FFC_ST_FAILED;
  *neqs_out = ls->neqs();
  *nvars_out = ls->nvars();
  *n_indep_eqs_out = ls->n_indep_eqs();
  *nndeps_out = ls->n_needed_depvars();
  *nnindeps_out = ls->n_needed_indepvars();
  *sparse_out_flag = ls->output_is_sparse() ? 1 : 0;
  return FFC_ST_OK;
}

// Learned needed dep/indep variable ids (original unknown-column indices,
// output-block order).  Buffers must hold n_needed_depvars()/
// n_needed_indepvars() entries (fflowml_solver_stats_st).  Either buffer may
// be NULL to skip it.  Dense-output solvers only (needed_indepvars is not
// defined for sparse output).
int fflowml_solver_needed_vars_st(unsigned id, unsigned nodeid,
                                  unsigned long long * deps_buf,
                                  unsigned long long * indeps_buf)
{
  SparseLinearSolver * ls = ffcs_sparse_solver_(id, nodeid);
  if (!ls || ls->output_is_sparse())
    return FFC_ST_FAILED;
  // auto: the element type of needed_depvars()/needed_indepvars() differs
  // across FiniteFlow versions (const std::size_t * in older trees,
  // const unsigned * on current master); either widens losslessly into the
  // unsigned long long output buffers.
  if (deps_buf) {
    const auto * d = ls->needed_depvars();
    for (unsigned i = 0; i < ls->n_needed_depvars(); ++i)
      deps_buf[i] = d[i];
  }
  if (indeps_buf) {
    const auto * v = ls->needed_indepvars();
    for (unsigned i = 0; i < ls->n_needed_indepvars(); ++i)
      indeps_buf[i] = v[i];
  }
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:1908-1966 (fflowml_alg_system_reset_neeed),
// sparse branch.  vars = variable ids (NOT output indices); every id must
// currently carry IS_NEEDED (i.e. be a subset of the learned needed set).
int fflowml_solver_reset_needed_st(unsigned id, unsigned nodeid,
                                   const unsigned * vars, unsigned n)
{
  Algorithm * alg = session.algorithm(id, nodeid);      // :1924
  if (!alg || !alg->is_mutable())                       // :1925
    return FFC_ST_FAILED;

  SparseLinearSolver * ls = dynamic_cast<SparseLinearSolver *>(alg); // :1938
  if (!ls)
    return FFC_ST_FAILED;
  if (ls->marked_and_sweeped())                         // :1940
    return FFC_ST_FAILED;

  Ret ret = ls->reset_needed(session.alg_data(id, nodeid), vars, n); // :1943
  if (ret != SUCCESS)                                   // :1948
    return FFC_ST_FAILED;
  session.invalidate_subctxt_alg_data(id, nodeid);      // :1946
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:2093-2127 (fflowml_alg_mark_and_sweep_eqs).
// NOTE reset_needed clears the recorded elimination dependencies (eqdeps);
// SparseLinearSolver::mark_and_sweep_eqs silently no-ops in that state.  The
// caller must re-learn between reset_needed and this call; a silent no-op is
// reported as FAILURE here (marked_and_sweeped() stays false).
int fflowml_solver_mark_and_sweep_st(unsigned id, unsigned nodeid,
                                     unsigned long long * n_indep_eqs_out)
{
  Algorithm * alg = session.algorithm(id, nodeid);      // :2108
  if (!alg)
    return FFC_ST_FAILED;
  SparseLinearSolver * ls = dynamic_cast<SparseLinearSolver *>(alg); // :2112
  if (!ls || ls->marked_and_sweeped())                  // :2114
    return FFC_ST_FAILED;

  ls->mark_and_sweep_eqs(session.alg_data(id, nodeid)); // :2118
  if (!ls->marked_and_sweeped())
    return FFC_ST_FAILED;  // eqdeps was empty: sweep did not run
  session.invalidate_subctxt_alg_data(id, nodeid);      // :2119
  *n_indep_eqs_out = ls->n_indep_eqs();                 // :2120
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:2130-2160 (fflowml_alg_delete_unneeded_eqs).
int fflowml_solver_delete_unneeded_st(unsigned id, unsigned nodeid)
{
  Algorithm * alg = session.algorithm(id, nodeid);      // :2142
  if (!alg)
    return FFC_ST_FAILED;

  if (dynamic_cast<AnalyticSparseSolver *>(alg)) {      // :2146
    AnalyticSparseSolver & ls = *static_cast<AnalyticSparseSolver *>(alg);
    ls.delete_unneeded_eqs(session.alg_data(id, nodeid)); // :2149
    session.invalidate_subctxt_alg_data(id, nodeid);
    return FFC_ST_OK;
  }
  if (dynamic_cast<NumericSparseSolver *>(alg)) {       // :2152
    NumericSparseSolver & ls = *static_cast<NumericSparseSolver *>(alg);
    ls.delete_unneeded_eqs(session.alg_data(id, nodeid)); // :2155
    session.invalidate_subctxt_alg_data(id, nodeid);
    return FFC_ST_OK;
  }
  return FFC_ST_FAILED;
}

// Persist the learned (and, if applicable, swept) solver state via
// SparseLinearSolver::dump_info.  Meaningful for the subgraph flow only when
// called AFTER mark_and_sweep (the dumped indep-eq list is what
// json_sparse_system_with_info later uses to skip unneeded equations).
int fflowml_solver_dump_info_st(unsigned id, unsigned nodeid,
                                const char * filename)
{
  SparseLinearSolver * ls = ffcs_sparse_solver_(id, nodeid);
  if (!ls)
    return FFC_ST_FAILED;
  Ret ret = ls->dump_info(session.alg_data(id, nodeid), filename);
  return (ret != SUCCESS) ? FFC_ST_FAILED : FFC_ST_OK;
}

// Read the first two integers of a JSON sparse-system top file
// ("[neqs,nvars,...]" modulo whitespace).  Needed by the with_info load for
// the direct-entry initialization described below.
static int ffcs_json_header_(const char * jsonfile,
                             unsigned long long * neqs_out,
                             unsigned long long * nvars_out)
{
  FILE * fp = fopen(jsonfile, "rb");
  if (!fp)
    return FFC_ST_FAILED;
  unsigned long long vals[2];
  int nread = 0, c;
  while (nread < 2 && (c = fgetc(fp)) != EOF) {
    if (c >= '0' && c <= '9') {
      unsigned long long v = c - '0';
      while ((c = fgetc(fp)) != EOF && c >= '0' && c <= '9')
        v = v * 10 + (c - '0');
      vals[nread++] = v;
    }
  }
  fclose(fp);
  if (nread != 2)
    return FFC_ST_FAILED;
  *neqs_out = vals[0];
  *nvars_out = vals[1];
  return FFC_ST_OK;
}

// SUBGRAPH BUILD.  Same node construction as
// fflowml_alg_json_sparse_system_st, but the solver info (dump_info of a
// learned+swept full build) is loaded FIRST, and the JSON parse then skips
// every equation outside the recorded independent-equation set
// (fflow json.cc parse_sparse_system has_info path) — the graph is restricted
// to the transitive support of the needed list at LOAD time.
//
// DIRECT-ENTRY INITIALIZATION (this fork enters the json.cc has_info path
// directly; FiniteFlow's own drivers never do): entered this way,
// SparseLinearSolver::init has not run, so neqs_/nvars_ would stay 0 and
// load_info would size xinfo_ as nvars()+1 = 1 and read stage_ misaligned.
// We pre-initialize the solver with the true nvars (parsed from the JSON
// header) before load_info, without touching libfflow.  neqs is deliberately passed as 1 so
// the transient init allocations (mat_ row headers, indepeqs_) stay O(1)
// instead of O(full system); load_info immediately replaces them with the
// restricted-size arrays, and nothing in the load path reads neqs_ (the
// neqs() accessor becomes cosmetic in this mode).
//
// homog: the homogeneous flag is NOT part of the dumped info but changes the
// solver's output count/layout, and setting it after load_info would
// invalidate the loaded learning stage.  It is therefore applied to the
// algorithm BEFORE load_info (only_homogeneous resets the stage; load_info
// then restores the dumped stage on top).  Pass the SAME flag the info was
// dumped under.
int fflowml_alg_json_sparse_system_with_info_st(unsigned graphid,
                                                const int * nodes,
                                                const char * jsonfile,
                                                const char * infofile,
                                                int homog,
                                                unsigned * nodeid_out)
{
  std::vector<unsigned> inputnodes;
  inputnodes.resize(1);
  std::copy(nodes, nodes + 1, inputnodes.data());

  typedef AnalyticSparseSolverData Data;
  std::unique_ptr<AnalyticSparseSolver> algptr(new AnalyticSparseSolver());
  std::unique_ptr<Data> data(new Data());
  auto & alg = *algptr;

  unsigned long long neqs = 0, nvars = 0;
  if (ffcs_json_header_(jsonfile, &neqs, &nvars) != FFC_ST_OK ||
      nvars == 0 || neqs == 0)
    return FFC_ST_FAILED;
  {
    unsigned dummy_needed[1] = {0};
    alg.init(/*neqs=*/1, (std::size_t)nvars, dummy_needed, 1, *data);
  }

  if (homog)
    alg.only_homogeneous();  // before load_info: see comment above

  unsigned needed_workspace;
  Ret ret = json_sparse_system_with_info(jsonfile, infofile, alg, *data,
                                         needed_workspace);

  if (ret != SUCCESS || !session.graph_exists(graphid))
    return FFC_ST_FAILED;

  Graph * graph = session.graph(graphid);
  unsigned id = graph->new_node(std::move(algptr), std::move(data),
                                inputnodes.data());
  if (id == ALG_NO_ID)
    return FFC_ST_FAILED;

  session.main_context()->ww.ensure_size(needed_workspace);
  *nodeid_out = id;
  return FFC_ST_OK;
}
