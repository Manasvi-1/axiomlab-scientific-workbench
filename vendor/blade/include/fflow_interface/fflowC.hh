//to include fflow::MPRational
#include <fflow/mp_gcd.hh>
#include <fflow/gcd.hh>
#include <fflow/primes.hh>

unsigned fflowml_new_graph(unsigned nvars);
unsigned fflowml_graph_dummy(unsigned nin, unsigned nout);
void fflowml_graph_delete(unsigned id);
unsigned fflowml_alg_json_sparse_system(unsigned graphid, int *nodes,  char * filename);
void fflowml_alg_system_only_homogeneous(unsigned id, unsigned nodeid);
void fflowml_graph_set_out_node(unsigned graphid, unsigned nodeid);
void fflowml_alg_set_learning_options(unsigned id, unsigned nodeid, unsigned primeno );
void fflowml_alg_learn(unsigned id);
int fflowml_graph_evaluate(unsigned gid, unsigned long long * xin, unsigned  n_xin, unsigned prime_no );
unsigned fflowml_alg_mark_and_sweep_eqs(unsigned id, unsigned nodeid);
void fflowml_alg_delete_unneeded_eqs(unsigned id, unsigned nodeid);
unsigned fflowml_alg_nonzero(unsigned graphid, int *nodes);
void fflowml_alg_all_degrees(unsigned id, unsigned nthreads, unsigned * opt_data);
void fflowml_dump_degrees(unsigned gid, char * filename);
void fflowml_load_degrees(unsigned gid, char * filename);
void fflowml_dump_sample_points(unsigned gid, char * filename, unsigned * opt_data);
unsigned  fflowml_samples_file_size(char * filename);
void fflowml_alg_sample_from_points(unsigned id, unsigned nthreads, unsigned * opt_data, char * filename, unsigned samples_start, unsigned samples_size);
void fflowml_dump_evaluations(unsigned gid, char *filename);
void fflowml_load_evaluations(unsigned gid, char * list_of_filename );
void fflowml_alg_reconstruct(unsigned id, unsigned nthreads, unsigned * opt_data, char * filename);
void fflowml_alg_reconstruct_mod(unsigned id, unsigned nthreads, unsigned * opt_data, char * filename);


struct ReconstructionOptions get_rec_opt(unsigned * opt_data, ReconstructionOptions opt);
struct ReconstructionOptions get_rec_opt(unsigned * opt_data);

void put_sparse_poly_mono(FILE * fp , const class MPReconstructedPoly & p);
void put_sparse_ratfun_mono(FILE * fp, const class MPReconstructedRatFun & f);
void put_sparse_poly_coeff(FILE * fp , const class MPReconstructedPoly & p);
void put_sparse_ratfun_coeff(FILE * fp, const class MPReconstructedRatFun & f);
void put_sparse_ratfun_part(FILE * fp, const class MPReconstructedRatFun & f);
void put_mprat(FILE * fp, const class fflow::MPRational & q, void (*gmpfreefunc) (void *, size_t));
int load_recmod_coeff(char *filename, fflow::UInt * xout, unsigned start, unsigned nparsout);

// ===========================================================================
// Extension wrappers (see the marked section at the end of fflowC.cc).
// This section: modifications Copyright (c) 2026 Anthropic, PBC;
// transcribed from FiniteFlow mathlink/fflowmlink.cc (line numbers cited
// there), Copyright (c) 2019 Tiziano Peraro (MIT, see THIRD_PARTY.md). Created
// by Matthew D. Schwartz; code written by Claude (Anthropic) under his
// supervision.  Contract: all *_st
// functions return 0 on success and nonzero on failure (count-returning ones
// return -1 on failure); they never exit() and never print on success.
// ===========================================================================

unsigned fflowml_bigprimes_size(void);
int fflowml_prime_no_st(int prime_no, unsigned long long * prime_out);
int fflowml_graph_nparsout_st(unsigned id, unsigned * nparsout_out);
int fflowml_alg_json_sparse_system_st(unsigned graphid, const int * nodes,
                                      const char * filename,
                                      unsigned * nodeid_out);
int fflowml_alg_system_only_homogeneous_st(unsigned id, unsigned nodeid);
int fflowml_alg_learn_st(unsigned id);
int fflowml_alg_info_write(unsigned graphid, int nodeid, FILE * fp);
int fflowml_alg_all_degrees_st(unsigned id, int nthreads, unsigned * opt_data);
int fflowml_alg_univariate_reconstruct_st(unsigned id, unsigned * opt_data,
                                          const char * filename);
int fflowml_alg_univariate_reconstruct_mod_st(unsigned id, unsigned * opt_data,
                                              const char * filename);
int fflowml_alg_take_st(unsigned graphid, const int * nodes, unsigned n_nodes,
                        const unsigned * elems_pairs, unsigned n_pairs,
                        unsigned * nodeid_out);
int fflowml_alg_simple_subgraph_st(unsigned graphid, const int * inputnodes_in,
                                   unsigned n_inputs, unsigned subgraphid,
                                   unsigned * nodeid_out);
int fflowml_graph_evaluate_st(unsigned gid, const unsigned long long * xin,
                              unsigned n_xin, int prime_no,
                              unsigned long long * xout_buf,
                              unsigned * nparsout_out);
int fflowml_graph_evaluate_list_st(unsigned gid, const unsigned long long * xin,
                                   unsigned npoints, unsigned xin_row_len,
                                   int nthreads, int prime_no,
                                   unsigned long long * xout_buf,
                                   int * point_ok);
long long fflowml_alg_count_sample_points_st(unsigned id, int nthreads,
                                             unsigned * opt_data,
                                             const char * file,
                                             unsigned * count);
int fflowml_dump_degrees_st(unsigned gid, const char * filename);
int fflowml_load_degrees_st(unsigned gid, const char * filename);
int fflowml_dump_sample_points_st(unsigned gid, const char * filename,
                                  unsigned * opt_data);
long long fflowml_samples_file_size_st(const char * filename);














