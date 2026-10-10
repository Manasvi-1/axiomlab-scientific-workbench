#include <algorithm>
#include <fstream>
#include <fflow/gcd.hh>
#include <fflow/mp_functions.hh>
#include <fflow/polynomial.hh>
#include <fflow/mp_multivariate_reconstruction.hh>
#include <fflow/alg_mp_reconstruction.hh>
#include <fflow/mp_gcd.hh>
#include <fflow/primes.hh>
#include <fflow/ostream.h>
#include <fflow/json.hh>
#include <fflow/graph.hh>
#include <fflow/subgraph.hh>
#include <fflow/alg_lists.hh>
#include <fflow/alg_functions.hh>
#include <fflow/analytic_solver.hh>
#include <fflow/analytic_fit.hh>
#include <fflow/numeric_solver.hh>
#include <fflow/numeric_fit.hh>
#include <fflow/alg_laurent.hh>
#include <fflow/subgraph_fit.hh>
#include <fflow/subgraph_reconstruct.hh>
#include <fflow/node_solver.hh>
#include <fflow/cached_subgraph.hh>

//Taken from finiteflow, modified by X.G

using namespace fflow;

//namespace  {

  // global data

  //const UInt DEFAULT_MOD = BIG_UINT_PRIMES[BIG_UINT_PRIMES_SIZE-1];

  // mathematica global context
  Session session;

  // internal classes, functions and methods
  struct ReconstructionOptions get_rec_opt(unsigned * opt_data, ReconstructionOptions opt)
  {

    if (opt_data[0] >= 0)
      opt.n_checks = opt_data[0];
    if (opt_data[1] >= 0)
      opt.n_uchecks = opt_data[1];
    if (opt_data[2] >= 0)
      opt.n_singular = opt_data[2];
    if (opt_data[3] >= 0)
      opt.start_mod = opt_data[3];
    if (opt_data[4] >= 0)
      opt.max_primes = opt_data[4];
    if (opt_data[5] >= 0)
      opt.max_deg = opt_data[5];
    if (opt_data[6] >= 0)
      opt.dbginfo = opt_data[6];

    return opt;
  }

  struct ReconstructionOptions get_rec_opt(unsigned * opt_data)
  {
    return get_rec_opt (opt_data, ReconstructionOptions());
  }


  void put_sparse_poly_mono(FILE * fp , const MPReconstructedPoly & p)
  {
    const std::size_t psize = p.size();
    const std::size_t nvars = p.nvars();

    void (*gmpfreefunc) (void *, size_t);
    mp_get_memory_functions (0, 0, &gmpfreefunc);

    if (psize == 0) {
      Monomial mono(nvars);
      const Monomial::VarExponent * exp = mono.exponents();
      for(unsigned i =0; i<nvars; ++i)
      {
      	fprintf(fp, "%u ", exp[i]);
      }
      return;
    }

    for (unsigned i=0; i<psize; ++i) {
      const Monomial::VarExponent * exp = p.monomial(i).exponents();
      for(unsigned j =0; j<nvars; ++j)
      {
      	fprintf(fp, "%u ", exp[j]);
      }
      //char * coeff = mpq_get_str(0, 10, p.coeff(i).get());
      //MLPutString(mlp, coeff);
      //(*gmpfreefunc)(coeff, std::strlen(coeff)+1);
    }
  }

  void put_sparse_poly_coeff(FILE * fp , const MPReconstructedPoly & p)
  {
    const std::size_t psize = p.size();
    const std::size_t nvars = p.nvars();

    void (*gmpfreefunc) (void *, size_t);
    mp_get_memory_functions (0, 0, &gmpfreefunc);

    if (psize == 0) {
      fprintf(fp, "%s ", "0");
      return;
    }

    for (unsigned i=0; i<psize; ++i) {
      char * coeff = mpq_get_str(0, 10, p.coeff(i).get());
      fprintf(fp, "%s ", coeff);
      (*gmpfreefunc)(coeff, std::strlen(coeff)+1);
    }
  }



  void put_sparse_ratfun_mono(FILE * fp, const MPReconstructedRatFun & f)
  {
    put_sparse_poly_mono(fp, f.numerator());
    put_sparse_poly_mono(fp, f.denominator());
  }

  void put_sparse_ratfun_coeff(FILE * fp, const MPReconstructedRatFun & f)
  {
    put_sparse_poly_coeff(fp, f.numerator());
    put_sparse_poly_coeff(fp, f.denominator());
  }

  void put_sparse_ratfun_part(FILE * fp, const MPReconstructedRatFun & f)
  {
    const MPReconstructedPoly & p = f.numerator();
    std::size_t psize = p.size();

    if(psize==0){
    	fprintf(fp, "%u ", 1);
    }
    else{
    	fprintf(fp, "%u ", (int)psize);
    }

	const MPReconstructedPoly & q = f.denominator();
	std::size_t qsize = q.size();
    qsize = q.size();

    if(qsize==0){
    	fprintf(fp, "%u ", 1);
    }
    else{
    	fprintf(fp, "%u ", (int)qsize);
    }    
  }

  void put_mprat(FILE * fp, const MPRational & q,
                 void (*gmpfreefunc) (void *, size_t))
  {
    if (q.sign() == 0) {
      fprintf(fp, "%s ", "0");
    } else {
      char * coeff = mpq_get_str(0, 10, q.get());
      fprintf(fp, "%s ", coeff);
      (*gmpfreefunc)(coeff, std::strlen(coeff)+1);
    }
  }
  
//return 0 if success
//delimiter is ' '
//this requirement is satisfied by recmod.exe, which call put_sparse_ratfun_coeff
int load_recmod_coeff(char *filename, UInt * xout, unsigned start, unsigned nparsout)
{
    std::ifstream file;
    file.open(filename, std::ios::in);
    if(file.fail())
        return 2;
    
    if (start)
    {
        for(unsigned j =0; j <start; ++j){
            file.ignore(256,' ');
        }
    }
    
    for(unsigned j =0; j<nparsout;++j){
        file>>xout[j];
        if (file.fail())
            return 2;
    }
    
    return 0;
}
/*  according to this function, refer how to use Monomial 
UInt eval(const Monomial & m, const UInt x[], Mod mod) const
    {
      const Monomial::VarExponent * exp = m.exponents();
      UInt res = m.coeff();
      for (unsigned i=0; i<n_vars; ++i)
        res = mul_mod(res, power(x[i],exp[i],mod), mod);
      return res;
    }
*/

//}//namespace

//extern "C" {
unsigned fflowml_new_graph(unsigned nvars)
{
	//new graph
	unsigned graphid = session.new_graph();
	Graph * graph = session.graph(graphid);
	//set input variables
	//inputid in fact is 0
	unsigned inputid = graph->set_input_vars(nvars);
	return graphid;
}

unsigned fflowml_graph_dummy(unsigned nin, unsigned nout)
  {
    unsigned id = session.new_dummy_graph(nin, nout);
    return id;
  }


void fflowml_graph_delete(unsigned id)
  {
    session.delete_graph(id);
    return;
  }

//supose each node only invloves one input node
unsigned fflowml_alg_json_sparse_system(unsigned graphid, int * nodes, char * filename0)
{
  	//inputs
    std::vector<unsigned> inputnodes;
    inputnodes.resize(1);
    std::copy(nodes, nodes+1, inputnodes.data());

    //algorithm
    typedef AnalyticSparseSolverData Data;
    std::unique_ptr<AnalyticSparseSolver> algptr(new AnalyticSparseSolver());
    std::unique_ptr<Data> data(new Data());
    auto & alg = *algptr;
    const char *filename = filename0;
    unsigned needed_workspace;
    Ret ret = json_sparse_system(filename, alg, *data, needed_workspace);

    Graph * graph = session.graph(graphid);
    unsigned id = graph->new_node(std::move(algptr), std::move(data),
                                  inputnodes.data());

    session.main_context()->ww.ensure_size(needed_workspace);
    return id;
}

void fflowml_alg_system_only_homogeneous(unsigned id, unsigned nodeid)
{
    bool okay = true;

    Algorithm * alg = session.algorithm(id, nodeid);
    if (!alg || !alg->is_mutable())
      okay = false;

    if (okay) {
      if (dynamic_cast<DenseLinearSolver *>(alg)) {
          DenseLinearSolver & ls = *static_cast<DenseLinearSolver *>(alg);
          ls.only_homogeneous();
          session.invalidate_subctxt_alg_data(id, nodeid);

      } else if (dynamic_cast<SparseLinearSolver *>(alg)) {
          SparseLinearSolver & ls = *static_cast<SparseLinearSolver *>(alg);
          ls.only_homogeneous();
          session.invalidate_subctxt_alg_data(id, nodeid);

      } else {
        okay = false;
      }
    }
}

void fflowml_graph_set_out_node(unsigned graphid, unsigned nodeid)
{
    session.set_output_node(graphid, nodeid);

}


//"PrimeNo", "MaxSingularPoints", Automatic->-1
void fflowml_alg_set_learning_options(unsigned id, unsigned nodeid, unsigned primeno )
{

    int maxsingular=-1;

    if (!session.node_exists(id, nodeid)) {
      std::cout<<"node not exists"<<std::endl;
      exit(0);
    }


    LearningOptions & opt = session.node(id, nodeid)->learn_opt;

    if (primeno >= 0)
      opt.prime_no = primeno;
    if (maxsingular >= 0)
      opt.n_singular = maxsingular;
}

void fflowml_alg_learn(unsigned id)
{
    Ret ret = session.learn(id);

    if (ret != SUCCESS) {
      std::cout<<"learn failed"<<std::endl;
      exit(0);
    }

    Graph * g = session.graph(id);
    unsigned nparsout = g->nparsout;

}


int fflowml_graph_evaluate(unsigned gid, unsigned long long * xin, unsigned  n_xin, unsigned prime_no )
{


    std::unique_ptr<UInt[]> x;
    x.reset(new UInt[n_xin]);
    std::copy(xin, xin+n_xin, x.get());


    Graph * g = session.graph(gid);
    if (!session.graph_can_be_evaluated(gid)) {
       std::cout<<"failed"<<std::endl;
       return 0;
    }


    unsigned nparsin = g->nparsin[0];


    Mod mod(BIG_UINT_PRIMES[prime_no]);
    unsigned nparsout = g->nparsout;
    std::unique_ptr<UInt[]> xout;
    xout.reset(new UInt[nparsout]);

    {
      const UInt * xxin = x.get();
      Context * ctxt = session.main_context();
      Ret ret = g->evaluate(ctxt, &xxin, mod,
                            ctxt->graph_data(gid),
                            xout.get());
      if (ret != SUCCESS)  {
        std::cout<<"evaluate failed"<<std::endl;
        return 0;      
      }
    }

    std::cout<<"nparseout->"<<nparsout<<std::endl;
    const UInt * xxout = xout.get();
    std::cout<<*xxout<<std::endl;
    
	for(unsigned i=0;i<nparsout;++i)
    {
		printf("%llu ", (unsigned long long)xout[i]);
    }

	return 0;

}

//return indep_eqs
unsigned fflowml_alg_mark_and_sweep_eqs(unsigned id, unsigned nodeid)
  {
    // note: The algorithm doesn't need to be mutable, because
    // input/output are unchanged.  AlgorithmData is however
    // invalidated in subcontexts
    Algorithm * alg = session.algorithm(id, nodeid);

    if (!alg) {
      std::cout<<"failed"<<std::endl;
    } else if (dynamic_cast<SparseLinearSolver *>(alg)) {
      SparseLinearSolver & ls = *static_cast<SparseLinearSolver *>(alg);
      if (ls.marked_and_sweeped()) {
        std::cout<<"failed"<<std::endl;
      } else {
        ls.mark_and_sweep_eqs(session.alg_data(id, nodeid));
        session.invalidate_subctxt_alg_data(id, nodeid);
        return ls.n_indep_eqs();
      }
    } else {
      std::cout<<"failed"<<std::endl;
    }

	std::cout<<"failed"<<std::endl; 
	return 1;  
  }


void fflowml_alg_delete_unneeded_eqs(unsigned id, unsigned nodeid)
  {

    Algorithm * alg = session.algorithm(id, nodeid);
    if (!alg) {
      std::cout<<"failed"<<std::endl;

    } else if (dynamic_cast<AnalyticSparseSolver *>(alg)) {
      AnalyticSparseSolver & ls = *static_cast<AnalyticSparseSolver *>(alg);
      ls.delete_unneeded_eqs(session.alg_data(id, nodeid));
      session.invalidate_subctxt_alg_data(id, nodeid);

    } else if (dynamic_cast<NumericSparseSolver *>(alg)) {
      NumericSparseSolver & ls = *static_cast<NumericSparseSolver *>(alg);
      ls.delete_unneeded_eqs(session.alg_data(id, nodeid));
      session.invalidate_subctxt_alg_data(id, nodeid);
      

    } else {
      std::cout<<"failed"<<std::endl;
    }

  }



unsigned fflowml_alg_nonzero(unsigned graphid, int *nodes)
{

    std::vector<unsigned> inputnodes;
    inputnodes.resize(1);
    std::copy(nodes, nodes+1, inputnodes.data());
 
    if (!session.graph_exists(graphid) || inputnodes.size() != 1) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    }

    Graph * graph = session.graph(graphid);

    std::unique_ptr<NonZeroes> algptr(new NonZeroes());
    auto & alg = *algptr;

    Node * innode = session.node(graphid, inputnodes[0]);
    if (!innode) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    }

    alg.init(innode->algorithm()->nparsout);
    unsigned id = graph->new_node(std::move(algptr), nullptr,
                                  inputnodes.data());

    if (id == ALG_NO_ID) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    } 

    return id;
}


void fflowml_alg_all_degrees(unsigned id, unsigned nthreads, unsigned * opt_data)
{
    
    if (nthreads < 0)
      nthreads = 0;
    ReconstructionOptions opt = get_rec_opt(opt_data);

    Ret ret = session.parallel_all_degrees(id, nthreads, opt);

    if (ret != SUCCESS) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    }

}

//} // extern "C"  

void fflowml_dump_degrees(unsigned gid, char * filename)
{
    Ret ret = session.dump_degrees(gid, filename);
    if (ret != SUCCESS) {
      std::cout<<"failed"<<std::endl;
    } 

}


void fflowml_load_degrees(unsigned gid, char * filename)
  {
    Ret ret = session.load_degrees(gid, filename);
    if (ret != SUCCESS) {
      std::cout<<"failed"<<std::endl;
    } 
  }


void fflowml_dump_sample_points(unsigned gid, char * filename, unsigned * opt_data)
  {
  	ReconstructionOptions opt = get_rec_opt(opt_data);
    Ret ret = session.dump_sample_points(gid, opt, filename);
    if (ret != SUCCESS) {
      std::cout<<"failed"<<std::endl;
    } 
    return ;
  }

unsigned  fflowml_samples_file_size(char * filename)
  {
    UInt size = samples_file_size(filename);
    if (size == FAILED) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    } 
    return (unsigned)size;
  }

void fflowml_dump_evaluations(unsigned gid, char *filename)
 {
    Ret ret = session.dump_evaluations(gid, filename);
    if (ret != SUCCESS) {
      std::cout<<"failed"<<std::endl;
    }
 }


//evaluations may be distributed in many files
//evals is a file that list all evaluation'filenames
//maximal file size ->1MB
void fflowml_load_evaluations(unsigned gid, char * list_of_filename )
  {

  	//read list of filenames
  	char * string = (char *)malloc(1000000);
  	FILE *fp =fopen(list_of_filename, "r");
  	while(!feof(fp)){
  		fscanf(fp,"%s", string);
  	}
  	fclose(fp);

  	//to filename
    std::vector<const char *> filename;
    char * name;
    name = strsep(&string,",");
    while(name!=NULL)
    {
    	filename.push_back(name);
    	name = strsep(&string,",");
    }
    
    Ret ret = session.load_evaluations(gid, filename.data(), filename.size());

 	free(string);
 	

    if (ret != SUCCESS) {
      std::cout<<"failed"<<std::endl;
    }
  }


void fflowml_alg_sample_from_points(unsigned id, unsigned nthreads, unsigned * opt_data, char * filename, unsigned samples_start, unsigned samples_size)
  {
 
    if (nthreads < 0)
      nthreads = 0;
    ReconstructionOptions opt = get_rec_opt(opt_data);

    std::string file;
    file = std::string(filename);

    SamplePointsFromFile pts(file.c_str(), samples_start, samples_size);
    session.parallel_sample(id, nthreads, opt, &pts);
  }

void fflowml_alg_reconstruct(unsigned id, unsigned nthreads, unsigned * opt_data, char * filename)
  {
    ReconstructionOptions opt = get_rec_opt(opt_data);

    Graph * g = session.graph(id);

    if (!g) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    }

    typedef MPReconstructedRatFun ResT;
    const unsigned nparsout = g->nparsout;
    std::unique_ptr<ResT[]> res (new ResT[nparsout]);

    Ret ret = session.parallel_reconstruct(id, res.get(), nthreads, opt);

    if (ret != SUCCESS) {

      if (ret == MISSING_SAMPLES) {
        std::cout<<"FiniteFlow`FFMissingPoints"<<std::endl;
        exit(0);
      }

      if (ret == MISSING_PRIMES) {
      	std::cout<<"FiniteFlow`FFMissingPrimes"<<std::endl;
        exit(0);
      }

      std::cout<<"failed"<<std::endl;
      exit(0);
    }

    //output
    char * string = (char *)malloc(strlen(filename) + 200);
    strcpy(string,filename);
    strcat(string,"_coeff");
    FILE *fp = fopen(string,"w");
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_coeff( fp , res[i]);
  	fclose(fp);
    
    strcpy(string,filename);
    strcat(string,"_mono");
    fp = fopen(string,"w");
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_mono( fp , res[i]);
  	fclose(fp);

  	strcpy(string,filename);
  	strcat(string,"_part");
    fp = fopen(string,"w");
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_part( fp , res[i]);
  	fclose(fp);

    free(string);
  	return;
  }

void fflowml_alg_reconstruct_mod(unsigned id, unsigned nthreads, unsigned * opt_data, char * filename)
  {
    ReconstructionOptions opt = get_rec_opt(opt_data);

    Graph * g = session.graph(id);

    if (!g) {
      std::cout<<"failed"<<std::endl;
      exit(0);
    }

    typedef MPReconstructedRatFun ResT;
    const unsigned nparsout = g->nparsout;
    std::unique_ptr<ResT[]> res (new ResT[nparsout]);

    Ret ret = session.parallel_reconstruct_mod(id, res.get(), nthreads, opt);

    if (ret != SUCCESS) {

      if (ret == MISSING_SAMPLES) {
        std::cout<<"FiniteFlow`FFMissingPoints"<<std::endl;
        exit(0);
      }

      if (ret == MISSING_PRIMES) {
      	std::cout<<"FiniteFlow`FFMissingPrimes"<<std::endl;
        exit(0);
      }

      std::cout<<"failed"<<std::endl;
      exit(0);
    }

  	//output
    char * string = (char *)malloc(strlen(filename) + 200);
    strcpy(string,filename);
    strcat(string,"_coeff");
    FILE *fp = fopen(string,"w");
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_coeff( fp , res[i]);
  	fclose(fp);
    
    strcpy(string,filename);
    strcat(string,"_mono");
    fp = fopen(string,"w");
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_mono( fp , res[i]);
  	fclose(fp);

  	strcpy(string,filename);
  	strcat(string,"_part");
    fp = fopen(string,"w");
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_part( fp , res[i]);
  	fclose(fp);

    free(string);
  	return;
  }

// ===========================================================================
// fflowC extension wrappers.
//
// This section: modifications Copyright (c) 2026 Anthropic, PBC;
// transcribed from FiniteFlow mathlink/fflowmlink.cc, Copyright (c) 2019
// Tiziano Peraro (MIT, see THIRD_PARTY.md). Created by Matthew D. Schwartz;
// code written by Claude (Anthropic) under his supervision.
//
// Each function below is a line-by-line transcription of the corresponding
// MathLink wrapper in finiteflow/mathlink/fflowmlink.cc (line numbers cited
// per function, from finiteflow commit 278344c,
// github.com/peraro/finiteflow), with the MLGet*/MLPut* traffic
// replaced by plain C arguments and return values.  The fflow Session calls
// are unchanged.
//
// Failure contract for THIS section (deliberately different from the
// upstream wrappers above, which print "failed" and/or exit(0)): every
// function returns a nonzero status (or a negative count) on failure and
// NEVER exits or prints on the success path.  Callers must check.
// Upstream wrappers above are left untouched.
// ===========================================================================

#include <fflow/alg_reconstruction.hh>

// 0 = success, 1 = failure (avoid clashing with fflow::SUCCESS/FAILED which
// are UInt64 sentinels, not process exit codes)
#define FFC_ST_OK 0
#define FFC_ST_FAILED 1

// Number of primes in fflow's BIG_UINT_PRIMES table (primes.hh).
unsigned fflowml_bigprimes_size(void)
{
  return BIG_UINT_PRIMES_SIZE;
}

// Transcribed from fflowmlink.cc:904-926 (fflowml_prime_no).
int fflowml_prime_no_st(int prime_no, unsigned long long * prime_out)
{
  if (prime_no < 0)                                    // :916
    prime_no = 0;                                      // :917

  if (unsigned(prime_no) < BIG_UINT_PRIMES_SIZE) {     // :919
    *prime_out = BIG_UINT_PRIMES[prime_no];            // :920
    return FFC_ST_OK;
  }
  return FFC_ST_FAILED;                                // :922 ($Failed)
}

// Transcribed from fflowmlink.cc:1138-1162 (fflowml_graph_nparsout).
int fflowml_graph_nparsout_st(unsigned id, unsigned * nparsout_out)
{
  if (!session.graph_exists(id))                       // :1150
    return FFC_ST_FAILED;                              // :1151 ($Failed)

  Graph * g = session.graph(id);                       // :1155
  if (!g->has_learned())                               // :1156
    return FFC_ST_FAILED;                              // :1157 ($Failed)

  *nparsout_out = g->nparsout;                         // :1159
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:1810-1857 (fflowml_alg_json_sparse_system).
// Same algorithm construction as the (unchecked) wrapper above; this variant
// propagates the json_sparse_system return value, which upstream fflowC.cc
// ignores.
int fflowml_alg_json_sparse_system_st(unsigned graphid, const int * nodes,
                                      const char * filename,
                                      unsigned * nodeid_out)
{
  std::vector<unsigned> inputnodes;                    // :1822
  inputnodes.resize(1);
  std::copy(nodes, nodes+1, inputnodes.data());

  typedef AnalyticSparseSolverData Data;               // :1826
  std::unique_ptr<AnalyticSparseSolver> algptr(new AnalyticSparseSolver());
  std::unique_ptr<Data> data(new Data());
  auto & alg = *algptr;

  unsigned needed_workspace;                           // :1833
  Ret ret = json_sparse_system(filename, alg, *data, needed_workspace); // :1834

  if (ret != SUCCESS || !session.graph_exists(graphid)) // :1839
    return FFC_ST_FAILED;                              // :1840 ($Failed)

  Graph * graph = session.graph(graphid);              // :1844
  unsigned id = graph->new_node(std::move(algptr), std::move(data),
                                inputnodes.data());    // :1845-1846

  if (id == ALG_NO_ID)                                 // :1848
    return FFC_ST_FAILED;                              // :1849 ($Failed)

  session.main_context()->ww.ensure_size(needed_workspace); // :1852
  *nodeid_out = id;                                    // :1851
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:1968-2009 (fflowml_alg_system_only_homogeneous).
// Status-returning variant of the (void) wrapper above.
int fflowml_alg_system_only_homogeneous_st(unsigned id, unsigned nodeid)
{
  bool okay = true;                                    // :1979

  Algorithm * alg = session.algorithm(id, nodeid);     // :1981
  if (!alg || !alg->is_mutable())                      // :1982
    okay = false;

  if (okay) {                                          // :1985
    if (dynamic_cast<DenseLinearSolver *>(alg)) {      // :1986
      DenseLinearSolver & ls = *static_cast<DenseLinearSolver *>(alg);
      ls.only_homogeneous();                           // :1988
      session.invalidate_subctxt_alg_data(id, nodeid); // :1989

    } else if (dynamic_cast<SparseLinearSolver *>(alg)) { // :1991
      SparseLinearSolver & ls = *static_cast<SparseLinearSolver *>(alg);
      ls.only_homogeneous();                           // :1993
      session.invalidate_subctxt_alg_data(id, nodeid); // :1994

    } else {
      okay = false;                                    // :1997
    }
  }

  return okay ? FFC_ST_OK : FFC_ST_FAILED;             // :2002-2005
}

// Transcribed from fflowmlink.cc:2167-2190 (fflowml_alg_learn), without the
// put_alg_info tail (use fflowml_alg_info_write for the learn payload).
int fflowml_alg_learn_st(unsigned id)
{
  Ret ret = session.learn(id);                         // :2180

  if (ret != SUCCESS)                                  // :2182
    return FFC_ST_FAILED;                              // :2183 ($Failed)

  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:2193-2218 (fflowml_alg_get_info) combined
// with put_alg_info (fflowmlink.cc:632-780).  This is the learn-payload
// getter: for linear solvers it exposes the learned DepVars / IndepVars
// (raw 0-based unknown-column indices, exactly the values MathLink sends
// before FiniteFlow.m post-processing), for NonZeroes nodes the non-zero
// output list.  Output is written to fp as machine-parseable text lines:
//   depvars <n> <v1> ... <vn>
//   indepvars <n> <v1> ... <vn>        (dense-output solvers)
//   sparseout <nlists> then one line "list <n> <e1> ... <en>" per output row
//   zerovars <n> <v1> ... <vn>         (dense solver only)
//   sparse_output <0|1>                (sparse solver only)
//   nonzero <nparsin> <n> <v1> ... <vn>  (NonZeroes node)
// Branches of put_alg_info not needed by the fflowcli drivers (LinearFit,
// SubgraphMultiFit, LaurentExpansion, SubgraphRec) are not transcribed;
// reaching one returns failure.
int fflowml_alg_info_write(unsigned graphid, int nodeid, FILE * fp)
{
  if (!session.graph_exists(graphid))                  // :2207
    return FFC_ST_FAILED;                              // :2208 ($Failed)

  if (nodeid < 0)                                      // :2212
    nodeid = session.graph(graphid)->out_node_id();    // :2213

  if (!session.node_exists(graphid, nodeid))           // put_alg_info :634
    return FFC_ST_FAILED;                              // :635 ($Failed)

  Algorithm * alg = session.node(graphid, nodeid)->algorithm(); // :638
  if (!alg)                                            // :639
    return FFC_ST_FAILED;                              // :640 (Null)

  if (dynamic_cast<DenseLinearSolver*>(alg)) {         // :643
    DenseLinearSolver & ls = *static_cast<DenseLinearSolver*>(alg);

    fprintf(fp, "depvars %u", (unsigned)ls.n_needed_depvars()); // :649-655
    for (unsigned i=0; i<ls.n_needed_depvars(); ++i)
      fprintf(fp, " %llu", (unsigned long long)ls.needed_depvars()[i]);
    fprintf(fp, "\n");

    fprintf(fp, "indepvars %u", (unsigned)ls.n_needed_indepvars()); // :657-664
    for (unsigned i=0; i<ls.n_needed_indepvars(); ++i)
      fprintf(fp, " %llu", (unsigned long long)ls.needed_indepvars()[i]);
    fprintf(fp, "\n");

    std::vector<int> zeroes;                           // :666-671
    zeroes.reserve(20);
    for (unsigned i=0; i<ls.nvars(); ++i)
      if (!(ls.xinfo()[i] & LSVar::IS_NON_ZERO))
        zeroes.push_back(i);
    fprintf(fp, "zerovars %u", (unsigned)zeroes.size());
    for (unsigned i=0; i<zeroes.size(); ++i)
      fprintf(fp, " %d", zeroes[i]);
    fprintf(fp, "\n");

  } else if (dynamic_cast<SparseLinearSolver*>(alg)) { // :673
    SparseLinearSolver & ls = *static_cast<SparseLinearSolver*>(alg);

    fprintf(fp, "depvars %u", (unsigned)ls.n_needed_depvars()); // :679-685
    for (unsigned i=0; i<ls.n_needed_depvars(); ++i)
      fprintf(fp, " %llu", (unsigned long long)ls.needed_depvars()[i]);
    fprintf(fp, "\n");

    if (!ls.output_is_sparse()) {                      // :687
      fprintf(fp, "indepvars %u", (unsigned)ls.n_needed_indepvars()); // :688-695
      for (unsigned i=0; i<ls.n_needed_indepvars(); ++i)
        fprintf(fp, " %llu", (unsigned long long)ls.needed_indepvars()[i]);
      fprintf(fp, "\n");
    } else {                                           // :696
      const auto & spdata = *(ls.sparse_output_data());// :697
      fprintf(fp, "sparseout %u\n", (unsigned)spdata.size()); // :698
      for (const auto & elist : spdata) {              // :699-703
        fprintf(fp, "list %u", (unsigned)elist.size());
        for (unsigned e : elist)
          fprintf(fp, " %u", e);
        fprintf(fp, "\n");
      }
    }

    fprintf(fp, "sparse_output %d\n", int(ls.output_is_sparse())); // :706

  } else if (dynamic_cast<NonZeroes*>(alg)) {          // :776
    NonZeroes & salg = *static_cast<NonZeroes*>(alg);
    fprintf(fp, "nonzero %u %u", salg.nparsin[0], salg.nparsout); // :779-780
    for (unsigned i=0; i<salg.nparsout; ++i)
      fprintf(fp, " %u", salg.non_zeroes()[i]);
    fprintf(fp, "\n");

  } else {
    // LinearFit/SubgraphMultiFit/Laurent/SubgraphRec branches
    // (fflowmlink.cc:708-775, 782-830) are not needed by the fflowcli
    // drivers and are not transcribed; reaching one returns failure.
    return FFC_ST_FAILED;
  }

  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:2397-2433 (fflowml_alg_all_degrees).
// Status-returning variant of the exit(0)-on-failure wrapper above.
int fflowml_alg_all_degrees_st(unsigned id, int nthreads, unsigned * opt_data)
{
  if (nthreads < 0)                                    // :2409
    nthreads = 0;                                      // :2410
  ReconstructionOptions opt = get_rec_opt(opt_data);   // :2411

  Ret ret = session.parallel_all_degrees(id, nthreads, opt); // :2414

  if (ret != SUCCESS)                                  // :2416
    return FFC_ST_FAILED;                              // :2417 ($Failed)

  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:2605-2642 (fflowml_alg_univariate_reconstruct).
// Instead of MLPut-ing the reconstructed rational functions (:2637-2639),
// results are written in Blade's recmod file convention
// <filename>_{coeff,mono,part} using the put_sparse_ratfun_* helpers above
// (coefficients are exact rationals here, not residues).
int fflowml_alg_univariate_reconstruct_st(unsigned id, unsigned * opt_data,
                                          const char * filename)
{
  ReconstructionOptions opt = get_rec_opt(opt_data);   // :2616

  Graph * g = session.graph(id);                       // :2619

  if (!g)                                              // :2621
    return FFC_ST_FAILED;                              // :2622 ($Failed)

  typedef MPReconstructedRatFun ResT;                  // :2626
  const unsigned nparsout = g->nparsout;               // :2627
  std::unique_ptr<ResT[]> res (new ResT[nparsout]);    // :2628

  Ret ret = session.reconstruct_univariate(id, res.get(), opt); // :2630

  if (ret != SUCCESS)                                  // :2632
    return FFC_ST_FAILED;                              // :2633 ($Failed)

  // file output (same layout as fflowml_alg_reconstruct above)
  std::string base(filename);
  {
    FILE * fp = fopen((base + "_coeff").c_str(), "w");
    if (!fp) return FFC_ST_FAILED;
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_coeff(fp, res[i]);
    if (fclose(fp) != 0) return FFC_ST_FAILED;
  }
  {
    FILE * fp = fopen((base + "_mono").c_str(), "w");
    if (!fp) return FFC_ST_FAILED;
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_mono(fp, res[i]);
    if (fclose(fp) != 0) return FFC_ST_FAILED;
  }
  {
    FILE * fp = fopen((base + "_part").c_str(), "w");
    if (!fp) return FFC_ST_FAILED;
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_part(fp, res[i]);
    if (fclose(fp) != 0) return FFC_ST_FAILED;
  }

  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:2645-2683 (fflowml_alg_univariate_reconstruct_mod).
// Same file-output convention as fflowml_alg_univariate_reconstruct_st.
int fflowml_alg_univariate_reconstruct_mod_st(unsigned id, unsigned * opt_data,
                                              const char * filename)
{
  ReconstructionOptions opt = get_rec_opt(opt_data);   // :2657

  Graph * g = session.graph(id);                       // :2660

  if (!g)                                              // :2662
    return FFC_ST_FAILED;                              // :2663 ($Failed)

  typedef MPReconstructedRatFun ResT;                  // :2667
  const unsigned nparsout = g->nparsout;               // :2668
  std::unique_ptr<ResT[]> res (new ResT[nparsout]);    // :2669

  Ret ret = session.reconstruct_univariate_mod(id, res.get(), opt); // :2671

  if (ret != SUCCESS)                                  // :2673
    return FFC_ST_FAILED;                              // :2674 ($Failed)

  std::string base(filename);
  {
    FILE * fp = fopen((base + "_coeff").c_str(), "w");
    if (!fp) return FFC_ST_FAILED;
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_coeff(fp, res[i]);
    if (fclose(fp) != 0) return FFC_ST_FAILED;
  }
  {
    FILE * fp = fopen((base + "_mono").c_str(), "w");
    if (!fp) return FFC_ST_FAILED;
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_mono(fp, res[i]);
    if (fclose(fp) != 0) return FFC_ST_FAILED;
  }
  {
    FILE * fp = fopen((base + "_part").c_str(), "w");
    if (!fp) return FFC_ST_FAILED;
    for (unsigned i=0; i<nparsout; ++i)
      put_sparse_ratfun_part(fp, res[i]);
    if (fclose(fp) != 0) return FFC_ST_FAILED;
  }

  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:3052-3111 (fflowml_alg_take).
// elems_pairs = flat array of n_pairs (list, el) pairs, both 0-based, where
// "list" indexes the input nodes array and "el" the output slot of that node
// (same encoding MathLink reads at :3081-3089).
int fflowml_alg_take_st(unsigned graphid, const int * nodes, unsigned n_nodes,
                        const unsigned * elems_pairs, unsigned n_pairs,
                        unsigned * nodeid_out)
{
  std::vector<unsigned> inputnodes(nodes, nodes + n_nodes); // :3062-3064

  std::unique_ptr<Take> algptr(new Take());            // :3066
  Take & alg = *algptr;                                // :3067
  std::vector<unsigned> nparsin(inputnodes.size());    // :3068
  for (unsigned i=0; i<inputnodes.size(); ++i) {       // :3069
    Node * node = session.node(graphid, inputnodes[i]); // :3070
    if (!node)                                         // :3071
      return FFC_ST_FAILED;                            // :3073 ($Failed)
    nparsin[i] = node->algorithm()->nparsout;          // :3076
  }

  std::vector<Take::InputEl> elems;                    // :3079
  elems.resize(n_pairs);                               // :3082
  for (unsigned j=0; j<n_pairs; ++j) {                 // :3083
    elems[j].list = elems_pairs[2*j];                  // :3086
    elems[j].el = elems_pairs[2*j+1];                  // :3088
  }

  Ret ret = alg.init(nparsin.data(), nparsin.size(), std::move(elems)); // :3091

  if (!session.graph_exists(graphid) || ret != SUCCESS) // :3095
    return FFC_ST_FAILED;                              // :3096 ($Failed)

  Graph * graph = session.graph(graphid);              // :3100
  unsigned id = graph->new_node(std::move(algptr), nullptr,
                                inputnodes.data());    // :3101-3102

  if (id == ALG_NO_ID)                                 // :3104
    return FFC_ST_FAILED;                              // :3105 ($Failed)

  *nodeid_out = id;                                    // :3107
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:1312-1367 (fflowml_alg_simple_subgraph).
int fflowml_alg_simple_subgraph_st(unsigned graphid, const int * inputnodes_in,
                                   unsigned n_inputs, unsigned subgraphid,
                                   unsigned * nodeid_out)
{
  std::vector<unsigned> inputnodes(inputnodes_in, inputnodes_in + n_inputs); // :1322-1324

  typedef SubGraphData Data;                           // :1327
  std::unique_ptr<SimpleSubGraph> algptr(new SimpleSubGraph());
  std::unique_ptr<Data> data(new Data());

  if (!session.graph_exists(graphid))                  // :1333
    return FFC_ST_FAILED;                              // :1334 ($Failed)

  std::vector<unsigned> nparsin(inputnodes.size());    // :1338
  for (unsigned i=0; i<inputnodes.size(); ++i) {       // :1339
    Node * node = session.node(graphid, inputnodes[i]); // :1340
    if (!node)                                         // :1341
      return FFC_ST_FAILED;                            // :1342 ($Failed)
    nparsin[i] = node->algorithm()->nparsout;          // :1345
  }

  Ret ret = algptr->init(session, subgraphid, *data,
                         nparsin.data(), nparsin.size()); // :1348-1349

  if (ret != SUCCESS)                                  // :1351
    return FFC_ST_FAILED;                              // :1352 ($Failed)

  Graph * graph = session.graph(graphid);              // :1356
  unsigned id = graph->new_node(std::move(algptr), std::move(data),
                                inputnodes.data());    // :1357-1358

  if (id == ALG_NO_ID)                                 // :1360
    return FFC_ST_FAILED;                              // :1361 ($Failed)

  *nodeid_out = id;                                    // :1363
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:4201-4258 (fflowml_graph_evaluate), returning
// the outputs in a caller-provided buffer instead of MLPutInteger64List
// (:4256).  xout_buf must have room for the graph's nparsout entries;
// *nparsout_out is set on success.  NOTE: upstream :4234 tests
// `prime_no > BIG_UINT_PRIMES_SIZE`; this transcription rejects
// prime_no >= BIG_UINT_PRIMES_SIZE (fflowmlink.cc:4234 uses >).
int fflowml_graph_evaluate_st(unsigned gid, const unsigned long long * xin,
                              unsigned n_xin, int prime_no,
                              unsigned long long * xout_buf,
                              unsigned * nparsout_out)
{
  std::unique_ptr<UInt[]> x;                           // :4212
  x.reset(new UInt[n_xin]);                            // :4214
  std::copy(xin, xin+n_xin, x.get());                  // :4215

  Graph * g = session.graph(gid);                      // :4223
  if (!session.graph_can_be_evaluated(gid))            // :4224
    return FFC_ST_FAILED;                              // :4225 ($Failed)

  if (prime_no < 0)                                    // :4229
    prime_no = 0;                                      // :4230

  unsigned nparsin = g->nparsin[0];                    // :4232
  if (nparsin != n_xin ||
      unsigned(prime_no) >= BIG_UINT_PRIMES_SIZE)      // :4233-4234 (>= not >)
    return FFC_ST_FAILED;                              // :4235 ($Failed)

  Mod mod(BIG_UINT_PRIMES[prime_no]);                  // :4239
  unsigned nparsout = g->nparsout;                     // :4240
  std::unique_ptr<UInt[]> xout;                        // :4241
  xout.reset(new UInt[nparsout]);                      // :4242

  {
    const UInt * xxin = x.get();                       // :4245
    Context * ctxt = session.main_context();           // :4246
    Ret ret = g->evaluate(ctxt, &xxin, mod,            // :4247
                          ctxt->graph_data(gid),
                          xout.get());
    if (ret != SUCCESS)                                // :4250
      return FFC_ST_FAILED;                            // :4251 ($Failed)
  }

  std::copy(xout.get(), xout.get()+nparsout, xout_buf); // :4256
  *nparsout_out = nparsout;
  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:4265-4349 (fflowml_graph_evaluate_list) —
// the parallel evaluate-many surface (WL FFGraphEvaluateMany).
//   xin:         flat npoints x xin_row_len array; each row is
//                x_1..x_nparsin [, prime_id] exactly as MathLink receives it
//                (:4311-4326): row length nparsin uses the default prime_no,
//                row length nparsin+1 carries a per-point prime ID (an index
//                into BIG_UINT_PRIMES, NOT a prime value).
//   xout:        flat npoints x nparsout output buffer.
//   point_ok[j]: 1 if point j evaluated, 0 if it FAILED (:4342-4345 puts
//                $Failed per point; the overall call still succeeds).
int fflowml_graph_evaluate_list_st(unsigned gid, const unsigned long long * xin,
                                   unsigned npoints, unsigned xin_row_len,
                                   int nthreads, int prime_no,
                                   unsigned long long * xout_buf,
                                   int * point_ok)
{
  const UInt max_primes = BIG_UINT_PRIMES_SIZE;        // :4270

  Graph * g = session.graph(gid);                      // :4276

  if (!session.graph_can_be_evaluated(gid))            // :4278
    return FFC_ST_FAILED;                              // :4280 ($Failed)

  unsigned nparsin = g->nparsin[0];                    // :4284
  unsigned nparsout = g->nparsout;                     // :4285

  if (nthreads < 0)                                    // :4290
    nthreads = 0;                                      // :4291

  if (prime_no < 0)                                    // :4297
    prime_no = 0;                                      // :4298
  if (unsigned(prime_no) >= BIG_UINT_PRIMES_SIZE)      // :4299
    return FFC_ST_FAILED;                              // :4301 ($Failed)

  std::unique_ptr<UInt[]> x;                           // :4307
  SamplePointsVector points;                           // :4308
  points.reserve(npoints);                             // :4310
  for (unsigned j=0; j<npoints; ++j) {                 // :4311
    const unsigned long long * row = xin + (std::size_t)j*xin_row_len;
    unsigned n_xin = xin_row_len;
    if ((n_xin != nparsin && n_xin != nparsin+1) ||
        (n_xin == nparsin+1 && UInt(row[nparsin]) >= max_primes)) // :4313-4314
      return FFC_ST_FAILED;                            // :4316 ($Failed)
    x.reset(new UInt[nparsin+1]);                      // :4319
    std::copy(row, row+n_xin, x.get());                // :4320
    if (n_xin == nparsin)                              // :4321
      x[nparsin] = BIG_UINT_PRIMES[prime_no];          // :4322
    else
      x[nparsin] = BIG_UINT_PRIMES[x[nparsin]];        // :4324
    points.push_back(std::move(x));                    // :4325
  }

  SamplePointsVector xout;                             // :4331
  {
    Ret ret = session.evaluate_list(gid, points, xout, nthreads); // :4333
    if (ret != SUCCESS)                                // :4334
      return FFC_ST_FAILED;                            // :4335 ($Failed)
  }

  for (unsigned j=0; j<npoints; ++j) {                 // :4341
    if (xout[j][0] == FAILED) {                        // :4342
      point_ok[j] = 0;                                 // :4343 ($Failed)
    } else {
      point_ok[j] = 1;
      std::copy(xout[j].get(), xout[j].get()+nparsout,
                xout_buf + (std::size_t)j*nparsout);   // :4345
    }
  }

  return FFC_ST_OK;
}

// Transcribed from fflowmlink.cc:4425-4470 (fflowml_alg_count_sample_points).
// Returns the total number of sample points (>= 0), or -1 on failure.
// count[] (size = graph nparsout) receives the per-output point counts.
// file may be NULL/empty: points are then generated from a degree scan
// (session semantics, graph.cc:1870-1919); otherwise points are loaded from
// the given sample-points file.
long long fflowml_alg_count_sample_points_st(unsigned id, int nthreads,
                                             unsigned * opt_data,
                                             const char * file,
                                             unsigned * count)
{
  if (nthreads < 0)                                    // :4437
    nthreads = 0;                                      // :4438
  ReconstructionOptions opt = get_rec_opt(opt_data);   // :4439

  Graph * graph = session.graph(id);                   // :4451
  if (graph == nullptr)                                // :4452
    return -1;                                         // :4453 ($Failed)

  unsigned nparsout = graph->nparsout;                 // :4456
  const char * cfile = (file && file[0]) ? file : nullptr; // :4458
  Ret ret = session.count_sample_points(id, opt, count, nthreads, cfile); // :4459
  if (ret == FAILED)                                   // :4461
    return -1;                                         // :4462 ($Failed)

  (void)nparsout;
  return (long long)ret;                               // :4465 (total count)
}

// Status-returning variants of the void wrappers above (the MathLink
// originals DO check the session return: cited lines).

// fflowmlink.cc:4030-4051 (fflowml_dump_degrees), ret check :4043.
int fflowml_dump_degrees_st(unsigned gid, const char * filename)
{
  Ret ret = session.dump_degrees(gid, filename);       // :4039
  return (ret != SUCCESS) ? FFC_ST_FAILED : FFC_ST_OK; // :4043-4047
}

// fflowmlink.cc:4053-4074 (fflowml_load_degrees), ret check :4066.
int fflowml_load_degrees_st(unsigned gid, const char * filename)
{
  Ret ret = session.load_degrees(gid, filename);       // :4062
  return (ret != SUCCESS) ? FFC_ST_FAILED : FFC_ST_OK; // :4066-4070
}

// fflowmlink.cc:4076-4098 (fflowml_dump_sample_points), ret check :4089.
int fflowml_dump_sample_points_st(unsigned gid, const char * filename,
                                  unsigned * opt_data)
{
  ReconstructionOptions opt = get_rec_opt(opt_data);   // :4086
  Ret ret = session.dump_sample_points(gid, opt, filename); // :4087
  return (ret != SUCCESS) ? FFC_ST_FAILED : FFC_ST_OK; // :4089-4093
}

// fflowmlink.cc:4153-4174 (fflowml_samples_file_size).  Returns the sample
// count (>= 0) or -1 on failure (instead of exit(0) like the wrapper above).
long long fflowml_samples_file_size_st(const char * filename)
{
  UInt size = samples_file_size(filename);
  if (size == FAILED)
    return -1;                                         // ($Failed)
  return (long long)size;
}
