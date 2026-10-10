// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz; code written by
// Claude (Anthropic) under his supervision. Uses the FiniteFlow-derived wrappers in
// fflowC.cc (FiniteFlow is Copyright (c) 2019 Tiziano Peraro, MIT License; see ../../THIRD_PARTY.md).
//
// fflowcli_stream: sibling binary to fflowcli, compiled from its own
// translation units (this file + fflowC_stream.cc). It is never swapped in
// as the default driver; fflowcli remains the stock interface.
//
// Differences from stock fflowcli — confined to the evalmany subcommand plus
// the extension wrappers in fflowC_stream.cc; every other subcommand is
// byte-for-byte the stock code:
//
//   1. STREAMING WRITE: evalmany rows (fixed size rowlen+nparsout words) are
//      written per evaluation chunk as they are computed, instead of one
//      fwrite at completion.  A killed/failed run leaves a valid partial
//      file; --resume continues it (header + last-row cross-check against
//      the points file, trailing partial row truncated).  Output bytes are
//      identical to stock on the success path.
//
//   2. SUBGRAPH BUILD MODE (--subgraph): after the full graph build + learn,
//      the solver is restricted to the transitive support of the requested
//      needed list — the union of the points-file needed-output flag bits,
//      composed with --take when present — via reset_needed -> re-learn
//      (refills the elimination dependency record that reset_needed clears)
//      -> mark_and_sweep_eqs -> delete_unneeded_eqs.  Evaluation then runs on
//      the restricted system (each thread's working copy scales with the
//      support, not the full system).  Output layout/bytes unchanged: needed
//      outputs are remapped from the restricted output indexing.
//      --dump-sysinfo F persists the restricted solver info (F) plus the
//      full-layout map sidecar (F.fullmap).
//
//   3. SUBGRAPH LOAD MODE (--load-sysinfo F): rebuild using a previously
//      dumped sysinfo — the JSON parse SKIPS every equation outside the
//      recorded transitive support (fflow json has_info path), so the build
//      phase itself never materializes the full system.  Requires the same
//      --homog flag the info was dumped under.
//
// Everything below down to cmd_evalmany is stock fflowcli.cc.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
#include <algorithm>
#include <time.h>
#include <unistd.h>
#include <sys/stat.h>
#include <fflowC.hh>

// extension wrappers (fflowC_stream.cc; C++ linkage — signature mismatches
// fail at link time)
int fflowml_solver_stats_st(unsigned id, unsigned nodeid,
                            unsigned long long * neqs_out,
                            unsigned long long * nvars_out,
                            unsigned long long * n_indep_eqs_out,
                            unsigned long long * nndeps_out,
                            unsigned long long * nnindeps_out,
                            int * sparse_out_flag);
int fflowml_solver_needed_vars_st(unsigned id, unsigned nodeid,
                                  unsigned long long * deps_buf,
                                  unsigned long long * indeps_buf);
int fflowml_solver_reset_needed_st(unsigned id, unsigned nodeid,
                                   const unsigned * vars, unsigned n);
int fflowml_solver_mark_and_sweep_st(unsigned id, unsigned nodeid,
                                     unsigned long long * n_indep_eqs_out);
int fflowml_solver_delete_unneeded_st(unsigned id, unsigned nodeid);
int fflowml_solver_dump_info_st(unsigned id, unsigned nodeid,
                                const char * filename);
int fflowml_alg_json_sparse_system_with_info_st(unsigned graphid,
                                                const int * nodes,
                                                const char * jsonfile,
                                                const char * infofile,
                                                int homog,
                                                unsigned * nodeid_out);

// ---------------------------------------------------------------------------

static void die(const char * fmt, const char * a = NULL, const char * b = NULL)
{
    printf("FFLOWCLI-ERROR: ");
    printf(fmt, a ? a : "", b ? b : "");
    printf("\n");
    fflush(stdout);
    exit(1);
}

static unsigned arg_unsigned(const char * s, const char * what)
{
    char * end = NULL;
    long v = strtol(s, &end, 10);
    if (!end || *end != '\0' || v < 0)
        die("expected a nonnegative integer for %s, got '%s'", what, s);
    return (unsigned)v;
}

static unsigned long long arg_u64(const char * s, const char * what)
{
    char * end = NULL;
    unsigned long long v = strtoull(s, &end, 10);
    if (!end || *end != '\0')
        die("expected an unsigned integer for %s, got '%s'", what, s);
    return v;
}

// take file: whitespace-separated text "n idx_1 ... idx_n", idx 0-based into
// the outputs of the system node.
static std::vector<unsigned> read_take_file(const char * path)
{
    FILE * fp = fopen(path, "r");
    if (!fp)
        die("cannot open take file '%s'", path);
    unsigned long long n = 0;
    if (fscanf(fp, "%llu", &n) != 1)
        die("take file '%s': cannot read count", path);
    std::vector<unsigned> idx(n);
    for (unsigned long long i = 0; i < n; ++i) {
        unsigned long long v;
        if (fscanf(fp, "%llu", &v) != 1)
            die("take file '%s': truncated (expected %s entries)", path,
                std::to_string(n).c_str());
        idx[i] = (unsigned)v;
    }
    fclose(fp);
    if (idx.empty())
        die("take file '%s': empty selection", path);
    return idx;
}

struct GraphOpts {
    bool homog = false;
    const char * takefile = NULL;
    int nthreads = 0;
    unsigned primeid = 0;
    unsigned maxdeg = 1000;
    bool mod = false;
    bool via_subgraph = false;
    const char * pointsfile = NULL;
    unsigned expect_nout = 0; // 0 = no check
    // evalmany streaming/subgraph extensions
    bool resume = false;
    unsigned chunk = 0;       // 0 = auto
    bool subgraph = false;
    const char * dump_sysinfo = NULL;
    const char * load_sysinfo = NULL;
};

// consume trailing --options from argv[first..argc)
static void parse_opts(int argc, char ** argv, int first, GraphOpts & o)
{
    for (int i = first; i < argc; ++i) {
        if (!strcmp(argv[i], "--homog")) {
            o.homog = true;
        } else if (!strcmp(argv[i], "--mod")) {
            o.mod = true;
        } else if (!strcmp(argv[i], "--via-subgraph")) {
            o.via_subgraph = true;
        } else if (!strcmp(argv[i], "--take")) {
            if (++i >= argc) die("--take needs a file argument");
            o.takefile = argv[i];
        } else if (!strcmp(argv[i], "--points")) {
            if (++i >= argc) die("--points needs a file argument");
            o.pointsfile = argv[i];
        } else if (!strcmp(argv[i], "--nthreads")) {
            if (++i >= argc) die("--nthreads needs an argument");
            o.nthreads = (int)arg_unsigned(argv[i], "--nthreads");
        } else if (!strcmp(argv[i], "--primeid")) {
            if (++i >= argc) die("--primeid needs an argument");
            o.primeid = arg_unsigned(argv[i], "--primeid");
        } else if (!strcmp(argv[i], "--maxdeg")) {
            if (++i >= argc) die("--maxdeg needs an argument");
            o.maxdeg = arg_unsigned(argv[i], "--maxdeg");
        } else if (!strcmp(argv[i], "--expect-nout")) {
            if (++i >= argc) die("--expect-nout needs an argument");
            o.expect_nout = arg_unsigned(argv[i], "--expect-nout");
        // streaming/subgraph options
        } else if (!strcmp(argv[i], "--resume")) {
            o.resume = true;
        } else if (!strcmp(argv[i], "--chunk")) {
            if (++i >= argc) die("--chunk needs an argument");
            o.chunk = arg_unsigned(argv[i], "--chunk");
            if (o.chunk == 0) die("--chunk must be positive");
        } else if (!strcmp(argv[i], "--subgraph")) {
            o.subgraph = true;
        } else if (!strcmp(argv[i], "--dump-sysinfo")) {
            if (++i >= argc) die("--dump-sysinfo needs a file argument");
            o.dump_sysinfo = argv[i];
        } else if (!strcmp(argv[i], "--load-sysinfo")) {
            if (++i >= argc) die("--load-sysinfo needs a file argument");
            o.load_sysinfo = argv[i];
        } else {
            die("unknown option '%s'", argv[i]);
        }
    }
    if (o.primeid >= fflowml_bigprimes_size())
        die("--primeid out of BIG_UINT_PRIMES range");
}

// Build input(npars) -> JSONSparseSolver [-> only_homogeneous] -> learn
// [-> Take], leaving the graph's output node at the last node.  Prints the
// solver learn payload iff print_info.  Returns graphid; *sysnode_out gets
// the solver node id, *nparsout_out the final graph nparsout.
static unsigned build_system_graph(unsigned npars, const char * jsonfile,
                                   const GraphOpts & o, bool print_info,
                                   unsigned * nparsout_out)
{
    if (npars == 0)
        die("npars must be positive");

    unsigned gid = fflowml_new_graph(npars);
    int in0[1] = {0}; // the input node of a fresh graph has id 0 (fflowC.cc)

    unsigned snode = 0;
    if (fflowml_alg_json_sparse_system_st(gid, in0, jsonfile, &snode) != 0)
        die("cannot load JSON sparse system '%s'", jsonfile);

    if (o.homog && fflowml_alg_system_only_homogeneous_st(gid, snode) != 0)
        die("only_homogeneous failed on the system node");

    fflowml_graph_set_out_node(gid, snode);

    if (fflowml_alg_learn_st(gid) != 0)
        die("learn failed on system '%s'", jsonfile);

    unsigned nparsout = 0;
    if (fflowml_graph_nparsout_st(gid, &nparsout) != 0 || nparsout == 0)
        die("graph has no outputs after learn");

    if (print_info) {
        if (fflowml_alg_info_write(gid, (int)snode, stdout) != 0)
            die("cannot get learn payload for the system node");
    }

    if (o.takefile) {
        std::vector<unsigned> idx = read_take_file(o.takefile);
        std::vector<unsigned> pairs;
        pairs.reserve(2 * idx.size());
        for (unsigned k : idx) {
            if (k >= nparsout)
                die("take index out of range (system nparsout too small)");
            pairs.push_back(0); // input list 0 = the system node
            pairs.push_back(k);
        }
        int tin[1] = {(int)snode};
        unsigned tnode = 0;
        if (fflowml_alg_take_st(gid, tin, 1, pairs.data(),
                                (unsigned)idx.size(), &tnode) != 0)
            die("FFAlgTake construction failed");
        fflowml_graph_set_out_node(gid, tnode);
        unsigned n2 = 0;
        if (fflowml_graph_nparsout_st(gid, &n2) != 0 || n2 != idx.size())
            die("output-node switch to Take node failed");
        nparsout = n2;
    }

    // A sample-points file does NOT encode nparsout; when the flag-word
    // count coincidentally matches, a wrong output selection is invisible
    // to evalmany itself (only downstream byte-size gates catch it).
    // --expect-nout makes it a hard failure here.
    if (o.expect_nout && nparsout != o.expect_nout)
        die("graph nparsout does not match --expect-nout");

    *nparsout_out = nparsout;
    return gid;
}

// --- raw uint64 file helpers (flat little-endian uint64 words) -------------

static std::vector<unsigned long long> read_u64_file(const char * path)
{
    FILE * fp = fopen(path, "rb");
    if (!fp)
        die("cannot open binary file '%s'", path);
    struct stat st;
    if (stat(path, &st) != 0 || st.st_size % 8 != 0)
        die("file '%s' is not a uint64 array", path);
    std::vector<unsigned long long> v(st.st_size / 8);
    if (v.size() && fread(v.data(), 8, v.size(), fp) != v.size())
        die("short read on '%s'", path);
    fclose(fp);
    return v;
}

// ===========================================================================
// evalmany machinery
// ===========================================================================

static const unsigned long long FFSG_SIDECAR_MAGIC = 0x3150414D47534646ULL;
                                                     // "FFSGMAP1" (LE)

// timestamped progress line (rate-fittable from the log itself)
static void stream_log(const char * fmt, unsigned long long a,
                       unsigned long long b, double secs)
{
    char ts[32];
    time_t now = time(NULL);
    struct tm tmv;
    gmtime_r(&now, &tmv);
    strftime(ts, sizeof ts, "%Y-%m-%dT%H:%M:%SZ", &tmv);
    printf("[evalmany-stream %s] ", ts);
    printf(fmt, a, b, secs);
    printf("\n");
    fflush(stdout);
}

struct SubgraphResult {
    unsigned gid = 0;
    unsigned layout_nparsout = 0;              // full/stock output layout
    std::vector<unsigned long long> remap;     // layout slot -> restricted idx
};

// Union of the needed-output flag words over every points-file row.
static std::vector<unsigned long long>
flag_union(const std::vector<unsigned long long> & pts, unsigned npars,
           unsigned long long n, unsigned long long nsamples)
{
    const unsigned long long fs = n - npars;
    std::vector<unsigned long long> u(fs, 0);
    for (unsigned long long j = 0; j < nsamples; ++j) {
        const unsigned long long * row = pts.data() + 2 + j * (n + 1);
        for (unsigned long long w = 0; w < fs; ++w)
            u[w] |= row[npars + 1 + w];
    }
    return u;
}

static inline bool bit_set(const std::vector<unsigned long long> & flags,
                           unsigned long long k)
{
    return (flags[k / 64] >> (k % 64)) & 1ULL;
}

// Decode + remap construction shared by --subgraph and --load-sysinfo.
// Slot t of the stock output layout refers to solver output
// j = take ? take[t] : t; with block size bsF = nindeps_F + (homog?0:1),
// j = i*bsF + k encodes (needed dep #i, coefficient wrt needed indep #k, or
// the inhomogeneous term when k == nindeps_F).
static void build_remap(const std::vector<unsigned long long> & uflags,
                        const std::vector<unsigned> * take,
                        bool homog,
                        const std::vector<unsigned long long> & deps_F,
                        const std::vector<unsigned long long> & indeps_F,
                        const std::vector<unsigned long long> & deps_R,
                        const std::vector<unsigned long long> & indeps_R,
                        unsigned layout_nparsout,
                        bool require_cover, // load-sysinfo: die if not covered
                        std::vector<unsigned long long> & remap)
{
    const unsigned long long bsF = indeps_F.size() + (homog ? 0 : 1);
    const unsigned long long bsR = indeps_R.size() + (homog ? 0 : 1);

    // position maps var-id -> index (restricted lists are small)
    std::vector<std::pair<unsigned long long, unsigned long long> > pd, pi;
    pd.reserve(deps_R.size());
    pi.reserve(indeps_R.size());
    for (unsigned long long i = 0; i < deps_R.size(); ++i)
        pd.push_back(std::make_pair(deps_R[i], i));
    for (unsigned long long i = 0; i < indeps_R.size(); ++i)
        pi.push_back(std::make_pair(indeps_R[i], i));
    std::sort(pd.begin(), pd.end());
    std::sort(pi.begin(), pi.end());
    auto find_pos = [](const std::vector<std::pair<unsigned long long,
                                                   unsigned long long> > & v,
                       unsigned long long key, unsigned long long * out) {
        auto it = std::lower_bound(v.begin(), v.end(),
                                   std::make_pair(key, 0ULL));
        if (it == v.end() || it->first != key)
            return false;
        *out = it->second;
        return true;
    };

    remap.assign(layout_nparsout, ~0ULL);
    for (unsigned long long t = 0; t < layout_nparsout; ++t) {
        if (!bit_set(uflags, t))
            continue;
        unsigned long long j = take ? (unsigned long long)(*take)[t] : t;
        unsigned long long i = j / bsF, k = j % bsF;
        unsigned long long i2 = 0, k2 = 0;
        if (!find_pos(pd, deps_F[i], &i2)) {
            if (require_cover)
                die("sysinfo does not cover flagged output %s (dep var lost)"
                    " — regenerate with --subgraph --dump-sysinfo",
                    std::to_string(t).c_str());
            die("subgraph restriction lost needed dep var for output %s"
                " (fflow reset_needed obstruction)",
                std::to_string(t).c_str());
        }
        if (k < indeps_F.size()) {
            if (!find_pos(pi, indeps_F[k], &k2)) {
                if (require_cover)
                    die("sysinfo does not cover flagged output %s (indep var"
                        " lost) — regenerate with --subgraph --dump-sysinfo",
                        std::to_string(t).c_str());
                die("subgraph restriction lost needed indep var for output %s"
                    " (fflow reset_needed obstruction)",
                    std::to_string(t).c_str());
            }
        } else {
            k2 = indeps_R.size(); // inhomogeneous term (non-homog only)
        }
        remap[t] = i2 * bsR + k2;
    }
}

// read solver stats + needed-var lists (post-learn)
static void solver_lists(unsigned gid, unsigned snode,
                         unsigned long long * neqs,
                         unsigned long long * nindepeqs,
                         std::vector<unsigned long long> & deps,
                         std::vector<unsigned long long> & indeps)
{
    unsigned long long nv = 0, nd = 0, ni = 0;
    int sparse = 0;
    if (fflowml_solver_stats_st(gid, snode, neqs, &nv, nindepeqs,
                                &nd, &ni, &sparse) != 0)
        die("solver stats accessor failed");
    if (sparse)
        die("sparse-output solvers are not supported by --subgraph");
    deps.resize(nd);
    indeps.resize(ni);
    if (fflowml_solver_needed_vars_st(gid, snode,
                                      deps.empty() ? NULL : deps.data(),
                                      indeps.empty() ? NULL : indeps.data())
        != 0)
        die("solver needed-vars accessor failed");
}

// SUBGRAPH BUILD (--subgraph): full build + learn, then restrict to the
// transitive support of the union of flagged outputs (via --take if given).
static SubgraphResult
build_subgraph(unsigned npars, const char * jsonfile, const GraphOpts & o,
               const std::vector<unsigned long long> & pts,
               unsigned long long n, unsigned long long nsamples)
{
    SubgraphResult R;
    if (npars == 0)
        die("npars must be positive");

    unsigned gid = fflowml_new_graph(npars);
    int in0[1] = {0};
    unsigned snode = 0;
    if (fflowml_alg_json_sparse_system_st(gid, in0, jsonfile, &snode) != 0)
        die("cannot load JSON sparse system '%s'", jsonfile);
    if (o.homog && fflowml_alg_system_only_homogeneous_st(gid, snode) != 0)
        die("only_homogeneous failed on the system node");
    fflowml_graph_set_out_node(gid, snode);
    if (fflowml_alg_learn_st(gid) != 0)
        die("learn failed on system '%s'", jsonfile);

    unsigned nparsout_solver = 0;
    if (fflowml_graph_nparsout_st(gid, &nparsout_solver) != 0 ||
        nparsout_solver == 0)
        die("graph has no outputs after learn");

    unsigned long long neqs = 0, nindepeqs_full = 0;
    std::vector<unsigned long long> deps_F, indeps_F;
    solver_lists(gid, snode, &neqs, &nindepeqs_full, deps_F, indeps_F);
    const unsigned long long bsF = indeps_F.size() + (o.homog ? 0 : 1);
    if ((unsigned long long)nparsout_solver != deps_F.size() * bsF)
        die("solver output layout inconsistent with needed-var lists");

    std::vector<unsigned> take;
    if (o.takefile) {
        take = read_take_file(o.takefile);
        for (unsigned k : take)
            if (k >= nparsout_solver)
                die("take index out of range (system nparsout too small)");
    }
    const unsigned layout = o.takefile ? (unsigned)take.size()
                                       : nparsout_solver;
    if (o.expect_nout && layout != o.expect_nout)
        die("graph nparsout does not match --expect-nout");
    if (n != npars + (unsigned long long)((layout + 63) / 64))
        die("points file header does not match graph (nparsin+flags mismatch)");

    // restriction set: union of flagged outputs, decoded to variable ids
    std::vector<unsigned long long> uflags = flag_union(pts, npars, n,
                                                        nsamples);
    std::vector<unsigned> needed_new;
    {
        std::vector<unsigned long long> vars;
        bool any = false;
        for (unsigned long long t = 0; t < layout; ++t) {
            if (!bit_set(uflags, t))
                continue;
            any = true;
            unsigned long long j = o.takefile ? (unsigned long long)take[t]
                                              : t;
            unsigned long long i = j / bsF, k = j % bsF;
            vars.push_back(deps_F[i]);
            if (k < indeps_F.size())
                vars.push_back(indeps_F[k]);
        }
        if (!any)
            die("points file flags no needed outputs — nothing to restrict to");
        std::sort(vars.begin(), vars.end());
        vars.erase(std::unique(vars.begin(), vars.end()), vars.end());
        needed_new.reserve(vars.size());
        for (unsigned long long v : vars)
            needed_new.push_back((unsigned)v);
    }

    // restrict -> re-learn (refills eqdeps) -> sweep -> free
    if (fflowml_solver_reset_needed_st(gid, snode, needed_new.data(),
                                       (unsigned)needed_new.size()) != 0)
        die("reset_needed failed (fflow refuses the restricted needed set)"
            " — subgraph obstruction on '%s'", jsonfile);
    if (fflowml_alg_learn_st(gid) != 0)
        die("re-learn after reset_needed failed on '%s'", jsonfile);
    unsigned long long nindepeqs_swept = 0;
    if (fflowml_solver_mark_and_sweep_st(gid, snode, &nindepeqs_swept) != 0)
        die("mark_and_sweep_eqs failed (elimination dependency record"
            " unavailable) — subgraph obstruction on '%s'", jsonfile);
    if (fflowml_solver_delete_unneeded_st(gid, snode) != 0)
        die("delete_unneeded_eqs failed on '%s'", jsonfile);

    unsigned long long neqs2 = 0, nindepeqs_R = 0;
    std::vector<unsigned long long> deps_R, indeps_R;
    solver_lists(gid, snode, &neqs2, &nindepeqs_R, deps_R, indeps_R);

    unsigned nparsout_R = 0;
    if (fflowml_graph_nparsout_st(gid, &nparsout_R) != 0 || nparsout_R == 0)
        die("restricted graph has no outputs");
    const unsigned long long bsR = indeps_R.size() + (o.homog ? 0 : 1);
    if ((unsigned long long)nparsout_R != deps_R.size() * bsR)
        die("restricted output layout inconsistent with needed-var lists");

    printf("subgraph: eqs %llu, indep eqs %llu -> %llu, deps %llu -> %llu, "
           "indeps %llu -> %llu, nparsout %u -> %u\n",
           neqs, nindepeqs_full, nindepeqs_swept,
           (unsigned long long)deps_F.size(),
           (unsigned long long)deps_R.size(),
           (unsigned long long)indeps_F.size(),
           (unsigned long long)indeps_R.size(),
           nparsout_solver, nparsout_R);
    fflush(stdout);

    if (o.dump_sysinfo) {
        if (fflowml_solver_dump_info_st(gid, snode, o.dump_sysinfo) != 0)
            die("dump_info failed for '%s'", o.dump_sysinfo);
        std::string side = std::string(o.dump_sysinfo) + ".fullmap";
        FILE * fp = fopen(side.c_str(), "wb");
        if (!fp)
            die("cannot open sidecar '%s'", side.c_str());
        std::vector<unsigned long long> sc;
        sc.push_back(FFSG_SIDECAR_MAGIC);
        sc.push_back(o.homog ? 1 : 0);
        sc.push_back(deps_F.size());
        sc.push_back(indeps_F.size());
        sc.insert(sc.end(), deps_F.begin(), deps_F.end());
        sc.insert(sc.end(), indeps_F.begin(), indeps_F.end());
        if (fwrite(sc.data(), 8, sc.size(), fp) != sc.size())
            die("short write on sidecar '%s'", side.c_str());
        if (fclose(fp) != 0)
            die("close failed on sidecar '%s'", side.c_str());
        printf("subgraph: sysinfo dumped to %s (+.fullmap)\n", o.dump_sysinfo);
        fflush(stdout);
    }

    build_remap(uflags, o.takefile ? &take : NULL, o.homog,
                deps_F, indeps_F, deps_R, indeps_R, layout,
                /*require_cover=*/false, R.remap);
    R.gid = gid;
    R.layout_nparsout = layout;
    return R;
}

// SUBGRAPH LOAD (--load-sysinfo): build directly on the recorded transitive
// support; the JSON parse skips every equation outside it.
static SubgraphResult
load_subgraph(unsigned npars, const char * jsonfile, const GraphOpts & o,
              const std::vector<unsigned long long> & pts,
              unsigned long long n, unsigned long long nsamples)
{
    SubgraphResult R;
    if (npars == 0)
        die("npars must be positive");

    std::string side = std::string(o.load_sysinfo) + ".fullmap";
    std::vector<unsigned long long> sc = read_u64_file(side.c_str());
    if (sc.size() < 4 || sc[0] != FFSG_SIDECAR_MAGIC)
        die("sidecar '%s' is not a FFSGMAP1 file", side.c_str());
    const bool homog_saved = (sc[1] != 0);
    if (homog_saved != o.homog)
        die("sysinfo '%s' was dumped with a different --homog setting",
            o.load_sysinfo);
    const unsigned long long ndF = sc[2], niF = sc[3];
    if (sc.size() != 4 + ndF + niF)
        die("sidecar '%s' truncated", side.c_str());
    std::vector<unsigned long long> deps_F(sc.begin() + 4,
                                           sc.begin() + 4 + ndF);
    std::vector<unsigned long long> indeps_F(sc.begin() + 4 + ndF, sc.end());
    const unsigned long long bsF = niF + (o.homog ? 0 : 1);
    const unsigned long long nparsout_solver = ndF * bsF;

    std::vector<unsigned> take;
    if (o.takefile) {
        take = read_take_file(o.takefile);
        for (unsigned k : take)
            if ((unsigned long long)k >= nparsout_solver)
                die("take index out of range (system nparsout too small)");
    }
    const unsigned layout = o.takefile ? (unsigned)take.size()
                                       : (unsigned)nparsout_solver;
    if (o.expect_nout && layout != o.expect_nout)
        die("graph nparsout does not match --expect-nout");
    if (n != npars + (unsigned long long)((layout + 63) / 64))
        die("points file header does not match graph (nparsin+flags mismatch)");

    unsigned gid = fflowml_new_graph(npars);
    int in0[1] = {0};
    unsigned snode = 0;
    if (fflowml_alg_json_sparse_system_with_info_st(gid, in0, jsonfile,
                                                    o.load_sysinfo,
                                                    o.homog ? 1 : 0,
                                                    &snode) != 0)
        die("cannot load JSON sparse system '%s' with sysinfo", jsonfile);
    fflowml_graph_set_out_node(gid, snode);
    if (fflowml_alg_learn_st(gid) != 0)
        die("learn failed on sysinfo-restricted system '%s'", jsonfile);

    unsigned long long neqs = 0, nindepeqs_R = 0;
    std::vector<unsigned long long> deps_R, indeps_R;
    solver_lists(gid, snode, &neqs, &nindepeqs_R, deps_R, indeps_R);

    unsigned nparsout_R = 0;
    if (fflowml_graph_nparsout_st(gid, &nparsout_R) != 0 || nparsout_R == 0)
        die("restricted graph has no outputs");
    const unsigned long long bsR = indeps_R.size() + (o.homog ? 0 : 1);
    if ((unsigned long long)nparsout_R != deps_R.size() * bsR)
        die("restricted output layout inconsistent with needed-var lists");

    printf("subgraph(load): indep eqs kept %llu, deps %llu/%llu, "
           "indeps %llu/%llu, nparsout %u (full layout %u)\n",
           nindepeqs_R,
           (unsigned long long)deps_R.size(), ndF,
           (unsigned long long)indeps_R.size(), niF,
           nparsout_R, layout);
    fflush(stdout);

    std::vector<unsigned long long> uflags = flag_union(pts, npars, n,
                                                        nsamples);
    build_remap(uflags, o.takefile ? &take : NULL, o.homog,
                deps_F, indeps_F, deps_R, indeps_R, layout,
                /*require_cover=*/true, R.remap);
    R.gid = gid;
    R.layout_nparsout = layout;
    return R;
}

// Validate a partial output file for --resume.  Returns the number of
// complete banked rows m (0 = start fresh); dies on any inconsistency
// rather than silently clobbering a mismatched file.
static unsigned long long
resume_scan(const char * outfile, unsigned npars, unsigned nparsout,
            unsigned flags_size, unsigned long long nsamples,
            unsigned rowlen,
            const std::vector<unsigned long long> & pts,
            unsigned long long n)
{
    struct stat st;
    if (stat(outfile, &st) != 0)
        return 0;                       // no file: fresh start
    if (st.st_size < 32)
        return 0;                       // no complete header: fresh start

    FILE * fp = fopen(outfile, "rb");
    if (!fp)
        die("cannot open partial output '%s'", outfile);
    unsigned long long hdr[4];
    if (fread(hdr, 8, 4, fp) != 4)
        die("cannot read header of partial output '%s'", outfile);
    if (hdr[0] != npars || hdr[1] != (unsigned long long)nparsout + flags_size
        || hdr[2] != nsamples || hdr[3] != 0)
        die("partial output '%s' header does not match this invocation",
            outfile);

    const unsigned long long per = 8ULL * (rowlen + nparsout);
    unsigned long long m = ((unsigned long long)st.st_size - 32) / per;
    if (m > nsamples)
        die("partial output '%s' has more rows than the points file",
            outfile);
    if (m > 0) {
        // cross-check: last complete row's points prefix vs points row m-1
        std::vector<unsigned long long> prefix(rowlen);
        if (fseek(fp, (long)(32 + (m - 1) * per), SEEK_SET) != 0 ||
            fread(prefix.data(), 8, rowlen, fp) != rowlen)
            die("cannot read last banked row of '%s'", outfile);
        const unsigned long long * row = pts.data() + 2 + (m - 1) * (n + 1);
        for (unsigned k = 0; k < rowlen; ++k)
            if (prefix[k] != row[k])
                die("partial output '%s' does not match the points file"
                    " (row prefix mismatch)", outfile);
    }
    fclose(fp);
    return m;
}

// evalmany: streaming write + resume + subgraph build modes.
// Success-path output bytes are identical to stock fflowcli evalmany.
static int cmd_evalmany(int argc, char ** argv)
{
    if (argc < 6)
        die("usage: fflowcli_stream evalmany <npars> <system.json> "
            "<points.fflow> <out_eval.fflow> [--homog] [--take file] "
            "[--nthreads N] [--expect-nout N] [--resume] [--chunk N] "
            "[--subgraph] [--dump-sysinfo F] [--load-sysinfo F]");
    unsigned npars = arg_unsigned(argv[2], "npars");
    const char * ptsfile = argv[4];
    const char * outfile = argv[5];
    GraphOpts o;
    parse_opts(argc, argv, 6, o);
    if (o.subgraph && o.load_sysinfo)
        die("--subgraph and --load-sysinfo are mutually exclusive");
    if (o.dump_sysinfo && !o.subgraph)
        die("--dump-sysinfo requires --subgraph");

    // read the points file raw: [n, nsamples] + nsamples rows of n+1 words
    std::vector<unsigned long long> pts = read_u64_file(ptsfile);
    if (pts.size() < 2)
        die("points file '%s' too short", ptsfile);
    unsigned long long n = pts[0], nsamples = pts[1];
    if (n <= npars)
        die("points file '%s' header does not match graph "
            "(nparsin+flags mismatch)", ptsfile);
    if (pts.size() != 2 + nsamples * (n + 1))
        die("points file '%s' truncated", ptsfile);
    if (nsamples == 0)
        die("points file '%s' has no samples", ptsfile);

    // build the graph (three modes)
    unsigned nparsout = 0;   // stock output-layout width
    unsigned gid = 0;
    std::vector<unsigned long long> remap; // empty = identity
    if (o.subgraph) {
        SubgraphResult R = build_subgraph(npars, argv[3], o, pts, n,
                                          nsamples);
        gid = R.gid;
        nparsout = R.layout_nparsout;
        remap.swap(R.remap);
    } else if (o.load_sysinfo) {
        SubgraphResult R = load_subgraph(npars, argv[3], o, pts, n,
                                         nsamples);
        gid = R.gid;
        nparsout = R.layout_nparsout;
        remap.swap(R.remap);
    } else {
        gid = build_system_graph(npars, argv[3], o, false, &nparsout);
    }

    const unsigned flags_size = (nparsout + 63) / 64;
    const unsigned rowlen = npars + 1 + flags_size; // x.., prime, flag words
    if (n != npars + flags_size)
        die("points file '%s' header does not match graph "
            "(nparsin+flags mismatch)", ptsfile);

    // width of one evaluation result (restricted in subgraph modes)
    unsigned eval_nparsout = 0;
    if (fflowml_graph_nparsout_st(gid, &eval_nparsout) != 0 ||
        eval_nparsout == 0)
        die("graph has no outputs");
    if (remap.empty() && eval_nparsout != nparsout)
        die("graph nparsout changed unexpectedly");

    // map row primes (VALUES in the file) to BIG_UINT_PRIMES ids
    unsigned nprimes = fflowml_bigprimes_size();
    std::vector<unsigned long long> primes(nprimes);
    for (unsigned i = 0; i < nprimes; ++i)
        if (fflowml_prime_no_st((int)i, &primes[i]) != 0)
            die("prime accessor failed");
    std::vector<unsigned long long> rowprime_id(nsamples);
    for (unsigned long long j = 0; j < nsamples; ++j) {
        const unsigned long long * row = pts.data() + 2 + j * (n + 1);
        unsigned long long pval = row[npars];
        unsigned pid = nprimes;
        for (unsigned i = 0; i < nprimes; ++i)
            if (primes[i] == pval) { pid = i; break; }
        if (pid == nprimes)
            die("points file '%s' row prime is not a BIG_UINT_PRIMES entry",
                ptsfile);
        rowprime_id[j] = pid;
    }

    // resume state
    unsigned long long m0 = 0;
    if (o.resume)
        m0 = resume_scan(outfile, npars, nparsout, flags_size, nsamples,
                         rowlen, pts, n);

    const unsigned long long per_row = rowlen + (unsigned long long)nparsout;
    FILE * fp = NULL;
    if (m0 == 0) {
        fp = fopen(outfile, "wb");
        if (!fp)
            die("cannot open output '%s'", outfile);
        unsigned long long hdr[4] = {npars,
                                     (unsigned long long)nparsout + flags_size,
                                     nsamples, 0};
        if (fwrite(hdr, 8, 4, fp) != 4)
            die("short write on '%s'", outfile);
    } else {
        fp = fopen(outfile, "r+b");
        if (!fp)
            die("cannot reopen partial output '%s'", outfile);
        if (ftruncate(fileno(fp), (off_t)(32 + m0 * 8ULL * per_row)) != 0)
            die("cannot truncate partial output '%s'", outfile);
        if (fseek(fp, 0, SEEK_END) != 0)
            die("cannot seek partial output '%s'", outfile);
        stream_log("resuming at row %llu of %llu (%.0fs)", m0, nsamples, 0.0);
    }

    // chunked evaluate + stream rows
    unsigned chunk = o.chunk;
    if (chunk == 0)
        chunk = (o.nthreads > 0) ? (unsigned)(2 * o.nthreads) : 8u;

    const time_t t_start = time(NULL);
    std::vector<unsigned long long> xin, xout, rowbuf(per_row);
    std::vector<int> ok;
    for (unsigned long long c0 = m0; c0 < nsamples; ) {
        const unsigned nc = (unsigned)std::min<unsigned long long>(
            chunk, nsamples - c0);
        xin.assign((size_t)nc * (npars + 1), 0);
        for (unsigned jj = 0; jj < nc; ++jj) {
            const unsigned long long * row =
                pts.data() + 2 + (c0 + jj) * (n + 1);
            for (unsigned k = 0; k < npars; ++k)
                xin[(size_t)jj * (npars + 1) + k] = row[k];
            xin[(size_t)jj * (npars + 1) + npars] = rowprime_id[c0 + jj];
        }
        xout.assign((size_t)nc * eval_nparsout, 0);
        ok.assign(nc, 0);
        if (fflowml_graph_evaluate_list_st(gid, xin.data(), nc, npars + 1,
                                           o.nthreads, 0,
                                           xout.data(), ok.data()) != 0)
            die("evaluate_list failed");

        for (unsigned jj = 0; jj < nc; ++jj) {
            const unsigned long long j = c0 + jj;
            if (!ok[jj]) {
                fflush(fp); // keep the banked prefix resume-safe
                die("evaluation FAILED at sample %s",
                    std::to_string(j).c_str());
            }
            const unsigned long long * row = pts.data() + 2 + j * (n + 1);
            for (unsigned k = 0; k < rowlen; ++k)
                rowbuf[k] = row[k];
            size_t pos = rowlen;
            const unsigned long long * xr =
                xout.data() + (size_t)jj * eval_nparsout;
            for (unsigned k = 0; k < nparsout; ++k) {
                unsigned long long word = row[npars + 1 + k / 64];
                if ((word >> (k % 64)) & 1ULL) { // needed bit, LSB first
                    unsigned long long src = remap.empty() ? k : remap[k];
                    if (src == ~0ULL)
                        die("internal: flagged output %s missing from the"
                            " restriction map", std::to_string(k).c_str());
                    rowbuf[pos++] = xr[src];
                }
            }
            while (pos < per_row)
                rowbuf[pos++] = 0;
            if (fwrite(rowbuf.data(), 8, per_row, fp) != per_row)
                die("short write on '%s'", outfile);
        }
        if (fflush(fp) != 0)
            die("flush failed on '%s'", outfile);
        c0 += nc;
        stream_log("%llu/%llu rows banked (+%.1fs)", c0, nsamples,
                   difftime(time(NULL), t_start));
    }
    if (fclose(fp) != 0)
        die("close failed on '%s'", outfile);

    // gate on bytes (stock gate)
    struct stat st;
    long long expected = 8LL * (4 + (long long)nsamples * (rowlen + nparsout));
    if (stat(outfile, &st) != 0 || st.st_size != expected)
        die("evaluation file '%s' has wrong size", outfile);

    printf("evalmany: evaluated %llu samples, %u outputs -> %s (%lld bytes)\n",
           (unsigned long long)nsamples, nparsout, outfile, expected);
    return 0;
}

// ===========================================================================
// stock subcommands (unchanged below)
// ===========================================================================

static int cmd_primes(int argc, char ** argv)
{
    unsigned nprimes = fflowml_bigprimes_size();
    printf("nprimes %u\n", nprimes);
    if (argc <= 2) {
        for (unsigned i = 0; i < nprimes; ++i) {
            unsigned long long p = 0;
            if (fflowml_prime_no_st((int)i, &p) != 0)
                die("prime accessor failed at id %s", std::to_string(i).c_str());
            printf("prime %u %llu\n", i, p);
        }
    } else {
        for (int i = 2; i < argc; ++i) {
            unsigned id = arg_unsigned(argv[i], "prime id");
            unsigned long long p = 0;
            if (fflowml_prime_no_st((int)id, &p) != 0)
                die("prime id %s out of range", argv[i]);
            printf("prime %u %llu\n", id, p);
        }
    }
    return 0;
}

static int cmd_learn(int argc, char ** argv)
{
    if (argc < 4)
        die("usage: fflowcli learn <npars> <system.json> [--homog] [--take file]");
    unsigned npars = arg_unsigned(argv[2], "npars");
    GraphOpts o;
    parse_opts(argc, argv, 4, o);
    unsigned nparsout = 0;
    build_system_graph(npars, argv[3], o, /*print_info=*/true, &nparsout);
    printf("nparsout %u\n", nparsout);
    return 0;
}

static int cmd_degrees(int argc, char ** argv)
{
    if (argc < 5)
        die("usage: fflowcli degrees <npars> <system.json> <out.fflow> "
            "[--homog] [--take file] [--nthreads N] [--primeid P] [--maxdeg D]");
    unsigned npars = arg_unsigned(argv[2], "npars");
    const char * outfile = argv[4];
    GraphOpts o;
    parse_opts(argc, argv, 5, o);

    unsigned nparsout = 0;
    unsigned gid = build_system_graph(npars, argv[3], o, false, &nparsout);

    unsigned opt_data[7] = {0, 0, 0, o.primeid, 1, o.maxdeg, 0};
    if (fflowml_alg_all_degrees_st(gid, o.nthreads, opt_data) != 0)
        die("all_degrees failed");
    if (fflowml_dump_degrees_st(gid, outfile) != 0)
        die("dump_degrees failed for '%s'", outfile);

    // gate on bytes, not rc: [nparsin, nparsout] + nparsout*(2+4*nparsin)
    struct stat st;
    long long expected = 8LL * (2 + (long long)nparsout * (2 + 4 * npars));
    if (stat(outfile, &st) != 0 || st.st_size != expected)
        die("degrees file '%s' has wrong size", outfile);

    printf("degrees: wrote %u outputs (%lld bytes) to %s\n",
           nparsout, expected, outfile);
    return 0;
}

static int cmd_points(int argc, char ** argv)
{
    if (argc < 8)
        die("usage: fflowcli points <nparsin> <nparsout> <primeid> <maxdeg> "
            "<degrees.fflow> <out.fflow>");
    unsigned nparsin  = arg_unsigned(argv[2], "nparsin");
    unsigned nparsout = arg_unsigned(argv[3], "nparsout");
    unsigned primeid  = arg_unsigned(argv[4], "primeid");
    unsigned maxdeg   = arg_unsigned(argv[5], "maxdeg");
    const char * degfile = argv[6];
    const char * outfile = argv[7];

    if (nparsin == 0 || nparsout == 0)
        die("nparsin and nparsout must be positive");
    if (primeid >= fflowml_bigprimes_size())
        die("primeid out of BIG_UINT_PRIMES range");

    unsigned gid = fflowml_graph_dummy(nparsin, nparsout);
    if (fflowml_load_degrees_st(gid, degfile) != 0)
        die("cannot load degrees file '%s'", degfile);

    unsigned opt_data[7] = {0, 0, 0, primeid, 1, maxdeg, 0};
    if (fflowml_dump_sample_points_st(gid, outfile, opt_data) != 0)
        die("dump_sample_points failed for '%s'", outfile);

    long long nn = fflowml_samples_file_size_st(outfile);
    if (nn < 0)
        die("written points file '%s' is unreadable", outfile);
    printf("points: wrote %lld samples to %s\n", nn, outfile);
    return 0;
}

static int cmd_count(int argc, char ** argv)
{
    if (argc < 4)
        die("usage: fflowcli count <npars> <system.json> [--points file] "
            "[--homog] [--take file] [--nthreads N] [--primeid P] [--maxdeg D]");
    unsigned npars = arg_unsigned(argv[2], "npars");
    GraphOpts o;
    parse_opts(argc, argv, 4, o);

    unsigned nparsout = 0;
    unsigned gid = build_system_graph(npars, argv[3], o, false, &nparsout);

    unsigned opt_data[7] = {0, 0, 0, o.primeid, 1, o.maxdeg, 0};
    std::vector<unsigned> count(nparsout, 0);
    long long total = fflowml_alg_count_sample_points_st(
        gid, o.nthreads, opt_data, o.pointsfile, count.data());
    if (total < 0)
        die("count_sample_points failed");

    printf("total %lld\n", total);
    printf("counts %u", nparsout);
    for (unsigned j = 0; j < nparsout; ++j)
        printf(" %u", count[j]);
    printf("\n");
    return 0;
}

static int cmd_evalone(int argc, char ** argv)
{
    if (argc < 5)
        die("usage: fflowcli evalone <npars> <system.json> <primeid> "
            "<x1> ... <xn> [--homog] [--take file] [--via-subgraph]");
    unsigned npars = arg_unsigned(argv[2], "npars");
    unsigned primeid = arg_unsigned(argv[4], "primeid");
    if (primeid >= fflowml_bigprimes_size())
        die("primeid out of BIG_UINT_PRIMES range");
    if ((unsigned)argc < 5 + npars)
        die("need %s point coordinates", std::to_string(npars).c_str());
    std::vector<unsigned long long> x(npars);
    for (unsigned k = 0; k < npars; ++k)
        x[k] = arg_u64(argv[5 + k], "coordinate");
    GraphOpts o;
    parse_opts(argc, argv, 5 + npars, o);

    unsigned nparsout = 0;
    unsigned gid = build_system_graph(npars, argv[3], o, false, &nparsout);

    unsigned eval_gid = gid;
    if (o.via_subgraph) {
        // outer graph: input -> SimpleSubgraph(inner graph) -> out
        unsigned og = fflowml_new_graph(npars);
        int in0[1] = {0};
        unsigned sgnode = 0;
        if (fflowml_alg_simple_subgraph_st(og, in0, 1, gid, &sgnode) != 0)
            die("SimpleSubgraph construction failed");
        fflowml_graph_set_out_node(og, sgnode);
        if (fflowml_alg_learn_st(og) != 0)
            die("learn failed on the subgraph wrapper");
        eval_gid = og;
    }

    std::vector<unsigned long long> out(nparsout, 0);
    unsigned nout = 0;
    if (fflowml_graph_evaluate_st(eval_gid, x.data(), npars, (int)primeid,
                                  out.data(), &nout) != 0)
        die("evaluation failed");
    if (nout != nparsout)
        die("evaluation returned wrong output count");

    printf("nparsout %u\n", nout);
    for (unsigned j = 0; j < nout; ++j)
        printf("out %u %llu\n", j, out[j]);
    return 0;
}

static int cmd_recuni(int argc, char ** argv)
{
    if (argc < 4)
        die("usage: fflowcli recuni <system.json> <out_prefix> "
            "[--homog] [--mod] [--primeid P] [--maxdeg D]");
    const char * jsonfile = argv[2];
    const char * prefix = argv[3];
    GraphOpts o;
    parse_opts(argc, argv, 4, o);

    unsigned nparsout = 0;
    unsigned gid = build_system_graph(1, jsonfile, o, false, &nparsout);

    unsigned opt_data[7] = {0, 0, 0, o.primeid, 1, o.maxdeg, 0};
    int ret = o.mod
        ? fflowml_alg_univariate_reconstruct_mod_st(gid, opt_data, prefix)
        : fflowml_alg_univariate_reconstruct_st(gid, opt_data, prefix);
    if (ret != 0)
        die("univariate reconstruction failed for '%s'", jsonfile);

    // gate on artifacts: all three files exist and are non-empty
    const char * suffix[3] = {"_coeff", "_mono", "_part"};
    for (int i = 0; i < 3; ++i) {
        std::string f = std::string(prefix) + suffix[i];
        struct stat st;
        if (stat(f.c_str(), &st) != 0 || st.st_size == 0)
            die("reconstruction output '%s' missing or empty", f.c_str());
    }

    printf("recuni: reconstructed %u functions -> %s_{coeff,mono,part}%s\n",
           nparsout, prefix, o.mod ? " (mod prime)" : "");
    return 0;
}

// ---------------------------------------------------------------------------

int main(int argc, char ** argv)
{
    if (argc < 2)
        die("usage: fflowcli_stream "
            "{primes|learn|degrees|points|count|evalmany|evalone|recuni} ..."
            " (sibling of fflowcli: streaming/resumable evalmany + subgraph"
            " build modes)");

    const char * cmd = argv[1];
    if (!strcmp(cmd, "primes"))   return cmd_primes(argc, argv);
    if (!strcmp(cmd, "learn"))    return cmd_learn(argc, argv);
    if (!strcmp(cmd, "degrees"))  return cmd_degrees(argc, argv);
    if (!strcmp(cmd, "points"))   return cmd_points(argc, argv);
    if (!strcmp(cmd, "count"))    return cmd_count(argc, argv);
    if (!strcmp(cmd, "evalmany")) return cmd_evalmany(argc, argv);
    if (!strcmp(cmd, "evalone"))  return cmd_evalone(argc, argv);
    if (!strcmp(cmd, "recuni"))   return cmd_recuni(argc, argv);

    die("unknown subcommand '%s'", cmd);
    return 1;
}
