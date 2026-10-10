// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz; code written by
// Claude (Anthropic) under his supervision. Uses the FiniteFlow-derived wrappers in
// fflowC.cc (FiniteFlow is Copyright (c) 2019 Tiziano Peraro, MIT License; see ../../THIRD_PARTY.md).
//
// fflowcli: Wolfram-free command-line driver for libfflow via Blade's
// fflowC.cc + the extension wrappers.
//
// Replaces the remaining FiniteFlow-via-Mathematica calls used by the Blade
// pipeline:
//   FFAlgJSONSparseSolver + FFSolverOnlyHomogeneous + FFSparseSolverLearn
//   (+ learn payload DepVars/IndepVars), FFAlgTake, FFAlgSimpleSubgraph,
//   FFAllDegrees/FFDumpDegrees, FFDumpSamplePoints, FFGraphEvaluateMany,
//   FFSampleCount-style point counting, FFPrimeNo, FFUnivariateReconstruct.
//
// Subcommands (all failures print a machine-parseable "FFLOWCLI-ERROR:" line
// and exit NONZERO; success never prints that token):
//
//   primes [id ...]
//       Print "nprimes <N>" and "prime <id> <value>" lines for the requested
//       ids (default: all).
//   learn <npars> <system.json> [--homog] [--take file]
//       Build input->JSONSparseSolver[->only_homogeneous][->Take], learn, and
//       print the learn payload (depvars/indepvars/... lines) + "nparsout <n>".
//   degrees <npars> <system.json> <out_degrees.fflow>
//           [--homog] [--take file] [--nthreads N] [--primeid P] [--maxdeg D]
//       Learn + parallel_all_degrees + dump_degrees.
//   points <nparsin> <nparsout> <primeid> <maxdeg> <degrees.fflow> <out.fflow>
//       Dummy graph + load_degrees + dump_sample_points (same opt 7-tuple as
//       recmod; equivalent to the dumppoints binary).
//   count <npars> <system.json> [--points file]
//           [--homog] [--take file] [--nthreads N] [--primeid P] [--maxdeg D]
//       count_sample_points; prints "total <n>" and "counts <nout> c0 ...".
//   evalmany <npars> <system.json> <points.fflow> <out_eval.fflow>
//           [--homog] [--take file] [--nthreads N] [--expect-nout N]
//       Parallel evaluate-many at the (fflow-internal, structured) sample
//       points of points.fflow; writes evaluations in the layout of
//       ssolve/iofflow.cpp system_dump_evaluations (header
//       [nparsin, nparsout+flags, nrows, 0]; rows in points-file order:
//       points row ++ needed outputs compacted ++ zero padding).
//   evalone <npars> <system.json> <primeid> <x1> ... <xn>
//           [--homog] [--take file] [--via-subgraph]
//       Single-point evaluation, printing "out <j> <value>" lines.
//       --via-subgraph routes the evaluation through an outer graph
//       containing a SimpleSubgraph node (transparency check).
//   recuni <system.json> <out_prefix> [--homog] [--mod] [--primeid P] [--maxdeg D]
//       Univariate (npars=1) functional reconstruction; writes
//       <out_prefix>_{coeff,mono,part} in recmod's file convention
//       (exact rationals, or residues mod BIG_UINT_PRIMES[P] with --mod).
//
// Points/degrees/evaluations binary formats are the fflow uint64 formats:
// flat little-endian u64 streams (points = nvars u64 per sample; degrees /
// evaluations as written by libfflow's dump routines; see PATCHES.md).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
#include <sys/stat.h>
#include <fflowC.hh>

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

// --- raw uint64 file helpers (format described above) ----------------------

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

// ---------------------------------------------------------------------------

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

    long long n = fflowml_samples_file_size_st(outfile);
    if (n < 0)
        die("written points file '%s' is unreadable", outfile);
    printf("points: wrote %lld samples to %s\n", n, outfile);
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

static int cmd_evalmany(int argc, char ** argv)
{
    if (argc < 6)
        die("usage: fflowcli evalmany <npars> <system.json> <points.fflow> "
            "<out_eval.fflow> [--homog] [--take file] [--nthreads N]");
    unsigned npars = arg_unsigned(argv[2], "npars");
    const char * ptsfile = argv[4];
    const char * outfile = argv[5];
    GraphOpts o;
    parse_opts(argc, argv, 6, o);

    unsigned nparsout = 0;
    unsigned gid = build_system_graph(npars, argv[3], o, false, &nparsout);

    const unsigned flags_size = (nparsout + 63) / 64;
    const unsigned rowlen = npars + 1 + flags_size; // x.., prime, flag words

    // read the points file raw: [n, nsamples] + nsamples rows of n+1 words
    std::vector<unsigned long long> pts = read_u64_file(ptsfile);
    if (pts.size() < 2)
        die("points file '%s' too short", ptsfile);
    unsigned long long n = pts[0], nsamples = pts[1];
    if (n != npars + flags_size)
        die("points file '%s' header does not match graph "
            "(nparsin+flags mismatch)", ptsfile);
    if (pts.size() != 2 + nsamples * (n + 1))
        die("points file '%s' truncated", ptsfile);

    // map row primes (VALUES in the file) to BIG_UINT_PRIMES ids, build the
    // evaluate-many input in points-file order
    unsigned nprimes = fflowml_bigprimes_size();
    std::vector<unsigned long long> primes(nprimes);
    for (unsigned i = 0; i < nprimes; ++i)
        if (fflowml_prime_no_st((int)i, &primes[i]) != 0)
            die("prime accessor failed");

    std::vector<unsigned long long> xin((size_t)nsamples * (npars + 1));
    for (unsigned long long j = 0; j < nsamples; ++j) {
        const unsigned long long * row = pts.data() + 2 + j * (n + 1);
        for (unsigned k = 0; k < npars; ++k)
            xin[j * (npars + 1) + k] = row[k];
        unsigned long long pval = row[npars];
        unsigned pid = nprimes;
        for (unsigned i = 0; i < nprimes; ++i)
            if (primes[i] == pval) { pid = i; break; }
        if (pid == nprimes)
            die("points file '%s' row prime is not a BIG_UINT_PRIMES entry",
                ptsfile);
        xin[j * (npars + 1) + npars] = pid;
    }

    std::vector<unsigned long long> xout((size_t)nsamples * nparsout, 0);
    std::vector<int> ok(nsamples, 0);
    if (fflowml_graph_evaluate_list_st(gid, xin.data(), (unsigned)nsamples,
                                       npars + 1, o.nthreads, 0,
                                       xout.data(), ok.data()) != 0)
        die("evaluate_list failed");
    for (unsigned long long j = 0; j < nsamples; ++j)
        if (!ok[j])
            die("evaluation FAILED at sample %s",
                std::to_string(j).c_str());

    // dump in the ssolve evaluation layout (iofflow.cpp:205
    // system_dump_evaluations; row packing per :143-157): header
    // [nparsin, nparsout+flags, nrows, 0]; per row the points-file row
    // (x.., prime, flags) then the NEEDED outputs compacted, zero-padded.
    FILE * fp = fopen(outfile, "wb");
    if (!fp)
        die("cannot open output '%s'", outfile);
    std::vector<unsigned long long> buf;
    buf.reserve(4 + (size_t)nsamples * (rowlen + nparsout));
    buf.push_back(npars);
    buf.push_back(nparsout + flags_size);
    buf.push_back(nsamples);
    buf.push_back(0);
    for (unsigned long long j = 0; j < nsamples; ++j) {
        const unsigned long long * row = pts.data() + 2 + j * (n + 1);
        for (unsigned k = 0; k < rowlen; ++k)
            buf.push_back(row[k]);
        size_t fill0 = buf.size();
        for (unsigned k = 0; k < nparsout; ++k) {
            unsigned long long word = row[npars + 1 + k / 64];
            if ((word >> (k % 64)) & 1ULL) // needed-output bit, LSB first
                buf.push_back(xout[j * nparsout + k]);
        }
        while (buf.size() - fill0 < nparsout)
            buf.push_back(0);
    }
    if (fwrite(buf.data(), 8, buf.size(), fp) != buf.size())
        die("short write on '%s'", outfile);
    if (fclose(fp) != 0)
        die("close failed on '%s'", outfile);

    // gate on bytes
    struct stat st;
    long long expected = 8LL * (4 + (long long)nsamples * (rowlen + nparsout));
    if (stat(outfile, &st) != 0 || st.st_size != expected)
        die("evaluation file '%s' has wrong size", outfile);

    printf("evalmany: evaluated %llu samples, %u outputs -> %s (%lld bytes)\n",
           (unsigned long long)nsamples, nparsout, outfile, expected);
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
        die("usage: fflowcli "
            "{primes|learn|degrees|points|count|evalmany|evalone|recuni} ...");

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
