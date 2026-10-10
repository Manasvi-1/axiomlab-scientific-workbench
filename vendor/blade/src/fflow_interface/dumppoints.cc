// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz; code written by
// Claude (Anthropic) under his supervision. Uses the FiniteFlow-derived wrappers in
// fflowC.cc (FiniteFlow is Copyright (c) 2019 Tiziano Peraro, MIT License; see ../../THIRD_PARTY.md).
//
// dumppoints: dump fflow sample points from a degrees file, no Wolfram.
//
// Verified against the Wolfram-side FFDumpSamplePoints output.
// Wraps Blade's own Wolfram-free fflowC.cc
// (fflowml_graph_dummy + load_degrees + dump_sample_points), replacing the
// FFNewDummyGraph/FFLoadDegrees/FFDumpSamplePoints call in
// BLSolve/SolveSemiBL.wl:260-281 (BLDumpSamplePoints).
//
// argv: nparsin nparsout primeid maxdeg degrees_file points_file
//
// opt_data layout (fflowC.cc get_rec_opt): {n_checks, n_uchecks, n_singular,
//   start_mod, max_primes, max_deg, dbginfo} -- the SAME 7-tuple recmod
//   passes to reconstruct_mod, so the dumped point set exactly covers the
//   points the reconstruction will request.
//
// Uses the status-returning wrapper variants and exits NONZERO on every failure
// path, printing a machine-parseable "FFLOWCLI-ERROR:" line.  The success-path
// output bytes match the Wolfram-side call sequence (same session calls, same options).
#include <stdio.h>
#include <stdlib.h>
#include <fflowC.hh>

static int die(const char * msg, const char * arg)
{
    printf("FFLOWCLI-ERROR: dumppoints: %s%s%s\n",
           msg, arg ? " " : "", arg ? arg : "");
    fflush(stdout);
    return 1;
}

int main(int argc, char* argv[])
{
    if (argc < 7)
        return die("usage: dumppoints nparsin nparsout primeid maxdeg "
                   "degrees_file points_file", NULL);

    unsigned nparsin  = atoi(argv[1]);
    unsigned nparsout = atoi(argv[2]);
    unsigned primeid  = atoi(argv[3]);
    unsigned maxdeg   = atoi(argv[4]);
    char * deg_file = argv[5];
    char * pts_file = argv[6];

    if (nparsin == 0 || nparsout == 0)
        return die("nparsin and nparsout must be positive", NULL);
    if (primeid >= fflowml_bigprimes_size())
        return die("primeid out of BIG_UINT_PRIMES range:", argv[3]);

    unsigned gid = fflowml_graph_dummy(nparsin, nparsout);

    if (fflowml_load_degrees_st(gid, deg_file) != 0)
        return die("cannot load degrees file:", deg_file);

    unsigned opt_data[7] = {0, 0, 0, primeid, 1, maxdeg, 0};
    if (fflowml_dump_sample_points_st(gid, pts_file, opt_data) != 0)
        return die("dump_sample_points failed for:", pts_file);

    long long n = fflowml_samples_file_size_st(pts_file);
    if (n < 0)
        return die("written points file is unreadable:", pts_file);

    printf("dumppoints: wrote %lld samples to %s\n", n, pts_file);

    fflowml_graph_delete(gid);
    return 0;
}
