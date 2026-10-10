#include <stdio.h>
#include <unistd.h>
#include <iostream>
#include <vector>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <fflowC.hh>

//Taken from finiteflow, modified by X.G

//nparsin nparsout prime nthreads degree_file eval_list_file out_file_prefix [max_degree]
int main(int argc,char *argv[])
{
	unsigned nparsin = atoi(argv[1]);
	unsigned nparsout = atoi(argv[2]);
	unsigned start_mod= atoi(argv[3]);
	unsigned nthreads = atoi(argv[4]);
	time_t start, end;

	char * deg_file = argv[5];
	char * eval_list_file = argv[6];
	char * out_file_prefix = argv[7];


	unsigned gid = fflowml_graph_dummy( nparsin, nparsout );
	fflowml_load_degrees(gid, deg_file);

	start = time(NULL);
    fflowml_load_evaluations( gid, eval_list_file);
    end = time(NULL);
	printf("load evaluations in %fs.\n", difftime(end,start));

    unsigned max_degree = 1000;
    if (argc >= 9) {
        max_degree = atoi(argv[8]);
    }

    unsigned opt_data[7] = {0, 0, 0, start_mod, 1, max_degree, 0};
    start = time(NULL);
    fflowml_alg_reconstruct_mod( gid,  nthreads, opt_data,  out_file_prefix);
    end = time(NULL);
	printf("reconstruction mod in %fs.\n", difftime(end,start));

    fflowml_graph_delete( gid);

    return 0;
}
