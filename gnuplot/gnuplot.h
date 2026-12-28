#pragma once

#include "../common/elp.h"

struct gnuplot_t
{
    const run_result_t*  main_res;
    double               main_l;
    double               main_t0;
    double               main_beta;

    const summary_row_t* summary;
    int                  n_sum;
};

err_t GnuplotDump (const gnuplot_t* plot);
