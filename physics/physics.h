#pragma once

#include "../common/elp.h"

void   EllipkeAgm   (double m, double* k_out, double* e_out);
double PeriodByT0   (double t0, double k_full);
double CalcMedian   (const double* arr, int count);
void   ProcessRun   (const elp_data_t* data, run_result_t* res);
void   GetMedians   (const run_result_t* res, double* beta_med, double* alpha_med);
err_t  DumpPhase    (double beta, const char* traj_name, const char* sep_name);
