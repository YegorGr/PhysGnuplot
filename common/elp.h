#pragma once

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

const double TIMER_FREQ = 1193180.0;
const double MAX_DT_SEC = 0.05;
const int    MAX_ROWS   = 1024;
const int    MAX_MARKS  = 32;
const int    MAX_BUFFER = 512;

struct experiment_t
{
    double      l_cm;
    const char* filename;
};

struct raw_row_t
{
    double t1;
    double t2;
    double dt;
};

struct elp_data_t
{
    raw_row_t rows [MAX_ROWS];
    int       n_rows;

    int marks [MAX_MARKS];
    int n_marks;

    double dphi_n;
    double dphi_err;
    double t0;
    double t0_err;
};

struct run_result_t
{
    int    n_half;
    double phi_half  [MAX_ROWS];
    double omega_avg [MAX_ROWS];
    double alpha     [MAX_ROWS];
    double beta      [MAX_ROWS];
    double gamma     [MAX_ROWS];

    int    n_full;
    double phi_deg     [MAX_ROWS];
    double phi_rad     [MAX_ROWS];
    double t_exp       [MAX_ROWS];
    double t_theor     [MAX_ROWS];
    double t_theor_fit [MAX_ROWS];
    double t0_fit;
};

struct summary_row_t
{
    double l_cm;
    double t0;
    double t0_err;
    double t0_fit;
    double beta_med;
    double alpha_med;
};

enum err_t
{
    LAB_OK = 0,
    LAB_ERR_FILE,
    LAB_ERR_BAD_DATA,
    LAB_ERR_NO_MAIN,
    LAB_ERR_SYSTEM,
};

const char* ErrToStr (err_t err);
