#include "../common/elp.h"
#include "../parser/parser.h"
#include "../physics/physics.h"
#include "../gnuplot/gnuplot.h"

#ifdef _WIN32
    #include <windows.h>
#endif

static const experiment_t EXPERIMENTS[] =
{
    { 26.0, "ELP_003.TXT" },
    { 23.5, "ELP_006.TXT" },
    { 20.5, "ELP_009.TXT" },
    { 17.5, "ELP_010.TXT" },
    { 12.5, "ELP_011.TXT" },
    {  9.5, "ELP_014.TXT" },
};

const int   N_EXPERIMENTS = (int) (sizeof(EXPERIMENTS) / sizeof(EXPERIMENTS[0]));
const int   N_SAMPLES     = 12;
const char* MAIN_FILE     = "ELP_003.TXT";
const char* DATA_DIR      = "data";

static void PrintHeader ()
{
    printf("%6s | %11s | %10s | %10s | %9s | %9s\n",
           "l, cm", "File", "T0_cal, s", "T0_fit, s", "<beta>", "<alpha>");
    printf("----------------------------------------------------------------------\n");
}

static err_t ProcessExperiment (const experiment_t* experiment,
                                run_result_t* res, summary_row_t* row)
{
    assert(experiment);
    assert(res);
    assert(row);

    char path[MAX_BUFFER] = {};
    snprintf(path, sizeof(path), "%s/%s", DATA_DIR, experiment->filename);

    elp_data_t data = {};
    err_t err = ParseElp(path, &data);
    if (err != LAB_OK)
    {
        fprintf(stderr, "%s: %s\n", path, ErrToStr(err));
        return err;
    }

    ProcessRun(&data, res);

    row->l_cm   = experiment->l_cm;
    row->t0     = data.t0;
    row->t0_err = data.t0_err;
    row->t0_fit = res->t0_fit;
    GetMedians(res, &row->beta_med, &row->alpha_med);

    printf("%6.1f | %11s | %10.4f | %10.4f | %9.5f | %9.5f\n",
           row->l_cm, experiment->filename,
           row->t0, row->t0_fit, row->beta_med, row->alpha_med);

    return LAB_OK;
}

// точки для таблицы в LaTeX
static void PrintSamples (const run_result_t* res, double main_l)
{
    assert(res);

    printf("\n--- Sample points for LaTeX table (l = %.1f cm, %s) ---\n", main_l, MAIN_FILE);
    printf("%11s | %10s | %14s | %14s\n",
           "phi_x, deg", "T_exp, s", "T_theor(cal)", "T_theor(fit)");

    for (int i = 0; i < N_SAMPLES; i++)
    {
        int idx = (res->n_full > 1)
                  ? (int) ((double) i * (res->n_full - 1) / (N_SAMPLES - 1) + 0.5)
                  : 0;

        printf("%11.1f | %10.4f | %14.4f | %14.4f\n",
               res->phi_deg[idx], res->t_exp[idx],
               res->t_theor[idx], res->t_theor_fit[idx]);
    }
}

int main ()
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif

    summary_row_t summary[N_EXPERIMENTS] = {};
    run_result_t  res                    = {};
    run_result_t  main_res               = {};
    gnuplot_t     plot                   = {};

    plot.summary = summary;

    PrintHeader();

    for (int i = 0; i < N_EXPERIMENTS; i++)
    {
        summary_row_t* row = &summary[plot.n_sum];

        if (ProcessExperiment(&EXPERIMENTS[i], &res, row) != LAB_OK)
            continue;

        plot.n_sum++;

        if (strcmp(EXPERIMENTS[i].filename, MAIN_FILE) == 0)
        {
            main_res       = res;
            plot.main_res  = &main_res;
            plot.main_l    = row->l_cm;
            plot.main_t0   = row->t0;
            plot.main_beta = row->beta_med;
        }
    }

    if (plot.main_res == nullptr)
    {
        fprintf(stderr, "Error: %s\n", ErrToStr(LAB_ERR_NO_MAIN));
        return 1;
    }

    PrintSamples(&main_res, plot.main_l);

    err_t err = GnuplotDump(&plot);
    if (err != LAB_OK)
    {
        fprintf(stderr, "Error: %s\n", ErrToStr(err));
        return 1;
    }

    printf("\nГотово! Графики лежат в results/png.\n");
    return 0;
}
