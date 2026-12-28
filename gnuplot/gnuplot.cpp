#include "gnuplot.h"
#include "../physics/physics.h"

#define DAT_DIR "results/dat/"

static const char* SCRIPT_NAME = "results/plot_143.gp";

const int    THEORY_POINTS  = 330;
const double THEORY_MAX_DEG = 165.0;

// экспериментальные точки T(phi) и разности Delta T
static err_t WritePeriods (const run_result_t* res)
{
    assert(res);

    FILE* file = fopen(DAT_DIR "data_T_phi.dat", "w");
    if (file == nullptr) return LAB_ERR_FILE;

    for (int i = 0; i < res->n_full; i++)
    {
        fprintf(file, "%.4f %.6f %.6f %.6f\n",
                res->phi_deg[i],
                res->t_exp[i],
                res->t_exp[i] - res->t_theor[i],
                res->t_exp[i] - res->t_theor_fit[i]);
    }

    fclose(file);
    return LAB_OK;
}

// гладкие теоретические кривые
static err_t WriteTheory (const gnuplot_t* plot)
{
    assert(plot);

    FILE* file = fopen(DAT_DIR "data_T_theory.dat", "w");
    if (file == nullptr) return LAB_ERR_FILE;

    double t0_fit = plot->main_res->t0_fit;

    for (int i = 0; i <= THEORY_POINTS; i++)
    {
        double deg = THEORY_MAX_DEG * i / THEORY_POINTS;
        double rad = deg * M_PI / 180.0;
        double s   = sin(0.5 * rad);
        double k   = 0.0;
        EllipkeAgm(s * s, &k, nullptr);

        fprintf(file, "%.4f %.6f %.6f %.6f %.6f\n",
                deg,
                PeriodByT0(plot->main_t0, k),
                PeriodByT0(t0_fit, k),
                t0_fit * (1.0 + (rad * rad) / 16.0),
                t0_fit);
    }

    fclose(file);
    return LAB_OK;
}

// модели трения
static err_t WriteDamping (const run_result_t* res)
{
    assert(res);

    FILE* file = fopen(DAT_DIR "data_damping.dat", "w");
    if (file == nullptr) return LAB_ERR_FILE;

    for (int i = 0; i < res->n_half; i++)
    {
        fprintf(file, "%.6f %.6f %.6f %.6f\n",
                res->omega_avg[i], res->alpha[i], res->beta[i], res->gamma[i]);
    }

    fclose(file);
    return LAB_OK;
}

// зависимость T0(l)
static err_t WriteSummary (const summary_row_t* sum, int n_sum)
{
    assert(sum);

    FILE* file = fopen(DAT_DIR "data_T0_l.dat", "w");
    if (file == nullptr) return LAB_ERR_FILE;

    for (int i = 0; i < n_sum; i++)
    {
        fprintf(file, "%.2f %.6f %.6f %.6f\n",
                sum[i].l_cm, sum[i].t0, sum[i].t0_err, sum[i].t0_fit);
    }

    fclose(file);
    return LAB_OK;
}

static err_t WriteData (const gnuplot_t* plot)
{
    assert(plot);

    err_t err = WritePeriods(plot->main_res);

    if (err == LAB_OK) err = WriteTheory (plot);
    if (err == LAB_OK) err = WriteDamping(plot->main_res);
    if (err == LAB_OK) err = DumpPhase   (plot->main_beta, DAT_DIR "data_phase_traj.dat",
                                                           DAT_DIR "data_phase_sep.dat");
    if (err == LAB_OK) err = WriteSummary(plot->summary, plot->n_sum);

    return err;
}

static void WriteSetup (FILE* gp)
{
    assert(gp);

    fprintf(gp, "set encoding utf8\n");
    fprintf(gp, "set terminal pngcairo size 1000,620 enhanced font 'Arial,12'\n");
    fprintf(gp, "set grid ls 1 lc rgb '#cccccc' lw 1\n\n");
}

static void WritePeriodPlot (FILE* gp, const gnuplot_t* plot)
{
    assert(gp);

    fprintf(gp, "set output 'results/png/T_vs_phi.png'\n");
    fprintf(gp, "set title 'Зависимость периода от амплитуды (l = %.1f см)'\n", plot->main_l);
    fprintf(gp, "set xlabel 'Амплитуда колебаний φ_x, град'\n");
    fprintf(gp, "set ylabel 'Период колебаний T, с'\n");
    fprintf(gp, "set key top left box\n");
    fprintf(gp, "plot 'results/dat/data_T_phi.dat' using 1:2 with points pt 7 ps 0.7 lc rgb '#000000' title 'Эксперимент', \\\n");
    fprintf(gp, "     'results/dat/data_T_theory.dat' using 1:2 with lines lw 2 lc rgb '#d62728' title 'Теория (T_0 = %.3f с, калибр.)', \\\n", plot->main_t0);
    fprintf(gp, "     'results/dat/data_T_theory.dat' using 1:3 with lines lw 2 lc rgb '#1f77b4' title 'Теория (T_{0,fit} = %.3f с)', \\\n", plot->main_res->t0_fit);
    fprintf(gp, "     'results/dat/data_T_theory.dat' using 1:4 with lines lw 1.8 dt 2 lc rgb '#2ca02c' title 'Приближение T_{0,fit}(1 + φ_x^2/16)', \\\n");
    fprintf(gp, "     'results/dat/data_T_theory.dat' using 1:5 with lines lw 1.5 dt 3 lc rgb '#777777' title 'Линейное приближение T_{0,fit}'\n\n");
}

static void WriteDeltaPlot (FILE* gp, const gnuplot_t* plot)
{
    assert(gp);

    fprintf(gp, "set output 'results/png/delta_T.png'\n");
    fprintf(gp, "set title 'Отклонение экспериментального периода от теории (l = %.1f см)'\n", plot->main_l);
    fprintf(gp, "set xlabel 'Амплитуда колебаний φ_x, град'\n");
    fprintf(gp, "set ylabel 'ΔT, с'\n");
    fprintf(gp, "set key bottom left box\n");
    fprintf(gp, "plot 0 with lines lw 1 lc rgb '#000000' notitle, \\\n");
    fprintf(gp, "     'results/dat/data_T_phi.dat' using 1:3 with points pt 7 ps 0.7 lc rgb '#d62728' title 'T_{эксп} - T_{теор}(T_0)', \\\n");
    fprintf(gp, "     'results/dat/data_T_phi.dat' using 1:4 with points pt 7 ps 0.7 lc rgb '#1f77b4' title 'T_{эксп} - T_{теор}(T_{0,fit})'\n\n");
}

static void WriteDampingPlot (FILE* gp, const gnuplot_t* plot)
{
    assert(gp);

    fprintf(gp, "set output 'results/png/damping_models.png'\n");
    fprintf(gp, "set title 'Сравнение моделей трения (l = %.1f см)'\n", plot->main_l);
    fprintf(gp, "set xlabel 'Средняя за полупериод угловая скорость <dφ/dt>, рад/с'\n");
    fprintf(gp, "set ylabel 'Безразмерный параметр затухания'\n");
    fprintf(gp, "set yrange [-0.005:0.12]\n");
    fprintf(gp, "set key top right box\n");
    fprintf(gp, "plot 'results/dat/data_damping.dat' using 1:2 with points pt 7 ps 0.7 lc rgb '#d62728' title 'α — сухое трение (не зависит от скорости)', \\\n");
    fprintf(gp, "     'results/dat/data_damping.dat' using 1:3 with points pt 7 ps 0.7 lc rgb '#2ca02c' title 'β — вязкое трение (линейное по скорости)', \\\n");
    fprintf(gp, "     'results/dat/data_damping.dat' using 1:4 with points pt 7 ps 0.7 lc rgb '#1e90ff' title 'γ — квадратичное трение'\n");
    fprintf(gp, "unset yrange\n\n");
}

static void WritePhasePlot (FILE* gp, const gnuplot_t* plot)
{
    assert(gp);

    fprintf(gp, "set output 'results/png/phase_portrait.png'\n");
    fprintf(gp, "set title 'Фазовый портрет нелинейного маятника с затуханием'\n");
    fprintf(gp, "set xlabel 'Угол поворота φ, рад'\n");
    fprintf(gp, "set ylabel 'Безразмерная угловая скорость dφ/dτ'\n");
    fprintf(gp, "set key top right box\n");
    fprintf(gp, "plot 'results/dat/data_phase_sep.dat' using 1:2 with lines lw 2 lc rgb '#d62728' title 'Сепаратриса (β = 0)', \\\n");
    fprintf(gp, "     'results/dat/data_phase_sep.dat' using 1:3 with lines lw 2 lc rgb '#d62728' notitle, \\\n");
    fprintf(gp, "     'results/dat/data_phase_traj.dat' using 1:2 with lines lw 1 lc rgb '#1f77b4' title 'Траектория (β = %.4f)'\n\n", plot->main_beta);
}

static void WriteT0Plot (FILE* gp)
{
    assert(gp);

    fprintf(gp, "set output 'results/png/T0_vs_l.png'\n");
    fprintf(gp, "set title 'Зависимость периода малых колебаний от положения груза'\n");
    fprintf(gp, "set xlabel 'Положение груза l, см'\n");
    fprintf(gp, "set ylabel 'Период линейных колебаний T_0, с'\n");
    fprintf(gp, "set key top right box\n");
    fprintf(gp, "plot 'results/dat/data_T0_l.dat' using 1:2:3 with yerrorlines pt 7 lw 2 lc rgb '#d62728' title 'T_0 (калибровка со 180°)', \\\n");
    fprintf(gp, "     'results/dat/data_T0_l.dat' using 1:4 with linespoints pt 5 lw 2 dt 2 lc rgb '#1f77b4' title 'T_{0,fit} (подгонка по кривой T(φ_x))'\n");
}

static err_t WriteScript (const gnuplot_t* plot)
{
    assert(plot);

    FILE* gp = fopen(SCRIPT_NAME, "w");
    if (gp == nullptr) return LAB_ERR_FILE;

    WriteSetup      (gp);
    WritePeriodPlot (gp, plot);
    WriteDeltaPlot  (gp, plot);
    WriteDampingPlot(gp, plot);
    WritePhasePlot  (gp, plot);
    WriteT0Plot     (gp);

    fclose(gp);
    return LAB_OK;
}

err_t GnuplotDump (const gnuplot_t* plot)
{
    assert(plot);

    err_t err = WriteData(plot);
    if (err != LAB_OK) return err;

    err = WriteScript(plot);
    if (err != LAB_OK) return err;

    char cmd[MAX_BUFFER] = {};
    snprintf(cmd, sizeof(cmd), "gnuplot \"%s\"", SCRIPT_NAME);

    return (system(cmd) == 0) ? LAB_OK : LAB_ERR_SYSTEM;
}
