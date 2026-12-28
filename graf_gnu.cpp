#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h> //

#ifdef _WIN32
#include <windows.h>
#endif  

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TIMER_FREQ 1193180.0
#define MAX_ROWS   1024
#define MAX_MARKS  32
#define MAX_DT_SEC 0.05

typedef struct {
    double l_cm;
    const char *filename;
} ExperimentSpec;

typedef struct {
    double t1;
    double t2;
    double dt;
} RawRow;

typedef struct {
    RawRow rows[MAX_ROWS];
    int n_rows;
    int marks[MAX_MARKS];
    int n_marks;
    double dphi_n;
    double dphi_err;
    double t0;
    double t0_err;
} ElpData;

typedef struct {
    int n_half;
    double phi_half[MAX_ROWS];
    double omega_avg[MAX_ROWS];
    double alpha[MAX_ROWS];
    double beta[MAX_ROWS];
    double gamma[MAX_ROWS];

    int n_full;
    double phi_deg[MAX_ROWS];
    double phi_rad[MAX_ROWS];
    double T_exp[MAX_ROWS];
    double T_theor[MAX_ROWS];
    double T_theor_fit[MAX_ROWS];
    double t0_fit;
} RunResult;

typedef struct {
    double l_cm;
    double t0;
    double t0_err;
    double t0_fit;
    double beta_med;
    double alpha_med;
} SummaryRow;

static const ExperimentSpec EXPERIMENTS[] = {
    {26.0, "ELP_003.TXT"},
    {23.5, "ELP_006.TXT"},
    {20.5, "ELP_009.TXT"},
    {17.5, "ELP_010.TXT"},
    {12.5, "ELP_011.TXT"},
    { 9.5, "ELP_014.TXT"}
};
static const int N_EXPERIMENTS = (int)(sizeof(EXPERIMENTS) / sizeof(EXPERIMENTS[0]));

/* Полные эллиптические интегралы K(m) и E(m), где m = sin^2(phi_x / 2) */
static void ellipke_agm(double m, double *K_out, double *E_out) {
    if (m < 0.0) m = 0.0;
    if (m >= 1.0) m = 1.0 - 1e-12;

    double a = 1.0;
    double b = sqrt(1.0 - m);
    double sum_c = 0.5 * (a * a - b * b); /* член n = 0 */
    double pow2 = 1.0;                    /* 2^(n-1) для n = 1 */

    for (int iter = 0; iter < 20; iter++) {
        double a_next = 0.5 * (a + b);
        double b_next = sqrt(a * b);
        double diff = a_next * a_next - b_next * b_next;
        sum_c += pow2 * diff;
        pow2 *= 2.0;
        a = a_next;
        b = b_next;
        if (fabs(a - b) < 1e-13) break;
    }

    double K = M_PI / (2.0 * a);
    if (K_out) *K_out = K;
    if (E_out) *E_out = (1.0 - sum_c) * K;
}

static int cmp_double(const void *p1, const void *p2) {
    double a = *(const double *)p1;
    double b = *(const double *)p2;
    return (a > b) - (a < b);
}

static double calc_median(const double *arr, int n) {
    if (n <= 0) return 0.0;
    double tmp[MAX_ROWS];
    memcpy(tmp, arr, (size_t)n * sizeof(double));
    qsort(tmp, (size_t)n, sizeof(double), cmp_double);
    if (n % 2 == 1) return tmp[n / 2];
    return 0.5 * (tmp[n / 2 - 1] + tmp[n / 2]);
}

/* Парсер ELP_*.TXT, не зависящий от кодировки русских букв */
static int parse_elp(const char *filename, ElpData *out) {
    memset(out, 0, sizeof(*out));
    FILE *f = fopen(filename, "r");
    if (!f) {
        fprintf(stderr, "Ошибка: не удалось открыть файл '%s'\n", filename);
        return 0;
    }

    char line[512];
    int footer_pairs = 0;

    while (fgets(line, sizeof(line), f)) {
        int idx = 0;
        double t1 = 0.0, t2 = 0.0, dt = 0.0;
        if (sscanf(line, " %d , %lf , %lf , %lf", &idx, &t1, &t2, &dt) == 4) {
            if (out->n_rows < MAX_ROWS) {
                out->rows[out->n_rows].t1 = t1;
                out->rows[out->n_rows].t2 = t2;
                out->rows[out->n_rows].dt = dt;
                out->n_rows++;
            }
            continue;
        }

        if (out->n_rows == 0) continue; /* пропускаем шапку до таблицы */

        char *colon = strchr(line, ':');
        if (colon) {
            double val = 0.0, err = 0.0;
            if (sscanf(colon + 1, " %lf %lf", &val, &err) == 2) {
                if (footer_pairs == 0) {
                    out->dphi_n = val;
                    out->dphi_err = err;
                } else if (footer_pairs == 1) {
                    out->t0 = val;
                    out->t0_err = err;
                }
                footer_pairs++;
            }
        } else if (!strchr(line, ',')) {
            int mark = 0;
            if (sscanf(line, " %d", &mark) == 1 && out->n_marks < MAX_MARKS) {
                out->marks[out->n_marks++] = mark;
            }
        }
    }

    fclose(f);
    if (out->n_marks < 2) {
        out->marks[0] = 0;
        out->marks[1] = out->n_rows;
        out->n_marks = 2;
    }
    return (out->n_rows > 5 && footer_pairs >= 2);
}

/* Обработка первого (самого длинного) пуска в файле */
static void process_first_run(const ElpData *data, RunResult *res) {
    memset(res, 0, sizeof(*res));

    int run_start = data->marks[0];
    int run_end = data->marks[1];
    if (run_end > data->n_rows) run_end = data->n_rows;

    double t_mid[MAX_ROWS];
    double v[MAX_ROWS];
    int n_pts = 0;

    for (int i = run_start; i < run_end; i++) {
        double dt_sec = data->rows[i].dt / TIMER_FREQ;
        if (dt_sec > MAX_DT_SEC) break; /* отрезаем хвост на малых углах */
        double t1_sec = data->rows[i].t1 / TIMER_FREQ;
        double t2_sec = data->rows[i].t2 / TIMER_FREQ;
        t_mid[n_pts] = 0.5 * (t1_sec + t2_sec);
        v[n_pts] = data->dphi_n / dt_sec;
        n_pts++;
    }

    int valid[MAX_ROWS];
    double t_half_all[MAX_ROWS];
    double phi_half_all[MAX_ROWS];

    for (int i = 0; i < n_pts - 1; i++) {
        double sin_h = 0.25 * (v[i] + v[i + 1]); /* формула (11в) */
        if (sin_h >= 0.999 || sin_h <= 0.0) {
            valid[i] = 0;
            continue;
        }
        valid[i] = 1;

        double th = t_mid[i + 1] - t_mid[i];
        double ph = 2.0 * asin(sin_h);
        double m = sin_h * sin_h;
        double K_h = 0.0, E_h = 0.0;
        ellipke_agm(m, &K_h, &E_h);

        double dv2 = v[i] * v[i] - v[i + 1] * v[i + 1];
        int k = res->n_half;
        res->phi_half[k]  = ph;
        res->omega_avg[k] = 2.0 * ph / th;
        res->alpha[k]     = dv2 / (4.0 * ph);
        res->beta[k]      = dv2 / (16.0 * (E_h + (m - 1.0) * K_h));
        res->gamma[k]     = dv2 / (8.0 * (sin(ph) - ph * cos(ph)));
        res->n_half++;

        t_half_all[i] = th;
        phi_half_all[i] = ph;
    }

    /* Полные периоды: складываем соседние валидные полупериоды */
    double num_fit = 0.0, den_fit = 0.0;
    double K_full_arr[MAX_ROWS];

    for (int i = 0; i < n_pts - 2; i++) {
        if (!valid[i] || !valid[i + 1]) continue;

        double T_f = t_half_all[i] + t_half_all[i + 1];
        double phi_f = 0.5 * (phi_half_all[i] + phi_half_all[i + 1]);
        double phi_d = phi_f * 180.0 / M_PI;

        double s = sin(0.5 * phi_f);
        double K_f = 0.0;
        ellipke_agm(s * s, &K_f, NULL);

        int j = res->n_full;
        res->phi_rad[j] = phi_f;
        res->phi_deg[j] = phi_d;
        res->T_exp[j]   = T_f;
        res->T_theor[j] = data->t0 * (2.0 / M_PI) * K_f;
        K_full_arr[j]   = K_f;
        res->n_full++;

        /* МНК-подгонка эффективного T0 по области phi > 20 град */
        if (phi_d > 20.0) {
            double ratio = (2.0 / M_PI) * K_f;
            num_fit += T_f * ratio;
            den_fit += ratio * ratio;
        }
    }

    res->t0_fit = (den_fit > 0.0) ? (num_fit / den_fit) : data->t0;
    for (int j = 0; j < res->n_full; j++) {
        res->T_theor_fit[j] = res->t0_fit * (2.0 / M_PI) * K_full_arr[j];
    }
}

/* РК4 для фазового портрета phi'' + beta*phi' + sin(phi) = 0 */
static void write_phase_portrait_data(double beta) {
    FILE *f_traj = fopen("data_phase_traj.dat", "w");
    FILE *f_sep  = fopen("data_phase_sep.dat", "w");
    if (!f_traj || !f_sep) {
        if (f_traj) fclose(f_traj);
        if (f_sep) fclose(f_sep);
        return;
    }

    double phi = 0.0, v = 1.99;
    double h = 0.01;
    int steps = 9000; /* tau_max = 90.0 */

    for (int i = 0; i < steps; i++) {
        fprintf(f_traj, "%.6f %.6f\n", phi, v);
        double k1_p = v;
        double k1_v = -beta * v - sin(phi);

        double p2 = phi + 0.5 * h * k1_p;
        double v2 = v   + 0.5 * h * k1_v;
        double k2_p = v2;
        double k2_v = -beta * v2 - sin(p2);

        double p3 = phi + 0.5 * h * k2_p;
        double v3 = v   + 0.5 * h * k2_v;
        double k3_p = v3;
        double k3_v = -beta * v3 - sin(p3);

        double p4 = phi + h * k3_p;
        double v4 = v   + h * k3_v;
        double k4_p = v4;
        double k4_v = -beta * v4 - sin(p4);

        phi += (h / 6.0) * (k1_p + 2.0 * k2_p + 2.0 * k3_p + k4_p);
        v   += (h / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);
    }

    int n_sep = 400;
    for (int i = 0; i <= n_sep; i++) {
        double p = -M_PI + (2.0 * M_PI * i) / n_sep;
        double vs = 2.0 * cos(0.5 * p);
        fprintf(f_sep, "%.6f %.6f %.6f\n", p, vs, -vs);
    }

    fclose(f_traj);
    fclose(f_sep);
}

static void write_plot_files(const RunResult *main_res, double main_l, double main_t0,
                             double main_beta, const SummaryRow *sum, int n_sum) {
    /* 1. Экспериментальные точки T(phi) и разности Delta T */
    FILE *f_exp = fopen("data_T_phi.dat", "w");
    if (f_exp) {
        for (int i = 0; i < main_res->n_full; i++) {
            fprintf(f_exp, "%.4f %.6f %.6f %.6f\n",
                    main_res->phi_deg[i],
                    main_res->T_exp[i],
                    main_res->T_exp[i] - main_res->T_theor[i],
                    main_res->T_exp[i] - main_res->T_theor_fit[i]);
        }
        fclose(f_exp);
    }

    /* 2. Гладкие теоретические кривые */
    FILE *f_th = fopen("data_T_theory.dat", "w");
    if (f_th) {
        int n_grid = 330;
        for (int i = 0; i <= n_grid; i++) {
            double deg = 165.0 * i / n_grid;
            double rad = deg * M_PI / 180.0;
            double s = sin(0.5 * rad);
            double K = 0.0;
            ellipke_agm(s * s, &K, NULL);

            double T_cal  = main_t0 * (2.0 / M_PI) * K;
            double T_fit  = main_res->t0_fit * (2.0 / M_PI) * K;
            double T_quad = main_res->t0_fit * (1.0 + (rad * rad) / 16.0);
            fprintf(f_th, "%.4f %.6f %.6f %.6f %.6f\n",
                    deg, T_cal, T_fit, T_quad, main_res->t0_fit);
        }
        fclose(f_th);
    }

    /* 3. Модели трения */
    FILE *f_dmp = fopen("data_damping.dat", "w");
    if (f_dmp) {
        for (int i = 0; i < main_res->n_half; i++) {
            fprintf(f_dmp, "%.6f %.6f %.6f %.6f\n",
                    main_res->omega_avg[i],
                    main_res->alpha[i],
                    main_res->beta[i],
                    main_res->gamma[i]);
        }
        fclose(f_dmp);
    }

    /* 4. Фазовый портрет */
    write_phase_portrait_data(main_beta);

    /* 5. Зависимость T0(l) */
    FILE *f_t0 = fopen("data_T0_l.dat", "w");
    if (f_t0) {
        for (int i = 0; i < n_sum; i++) {
            fprintf(f_t0, "%.2f %.6f %.6f %.6f\n",
                    sum[i].l_cm, sum[i].t0, sum[i].t0_err, sum[i].t0_fit);
        }
        fclose(f_t0);
    }

    /* Генерация Gnuplot-скрипта */
    FILE *gp = fopen("plot_143.gp", "w");
    if (!gp) return;

    fprintf(gp, "set encoding utf8\n");
    fprintf(gp, "set terminal pngcairo size 1000,620 enhanced font 'Arial,12'\n");
    fprintf(gp, "set grid ls 1 lc rgb '#cccccc' lw 1\n\n");

    /* График 1: T(phi_x) */
    fprintf(gp, "set output 'T_vs_phi.png'\n");
    fprintf(gp, "set title 'Зависимость периода от амплитуды (l = %.1f см)'\n", main_l);
    fprintf(gp, "set xlabel 'Амплитуда колебаний φ_x, град'\n");
    fprintf(gp, "set ylabel 'Период колебаний T, с'\n");
    fprintf(gp, "set key top left box\n");
    fprintf(gp, "plot 'data_T_phi.dat' using 1:2 with points pt 7 ps 0.7 lc rgb '#000000' title 'Эксперимент', \\\n");
    fprintf(gp, "     'data_T_theory.dat' using 1:2 with lines lw 2 lc rgb '#d62728' title 'Теория (T_0 = %.3f с, калибр.)', \\\n", main_t0);
    fprintf(gp, "     'data_T_theory.dat' using 1:3 with lines lw 2 lc rgb '#1f77b4' title 'Теория (T_{0,fit} = %.3f с)', \\\n", main_res->t0_fit);
    fprintf(gp, "     'data_T_theory.dat' using 1:4 with lines lw 1.8 dt 2 lc rgb '#2ca02c' title 'Приближение T_{0,fit}(1 + φ_x^2/16)', \\\n");
    fprintf(gp, "     'data_T_theory.dat' using 1:5 with lines lw 1.5 dt 3 lc rgb '#777777' title 'Линейное приближение T_{0,fit}'\n\n");

    /* График 2: Delta T */
    fprintf(gp, "set output 'delta_T.png'\n");
    fprintf(gp, "set title 'Отклонение экспериментального периода от теории (l = %.1f см)'\n", main_l);
    fprintf(gp, "set xlabel 'Амплитуда колебаний φ_x, град'\n");
    fprintf(gp, "set ylabel 'ΔT, с'\n");
    fprintf(gp, "set key bottom left box\n");
    fprintf(gp, "plot 0 with lines lw 1 lc rgb '#000000' notitle, \\\n");
    fprintf(gp, "     'data_T_phi.dat' using 1:3 with points pt 7 ps 0.7 lc rgb '#d62728' title 'T_{эксп} - T_{теор}(T_0)', \\\n");
    fprintf(gp, "     'data_T_phi.dat' using 1:4 with points pt 7 ps 0.7 lc rgb '#1f77b4' title 'T_{эксп} - T_{теор}(T_{0,fit})'\n\n");

    /* График 3: Модели трения */
    fprintf(gp, "set output 'damping_models.png'\n");
    fprintf(gp, "set title 'Сравнение моделей трения (l = %.1f см)'\n", main_l);
    fprintf(gp, "set xlabel 'Средняя за полупериод угловая скорость <dφ/dt>, рад/с'\n");
    fprintf(gp, "set ylabel 'Безразмерный параметр затухания'\n");
    fprintf(gp, "set yrange [-0.005:0.12]\n");
    fprintf(gp, "set key top right box\n");
    fprintf(gp, "plot 'data_damping.dat' using 1:2 with points pt 7 ps 0.7 lc rgb '#d62728' title 'α — сухое трение (не зависит от скорости)', \\\n");
    fprintf(gp, "     'data_damping.dat' using 1:3 with points pt 7 ps 0.7 lc rgb '#2ca02c' title 'β — вязкое трение (линейное по скорости)', \\\n");
    fprintf(gp, "     'data_damping.dat' using 1:4 with points pt 7 ps 0.7 lc rgb '#1e90ff' title 'γ — квадратичное трение'\n");
    fprintf(gp, "unset yrange\n\n");

    /* График 4: Фазовый портрет */
    fprintf(gp, "set output 'phase_portrait.png'\n");
    fprintf(gp, "set title 'Фазовый портрет нелинейного маятника с затуханием'\n");
    fprintf(gp, "set xlabel 'Угол поворота φ, рад'\n");
    fprintf(gp, "set ylabel 'Безразмерная угловая скорость dφ/dτ'\n");
    fprintf(gp, "set key top right box\n");
    fprintf(gp, "plot 'data_phase_sep.dat' using 1:2 with lines lw 2 lc rgb '#d62728' title 'Сепаратриса (β = 0)', \\\n");
    fprintf(gp, "     'data_phase_sep.dat' using 1:3 with lines lw 2 lc rgb '#d62728' notitle, \\\n");
    fprintf(gp, "     'data_phase_traj.dat' using 1:2 with lines lw 1 lc rgb '#1f77b4' title 'Траектория (β = %.4f)'\n\n", main_beta);

    /* График 5: T0(l) */
    fprintf(gp, "set output 'T0_vs_l.png'\n");
    fprintf(gp, "set title 'Зависимость периода малых колебаний от положения груза'\n");
    fprintf(gp, "set xlabel 'Положение груза l, см'\n");
    fprintf(gp, "set ylabel 'Период линейных колебаний T_0, с'\n");
    fprintf(gp, "set key top right box\n");
    fprintf(gp, "plot 'data_T0_l.dat' using 1:2:3 with yerrorlines pt 7 lw 2 lc rgb '#d62728' title 'T_0 (калибровка со 180°)', \\\n");
    fprintf(gp, "     'data_T0_l.dat' using 1:4 with linespoints pt 5 lw 2 dt 2 lc rgb '#1f77b4' title 'T_{0,fit} (подгонка по кривой T(φ_x))'\n");

    fclose(gp);
}

int main() 
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif


    SummaryRow summary[6];
    int n_sum = 0;

    RunResult main_res;
    int has_main = 0;
    double main_l = 0.0, main_t0 = 0.0, main_beta = 0.0;

    printf("%6s | %11s | %10s | %10s | %9s | %9s\n",
           "l, cm", "File", "T0_cal, s", "T0_fit, s", "<beta>", "<alpha>");
    printf("----------------------------------------------------------------------\n");

    for (int i = 0; i < N_EXPERIMENTS; i++) {
        ElpData data;
        if (!parse_elp(EXPERIMENTS[i].filename, &data)) continue;

        RunResult res;
        process_first_run(&data, &res);

        /* Медианы beta и alpha в рабочей области (omega_avg > 1.0 рад/с) */
        double b_buf[MAX_ROWS], a_buf[MAX_ROWS];
        int nb = 0;
        for (int k = 0; k < res.n_half; k++) {
            if (res.omega_avg[k] > 1.0) {
                b_buf[nb] = res.beta[k];
                a_buf[nb] = res.alpha[k];
                nb++;
            }
        }
        double beta_med  = calc_median(b_buf, nb);
        double alpha_med = calc_median(a_buf, nb);

        printf("%6.1f | %11s | %10.4f | %10.4f | %9.5f | %9.5f\n",
               EXPERIMENTS[i].l_cm, EXPERIMENTS[i].filename,
               data.t0, res.t0_fit, beta_med, alpha_med);

        summary[n_sum].l_cm      = EXPERIMENTS[i].l_cm;
        summary[n_sum].t0        = data.t0;
        summary[n_sum].t0_err    = data.t0_err;
        summary[n_sum].t0_fit    = res.t0_fit;
        summary[n_sum].beta_med  = beta_med;
        summary[n_sum].alpha_med = alpha_med;
        n_sum++;

        if (strcmp(EXPERIMENTS[i].filename, "ELP_003.TXT") == 0) {
            main_res  = res;
            main_l    = EXPERIMENTS[i].l_cm;
            main_t0   = data.t0;
            main_beta = beta_med;
            has_main  = 1;
        }
    }

    if (!has_main) {
        fprintf(stderr, "\nНе найден ELP_003.TXT — графики не построены.\n");
        return 1;
    }

    printf("\n--- Sample points for LaTeX table (l = %.1f cm, ELP_003.TXT) ---\n", main_l);
    printf("%11s | %10s | %14s | %14s\n",
           "phi_x, deg", "T_exp, s", "T_theor(cal)", "T_theor(fit)");
    int n_samples = 12;
    for (int s = 0; s < n_samples; s++) {
        int idx = (main_res.n_full > 1)
                  ? (int)((double)s * (main_res.n_full - 1) / (n_samples - 1) + 0.5)
                  : 0;
        printf("%11.1f | %10.4f | %14.4f | %14.4f\n",
               main_res.phi_deg[idx], main_res.T_exp[idx],
               main_res.T_theor[idx], main_res.T_theor_fit[idx]);
    }

    write_plot_files(&main_res, main_l, main_t0, main_beta, summary, n_sum);

    printf("\nЗапуск gnuplot plot_143.gp...\n");
    int rc = system("gnuplot plot_143.gp");
    if (rc == 0)
        printf("Готово! Сохранены 5 графиков PNG.\n");
    else
        printf("Файлы .dat и plot_143.gp созданы, но gnuplot вернул код %d.\n", rc);

    return 0;
}