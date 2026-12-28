#include "physics.h"

const int    MAX_AGM_ITER  = 20;
const double AGM_EPSILON   = 1e-13;

const int    PHASE_STEPS   = 9000;  // tau_max = 90.0
const double PHASE_STEP    = 0.01;
const int    SEP_POINTS    = 400;

struct half_t
{
    int    count;
    double t_mid [MAX_ROWS];
    double v     [MAX_ROWS];

    bool   valid [MAX_ROWS];
    double time  [MAX_ROWS];
    double phi   [MAX_ROWS];
};

struct point_t
{
    double phi;
    double v;
};

// полные эллиптические интегралы K(m) и E(m), где m = sin^2(phi_x / 2)
void EllipkeAgm (double m, double* k_out, double* e_out)
{
    if (m <  0.0) m = 0.0;
    if (m >= 1.0) m = 1.0 - 1e-12;

    double a     = 1.0;
    double b     = sqrt(1.0 - m);
    double sum_c = 0.5 * (a * a - b * b); // член n = 0
    double pow2  = 1.0;                   // 2^(n-1) для n = 1

    for (int iter = 0; iter < MAX_AGM_ITER; iter++)
    {
        double a_next = 0.5 * (a + b);
        double b_next = sqrt(a * b);
        double diff   = a_next * a_next - b_next * b_next;

        sum_c += pow2 * diff;
        pow2  *= 2.0;
        a      = a_next;
        b      = b_next;

        if (fabs(a - b) < AGM_EPSILON) break;
    }

    double k = M_PI / (2.0 * a);

    if (k_out != nullptr) *k_out = k;
    if (e_out != nullptr) *e_out = (1.0 - sum_c) * k;
}

double PeriodByT0 (double t0, double k_full)
{
    return t0 * (2.0 / M_PI) * k_full;
}

static int CompareDouble (const void* first, const void* second)
{
    double a = *(const double*) first;
    double b = *(const double*) second;

    return (a > b) - (a < b);
}

double CalcMedian (const double* arr, int count)
{
    assert(arr);

    if (count <= 0) return 0.0;

    double tmp[MAX_ROWS] = {};
    memcpy(tmp, arr, (size_t) count * sizeof(double));
    qsort(tmp, (size_t) count, sizeof(double), CompareDouble);

    if (count % 2 == 1) return tmp[count / 2];

    return 0.5 * (tmp[count / 2 - 1] + tmp[count / 2]);
}

static void CalcVelocity (const elp_data_t* data, half_t* half)
{
    assert(data);
    assert(half);

    int run_start = data->marks[0];
    int run_end   = data->marks[1];
    if (run_end > data->n_rows) run_end = data->n_rows;

    for (int i = run_start; i < run_end; i++)
    {
        double dt_sec = data->rows[i].dt / TIMER_FREQ;
        if (dt_sec > MAX_DT_SEC) break; // отрезаем хвост на малых углах

        double t1_sec = data->rows[i].t1 / TIMER_FREQ;
        double t2_sec = data->rows[i].t2 / TIMER_FREQ;

        half->t_mid[half->count] = 0.5 * (t1_sec + t2_sec);
        half->v    [half->count] = data->dphi_n / dt_sec;
        half->count++;
    }
}

static void CalcHalfPeriods (half_t* half, run_result_t* res)
{
    assert(half);
    assert(res);

    for (int i = 0; i < half->count - 1; i++)
    {
        double sin_h = 0.25 * (half->v[i] + half->v[i + 1]); // формула (11в)

        if (sin_h >= 0.999 || sin_h <= 0.0)
            continue;

        double time = half->t_mid[i + 1] - half->t_mid[i];
        double phi  = 2.0 * asin(sin_h);
        double m    = sin_h * sin_h;
        double k_h  = 0.0;
        double e_h  = 0.0;
        EllipkeAgm(m, &k_h, &e_h);

        double dv2 = half->v[i] * half->v[i] - half->v[i + 1] * half->v[i + 1];
        int    n   = res->n_half;

        res->phi_half [n] = phi;
        res->omega_avg[n] = 2.0 * phi / time;
        res->alpha    [n] = dv2 / (4.0 * phi);
        res->beta     [n] = dv2 / (16.0 * (e_h + (m - 1.0) * k_h));
        res->gamma    [n] = dv2 / (8.0 * (sin(phi) - phi * cos(phi)));
        res->n_half++;

        half->valid[i] = true;
        half->time [i] = time;
        half->phi  [i] = phi;
    }
}

// полные периоды: складываем соседние валидные полупериоды
static void CalcFullPeriods (const half_t* half, double t0, run_result_t* res)
{
    assert(half);
    assert(res);

    double num_fit          = 0.0;
    double den_fit          = 0.0;
    double k_full[MAX_ROWS] = {};

    for (int i = 0; i < half->count - 2; i++)
    {
        if (!half->valid[i] || !half->valid[i + 1]) continue;

        double t_full  = half->time[i] + half->time[i + 1];
        double phi_rad = 0.5 * (half->phi[i] + half->phi[i + 1]);
        double phi_deg = phi_rad * 180.0 / M_PI;

        double s = sin(0.5 * phi_rad);
        double k = 0.0;
        EllipkeAgm(s * s, &k, nullptr);

        int n = res->n_full;

        res->phi_rad[n] = phi_rad;
        res->phi_deg[n] = phi_deg;
        res->t_exp  [n] = t_full;
        res->t_theor[n] = PeriodByT0(t0, k);
        k_full[n]       = k;
        res->n_full++;

        if (phi_deg > 20.0) // МНК-подгонка эффективного T0
        {
            double ratio = (2.0 / M_PI) * k;
            num_fit += t_full * ratio;
            den_fit += ratio * ratio;
        }
    }

    res->t0_fit = (den_fit > 0.0) ? (num_fit / den_fit) : t0;

    for (int i = 0; i < res->n_full; i++)
        res->t_theor_fit[i] = PeriodByT0(res->t0_fit, k_full[i]);
}

// обрабатывается только первый (самый длинный) пуск в файле
void ProcessRun (const elp_data_t* data, run_result_t* res)
{
    assert(data);
    assert(res);

    memset(res, 0, sizeof(*res));

    half_t half = {};

    CalcVelocity   (data, &half);
    CalcHalfPeriods(&half, res);
    CalcFullPeriods(&half, data->t0, res);
}

// медианы beta и alpha в рабочей области (omega_avg > 1.0 рад/с)
void GetMedians (const run_result_t* res, double* beta_med, double* alpha_med)
{
    assert(res);
    assert(beta_med);
    assert(alpha_med);

    double beta [MAX_ROWS] = {};
    double alpha[MAX_ROWS] = {};
    int    count           = 0;

    for (int i = 0; i < res->n_half; i++)
    {
        if (res->omega_avg[i] <= 1.0) continue;

        beta [count] = res->beta [i];
        alpha[count] = res->alpha[i];
        count++;
    }

    *beta_med  = CalcMedian(beta,  count);
    *alpha_med = CalcMedian(alpha, count);
}

// phi'' + beta*phi' + sin(phi) = 0
static point_t Derivative (point_t point, double beta)
{
    return { point.v, -beta * point.v - sin(point.phi) };
}

static point_t Shift (point_t point, point_t k, double h)
{
    return { point.phi + h * k.phi, point.v + h * k.v };
}

static point_t StepRk4 (point_t point, double beta, double h)
{
    point_t k1 = Derivative(point,                     beta);
    point_t k2 = Derivative(Shift(point, k1, 0.5 * h), beta);
    point_t k3 = Derivative(Shift(point, k2, 0.5 * h), beta);
    point_t k4 = Derivative(Shift(point, k3, h),       beta);

    point.phi += (h / 6.0) * (k1.phi + 2.0 * k2.phi + 2.0 * k3.phi + k4.phi);
    point.v   += (h / 6.0) * (k1.v   + 2.0 * k2.v   + 2.0 * k3.v   + k4.v);

    return point;
}

static err_t DumpTrajectory (double beta, const char* name)
{
    FILE* file = fopen(name, "w");
    if (file == nullptr) return LAB_ERR_FILE;

    point_t point = { 0.0, 1.99 };

    for (int i = 0; i < PHASE_STEPS; i++)
    {
        fprintf(file, "%.6f %.6f\n", point.phi, point.v);
        point = StepRk4(point, beta, PHASE_STEP);
    }

    fclose(file);
    return LAB_OK;
}

static err_t DumpSeparatrix (const char* name)
{
    FILE* file = fopen(name, "w");
    if (file == nullptr) return LAB_ERR_FILE;

    for (int i = 0; i <= SEP_POINTS; i++)
    {
        double phi = -M_PI + (2.0 * M_PI * i) / SEP_POINTS;
        double v   = 2.0 * cos(0.5 * phi);

        fprintf(file, "%.6f %.6f %.6f\n", phi, v, -v);
    }

    fclose(file);
    return LAB_OK;
}

err_t DumpPhase (double beta, const char* traj_name, const char* sep_name)
{
    assert(traj_name);
    assert(sep_name);

    err_t err = DumpTrajectory(beta, traj_name);
    if (err != LAB_OK) return err;

    return DumpSeparatrix(sep_name);
}
