#include "filter.h"
#include "trim.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

#ifndef FILTER_PI
#define FILTER_PI 3.14159265358979323846f
#endif

#define FILTER_OK                 0
#define FILTER_ERR_BAD_ARGS       1
#define FILTER_ERR_NONFINITE      2
#define FILTER_ERR_TRIM           3
#define FILTER_ERR_MEMORY         4
#define FILTER_ERR_TOO_SHORT      5
#define FILTER_ERR_FREQUENCY      6
#define FILTER_ERR_LS             7
#define FILTER_ERR_SMALL_AMP      8

static int is_finite_array(const float *data, size_t n)
{
    if (!data) return 0;

    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(data[i])) {
            return 0;
        }
    }

    return 1;
}

static float compute_range(const float *data, size_t n)
{
    if (!data || n == 0) return 0.0f;

    float minv = data[0];
    float maxv = data[0];

    for (size_t i = 1; i < n; ++i) {
        if (data[i] < minv) minv = data[i];
        if (data[i] > maxv) maxv = data[i];
    }

    return maxv - minv;
}

static float compute_mean(const float *data, size_t n)
{
    if (!data || n == 0) return 0.0f;

    float sum = 0.0f;

    for (size_t i = 0; i < n; ++i) {
        sum += data[i];
    }

    return sum / (float)n;
}

static size_t next_power_of_two(size_t x)
{
    size_t p = 1;

    while (p < x) {
        if (p > ((size_t)-1) / 2) {
            return p;
        }
        p *= 2;
    }

    return p;
}

static int cmp_float(const void *a, const void *b)
{
    float fa = *(const float *)a;
    float fb = *(const float *)b;

    if (fa < fb) return -1;
    if (fa > fb) return 1;
    return 0;
}

/* Робастная оценка уровня сигнала через процентиль
 * p = 0.02f -> нижний 2%-процентиль
 * p = 0.98f -> верхний 98%-процентиль */
static int percentile_copy(const float *data, size_t n, float p, float *out)
{
    if (!data || !out || n == 0) {
        return 1;
    }

    if (p < 0.0f) p = 0.0f;
    if (p > 1.0f) p = 1.0f;

    float *tmp = (float *)malloc(n * sizeof(float));
    if (!tmp) {
        return 2;
    }

    memcpy(tmp, data, n * sizeof(float));
    qsort(tmp, n, sizeof(float), cmp_float);

    float pos = p * (float)(n - 1);
    size_t i0 = (size_t)floorf(pos);
    size_t i1 = (size_t)ceilf(pos);

    if (i0 >= n) i0 = n - 1;
    if (i1 >= n) i1 = n - 1;

    float t = pos - (float)i0;
    float value = tmp[i0] * (1.0f - t) + tmp[i1] * t;

    free(tmp);

    if (!isfinite(value)) {
        return 3;
    }

    *out = value;
    return 0;
}

// МНК для прямой y[i]=a + b*i
static int fit_linear_trend(const float *y, size_t n, float *a, float *b)
{
    if (!y || !a || !b || n < 2) {
        return 1;
    }

    float S1 = (float)n;
    float Sx = 0.0f;
    float Sxx = 0.0f;
    float Sy = 0.0f;
    float Sxy = 0.0f;

    for (size_t i = 0; i < n; ++i) {
        float x = (float)i;

        Sx += x;
        Sxx += x * x;
        Sy += y[i];
        Sxy += x * y[i];
    }

    float det = S1 * Sxx - Sx * Sx;

    if (fabsf(det) < 1e-12f) {
        return 2;
    }

    *a = (Sy * Sxx - Sx * Sxy) / det;
    *b = (S1 * Sxy - Sx * Sy) / det;

    return 0;
}

// Гаусс для системы 3x3
static int solve_3x3(float A[3][3], float b[3], float x[3])
{
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        float max_abs = fabsf(A[col][col]);

        for (int row = col + 1; row < 3; ++row) {
            float v = fabsf(A[row][col]);
            if (v > max_abs) {
                max_abs = v;
                pivot = row;
            }
        }

        if (max_abs < 1e-12f) {
            return 1;
        }

        if (pivot != col) {
            for (int k = col; k < 3; ++k) {
                float tmp = A[col][k];
                A[col][k] = A[pivot][k];
                A[pivot][k] = tmp;
            }

            float tmp_b = b[col];
            b[col] = b[pivot];
            b[pivot] = tmp_b;
        }

        float div = A[col][col];

        for (int k = col; k < 3; ++k) {
            A[col][k] /= div;
        }
        b[col] /= div;

        for (int row = 0; row < 3; ++row) {
            if (row == col) continue;

            float factor = A[row][col];

            for (int k = col; k < 3; ++k) {
                A[row][k] -= factor * A[col][k];
            }

            b[row] -= factor * b[col];
        }
    }

    x[0] = b[0];
    x[1] = b[1];
    x[2] = b[2];

    return 0;
}

/* грубая оценка частоты через прямой DFT
 * умножаем на окно Хэнна
 * затем ищем максимум спектральной мощности
 */
static int estimate_omega_dft_peak(const float *y,
                                   size_t n,
                                   float *omega_out,
                                   size_t *nfft_out)
{
    if (!y || !omega_out || !nfft_out || n < 8) {
        return 1;
    }

    size_t nfft = next_power_of_two(8 * n);
    if (nfft < 16) {
        return 2;
    }

    float period_min = 5.0f;
    float period_max = (float)n / 2.5f;

    if (period_max < period_min) {
        period_max = period_min;
    }

    size_t k_min = (size_t)ceilf((float)nfft / period_max);
    size_t k_max = (size_t)floorf((float)nfft / period_min);

    if (k_min < 1) {
        k_min = 1;
    }

    if (k_max >= nfft / 2) {
        k_max = nfft / 2 - 1;
    }

    if (k_min > k_max) {
        return 3;
    }

    float best_power = -FLT_MAX;
    size_t best_k = 0;

    for (size_t k = k_min; k <= k_max; ++k) {
        float re = 0.0f;
        float im = 0.0f;

        for (size_t i = 0; i < n; ++i) {
            float hann = 1.0f;

            if (n > 1) {
                hann = 0.5f * (1.0f - cosf(2.0f * FILTER_PI * (float)i / (float)(n - 1)));
            }

            float v = y[i] * hann;
            float angle = 2.0f * FILTER_PI * (float)k * (float)i / (float)nfft;

            re += v * cosf(angle);
            im -= v * sinf(angle);
        }

        float power = re * re + im * im;

        if (power > best_power) {
            best_power = power;
            best_k = k;
        }
    }

    if (best_k == 0 || best_power <= 0.0f) {
        return 4;
    }

    *omega_out = 2.0f * FILTER_PI * (float)best_k / (float)nfft;
    *nfft_out = nfft;

    return 0;
}

static float quadrature_power(const float *y, size_t n, float omega)
{
    float C = 0.0f;
    float S = 0.0f;

    for (size_t i = 0; i < n; ++i) {
        float angle = omega * (float)i;

        C += y[i] * cosf(angle);
        S += y[i] * sinf(angle);
    }

    return C * C + S * S;
}

// уточнение частоты около omega0
static int refine_omega_quadrature(const float *y,
                                   size_t n,
                                   float omega0,
                                   size_t nfft,
                                   float *omega_out)
{
    if (!y || !omega_out || n < 8 || omega0 <= 0.0f || nfft == 0) {
        return 1;
    }

    const int scan_points = 101;

    float domega = 2.0f * FILTER_PI / (float)nfft;
    float search_left = omega0 - 2.0f * domega;
    float search_right = omega0 + 2.0f * domega;

    if (search_left < 1e-6f) {
        search_left = 1e-6f;
    }

    if (search_right <= search_left) {
        return 2;
    }

    float step = (search_right - search_left) / (float)(scan_points - 1);

    float best_omega = omega0;
    float best_q = -FLT_MAX;

    for (int s = 0; s < scan_points; ++s) {
        float omega = search_left + step * (float)s;
        float q = quadrature_power(y, n, omega);

        if (q > best_q) {
            best_q = q;
            best_omega = omega;
        }
    }

    float omega_m = best_omega - step;
    float omega_c = best_omega;
    float omega_p = best_omega + step;

    if (omega_m < 1e-6f) {
        omega_m = 1e-6f;
    }

    float Qm = quadrature_power(y, n, omega_m);
    float Q0 = quadrature_power(y, n, omega_c);
    float Qp = quadrature_power(y, n, omega_p);

    float denom = Qm - 2.0f * Q0 + Qp;
    float omega = omega_c;

    if (fabsf(denom) > 1e-12f) {
        float delta = 0.5f * (Qm - Qp) / denom;

        if (delta > 1.0f) delta = 1.0f;
        if (delta < -1.0f) delta = -1.0f;

        omega = omega_c + delta * step;
    }

    if (omega <= 0.0f || !isfinite(omega)) {
        return 3;
    }

    *omega_out = omega;
    return 0;
}

//для фикс частоты omega решаем линейную МНК
//x[i] = I0 + B*cos(omega*i) + C*sin(omega*i)

static int fit_sine_fixed_omega(const float *x,
                                size_t n,
                                float omega,
                                float *I0,
                                float *B,
                                float *C)
{
    if (!x || !I0 || !B || !C || n < 3 || omega <= 0.0f) {
        return 1;
    }

    float S1 = (float)n;
    float Sc = 0.0f;
    float Ss = 0.0f;
    float Scc = 0.0f;
    float Sss = 0.0f;
    float Scs = 0.0f;
    float Sy = 0.0f;
    float Syc = 0.0f;
    float Sys = 0.0f;

    for (size_t i = 0; i < n; ++i) {
        float angle = omega * (float)i;
        float c = cosf(angle);
        float s = sinf(angle);
        float y = x[i];

        Sc += c;
        Ss += s;
        Scc += c * c;
        Sss += s * s;
        Scs += c * s;

        Sy += y;
        Syc += y * c;
        Sys += y * s;
    }

    float A[3][3] = {
        { S1,  Sc,  Ss  },
        { Sc,  Scc, Scs },
        { Ss,  Scs, Sss }
    };

    float rhs[3] = { Sy, Syc, Sys };
    float sol[3] = { 0.0f, 0.0f, 0.0f };

    if (solve_3x3(A, rhs, sol) != 0) {
        return 2;
    }

    if (!isfinite(sol[0]) || !isfinite(sol[1]) || !isfinite(sol[2])) {
        return 3;
    }

    *I0 = sol[0];
    *B = sol[1];
    *C = sol[2];

    return 0;
}

int filter(float data[], size_t n)
{
    if (!data || n < 16) {
        return FILTER_ERR_BAD_ARGS;
    }

    if (!is_finite_array(data, n)) {
        return FILTER_ERR_NONFINITE;
    }

    // заполняем массив нулями
    float *result = (float *)calloc(n, sizeof(float));
    if (!result) {
        return FILTER_ERR_MEMORY;
    }

    size_t trim_size = 0;// длина рабочего участка
    size_t trim_offset = 0;// это начало участка

    // автообрезка
    float *trimmed = trim_array(data, n, &trim_size, &trim_offset);
    if (!trimmed) {
        free(result);
        return FILTER_ERR_TRIM;
    }

    if (trim_size < 16 || trim_offset >= n || trim_offset + trim_size > n) {
        free(result);
        free(trimmed);
        return FILTER_ERR_TOO_SHORT;
    }

    size_t left = trim_offset;
    size_t nt = trim_size;

    float local_range = compute_range(trimmed, nt);
    if (local_range <= 0.0f || !isfinite(local_range)) {
        free(result);
        free(trimmed);
        return FILTER_ERR_FREQUENCY;
    }

    // подготовка рабочего сигнала
    float *prepared = (float *)malloc(nt * sizeof(float));
    if (!prepared) {
        free(result);
        free(trimmed);
        return FILTER_ERR_MEMORY;
    }

    memcpy(prepared, trimmed, nt * sizeof(float));

    float mean = compute_mean(prepared, nt);
    for (size_t i = 0; i < nt; ++i) {
        prepared[i] -= mean;
    }

    float trend_a = 0.0f;
    float trend_b = 0.0f;

    if (fit_linear_trend(prepared, nt, &trend_a, &trend_b) == 0) {
        float trend_change = fabsf(trend_b * (float)(nt - 1));

        if (trend_change > 0.10f * local_range) {
            for (size_t i = 0; i < nt; ++i) {
                prepared[i] -= trend_a + trend_b * (float)i;
            }
        }
    }

    // грубая оценка частоты по спектральному пику
    float omega0 = 0.0f;
    size_t nfft = 0;

    if (estimate_omega_dft_peak(prepared, nt, &omega0, &nfft) != 0) {
        free(result);
        free(trimmed);
        free(prepared);
        return FILTER_ERR_FREQUENCY;
    }

    //Локальное уточнение частоты
    float omega = 0.0f;

    if (refine_omega_quadrature(prepared, nt, omega0, nfft, &omega) != 0) {
        free(result);
        free(trimmed);
        free(prepared);
        return FILTER_ERR_FREQUENCY;
    }

    free(prepared);

    // аппроксимация синусоидой
    float I0_ls = 0.0f;
    float B = 0.0f;
    float C = 0.0f;

    // omega берём из спектрально-квадратурной оценки
    if (fit_sine_fixed_omega(trimmed, nt, omega, &I0_ls, &B, &C) != 0) {
        free(result);
        free(trimmed);
        return FILTER_ERR_LS;
    }

    // фазу  из МНК I0 + B*cos + C*sin
    float phase = atan2f(B, C);

    if (!isfinite(phase)) {
        free(result);
        free(trimmed);
        return FILTER_ERR_LS;
    }

    // вертикальный уровень и амплитуду робастно через 2 и 98 процентили
    float p02 = 0.0f;
    float p98 = 0.0f;

    if (percentile_copy(trimmed, nt, 0.02f, &p02) != 0 ||
        percentile_copy(trimmed, nt, 0.98f, &p98) != 0) {
        free(result);
        free(trimmed);
        return FILTER_ERR_LS;
    }

    float I0 = 0.5f * (p98 + p02);
    float amplitude = 0.5f * (p98 - p02);

    if (!isfinite(I0) || !isfinite(amplitude) ||
        amplitude < 1e-6f * local_range) {
        free(result);
        free(trimmed);
        return FILTER_ERR_SMALL_AMP;
    }

    // идеальная синусоида
    for (size_t i = 0; i < nt; ++i) {
        float fitted = I0 + amplitude * sinf(omega * (float)i + phase);
        result[left + i] = fitted;
    }

    printf("omega from filter %f\n", omega);

    // меняем исходный массив
    memcpy(data, result, n * sizeof(float));

    free(result);
    free(trimmed);

    return FILTER_OK;
}