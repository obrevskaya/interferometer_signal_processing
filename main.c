#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <math.h>
#include <float.h>

#include "read.h"
#include "trim.h"
#include "filter.h"

#ifdef _WIN32
    #include <direct.h>
    #define popen  _popen
    #define pclose _pclose
#else
    #include <sys/stat.h>
    #include <sys/types.h>
#endif

#ifndef MAIN_PI
#define MAIN_PI 3.14159265358979323846f
#endif

/* ------------------------------------------------------------ */
/* Создание директории                                          */
/* ------------------------------------------------------------ */
static int ensure_dir(const char *path)
{
    if (!path) {
        return 1;
    }

#ifdef _WIN32
    if (_mkdir(path) == 0) {
        return 0;
    }
#else
    if (mkdir(path, 0777) == 0) {
        return 0;
    }
#endif

    if (errno == EEXIST) {
        return 0;
    }

    perror(path);
    return 2;
}

/* ------------------------------------------------------------ */
/* Вспомогательные функции для оценки периода                   */
/* ------------------------------------------------------------ */
static float compute_mean_main(const float *data, size_t n)
{
    float sum = 0.0f;

    for (size_t i = 0; i < n; ++i) {
        sum += data[i];
    }

    return sum / (float)n;
}

static float compute_range_main(const float *data, size_t n)
{
    float minv = data[0];
    float maxv = data[0];

    for (size_t i = 1; i < n; ++i) {
        if (data[i] < minv) minv = data[i];
        if (data[i] > maxv) maxv = data[i];
    }

    return maxv - minv;
}

static size_t next_power_of_two_main(size_t x)
{
    size_t p = 1;

    while (p < x) {
        p *= 2;
    }

    return p;
}

/* МНК для прямой y = a + b*i */
static int fit_linear_trend_main(const float *y, size_t n, float *a, float *b)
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

/* Грубая оценка omega через ДПФ с окном Хэнна */
static int estimate_omega_dft_peak_main(const float *y,
                                        size_t n,
                                        float *omega_out,
                                        size_t *nfft_out)
{
    if (!y || !omega_out || !nfft_out || n < 8) {
        return 1;
    }

    size_t nfft = next_power_of_two_main(8 * n);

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
        return 2;
    }

    float best_power = -FLT_MAX;
    size_t best_k = 0;

    for (size_t k = k_min; k <= k_max; ++k) {
        float re = 0.0f;
        float im = 0.0f;

        for (size_t i = 0; i < n; ++i) {
            float hann = 1.0f;

            if (n > 1) {
                hann = 0.5f * (1.0f - cosf(2.0f * MAIN_PI * (float)i / (float)(n - 1)));
            }

            float v = y[i] * hann;
            float angle = 2.0f * MAIN_PI * (float)k * (float)i / (float)nfft;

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
        return 3;
    }

    *omega_out = 2.0f * MAIN_PI * (float)best_k / (float)nfft;
    *nfft_out = nfft;

    return 0;
}

static float quadrature_power_main(const float *y, size_t n, float omega)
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

/* Локальное уточнение omega */
static int refine_omega_quadrature_main(const float *y,
                                        size_t n,
                                        float omega0,
                                        size_t nfft,
                                        float *omega_out)
{
    if (!y || !omega_out || n < 8 || omega0 <= 0.0f || nfft == 0) {
        return 1;
    }

    const int scan_points = 101;

    float domega = 2.0f * MAIN_PI / (float)nfft;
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
        float q = quadrature_power_main(y, n, omega);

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

    float Qm = quadrature_power_main(y, n, omega_m);
    float Q0 = quadrature_power_main(y, n, omega_c);
    float Qp = quadrature_power_main(y, n, omega_p);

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
    printf("omega from main %f\n", omega);
    return 0;
}

/* Оценка периода в пикселях по обрезанному сигналу */
static int estimate_period_px(const float *trimmed,
                              size_t n,
                              float *period_px)
{
    if (!trimmed || !period_px || n < 16) {
        return 1;
    }

    float local_range = compute_range_main(trimmed, n);

    if (local_range <= 0.0f || !isfinite(local_range)) {
        return 2;
    }

    float *prepared = (float *)malloc(n * sizeof(float));
    if (!prepared) {
        return 3;
    }

    memcpy(prepared, trimmed, n * sizeof(float));

    float mean = compute_mean_main(prepared, n);

    for (size_t i = 0; i < n; ++i) {
        prepared[i] -= mean;
    }

    float trend_a = 0.0f;
    float trend_b = 0.0f;

    if (fit_linear_trend_main(prepared, n, &trend_a, &trend_b) == 0) {
        float trend_change = fabsf(trend_b * (float)(n - 1));

        if (trend_change > 0.10f * local_range) {
            for (size_t i = 0; i < n; ++i) {
                prepared[i] -= trend_a + trend_b * (float)i;
            }
        }
    }

    float omega0 = 0.0f;
    size_t nfft = 0;

    if (estimate_omega_dft_peak_main(prepared, n, &omega0, &nfft) != 0) {
        free(prepared);
        return 4;
    }

    float omega = 0.0f;

    if (refine_omega_quadrature_main(prepared, n, omega0, nfft, &omega) != 0) {
        free(prepared);
        return 5;
    }

    free(prepared);

    if (omega <= 0.0f || !isfinite(omega)) {
        return 6;
    }

    *period_px = 2.0f * MAIN_PI / omega;

    return 0;
}

/* ------------------------------------------------------------ */
/* Сохранение данных для графика обрезки                        */
/* ------------------------------------------------------------ */
static int save_trim_plot_data(const char *filename,
                               const float *data,
                               size_t n,
                               size_t left,
                               size_t right)
{
    if (!filename || !data || n == 0) {
        return 1;
    }

    FILE *fp = fopen(filename, "w");
    if (!fp) {
        perror("save_trim_plot_data fopen");
        return 2;
    }

    for (size_t i = 0; i < n; ++i) {
        if (i >= left && i <= right) {
            fprintf(fp, "%zu %.9g %.9g\n", i, data[i], data[i]);
        } else {
            fprintf(fp, "%zu %.9g NaN\n", i, data[i]);
        }
    }

    fclose(fp);
    return 0;
}

/* ------------------------------------------------------------ */
/* Сохранение данных для графика filter                         */
/* ------------------------------------------------------------ */
static int save_filter_plot_data(const char *filename,
                                 const float *original,
                                 const float *filtered,
                                 size_t n)
{
    if (!filename || !original || !filtered || n == 0) {
        return 1;
    }

    FILE *fp = fopen(filename, "w");
    if (!fp) {
        perror("save_filter_plot_data fopen");
        return 2;
    }

    for (size_t i = 0; i < n; ++i) {
        fprintf(fp, "%zu %.9g %.9g\n", i, original[i], filtered[i]);
    }

    fclose(fp);
    return 0;
}

/* ------------------------------------------------------------ */
/* Построение PNG-графика обрезки                               */
/* ------------------------------------------------------------ */
static int plot_trim_png(const char *datafile,
                         const char *pngfile,
                         int angle,
                         size_t left,
                         size_t right)
{
    if (!datafile || !pngfile) {
        return 1;
    }

    FILE *gp = popen("gnuplot", "w");
    if (!gp) {
        fprintf(stderr, "Could not start gnuplot for trim plot\n");
        return 2;
    }

    fprintf(gp, "set terminal pngcairo size 1400,900 enhanced font 'Arial,16'\n");
    fprintf(gp, "set output '%s'\n", pngfile);
    fprintf(gp, "set title 'Trim result, angle %03d'\n", angle);
    fprintf(gp, "set xlabel 'Sample index'\n");
    fprintf(gp, "set ylabel 'Amplitude'\n");
    fprintf(gp, "set grid\n");
    fprintf(gp, "set key bottom center horizontal font ',12' opaque\n");
    fprintf(gp, "set lmargin 10\n");
    fprintf(gp, "set rmargin 4\n");
    fprintf(gp, "set tmargin 3\n");
    fprintf(gp, "set bmargin 5\n");

    fprintf(gp,
            "set arrow 1 from %zu, graph 0 to %zu, graph 1 "
            "nohead lw 2 lc rgb 'red'\n",
            left, left);

    fprintf(gp,
            "set arrow 2 from %zu, graph 0 to %zu, graph 1 "
            "nohead lw 2 lc rgb 'red'\n",
            right, right);

    fprintf(gp,
            "plot '%s' using 1:2 with lines lw 2 lc rgb 'blue' title 'Original', "
            "'%s' using 1:3 with lines lw 2 lc rgb 'magenta' title 'Trimmed segment'\n",
            datafile, datafile);

    fflush(gp);
    pclose(gp);

    return 0;
}

/* ------------------------------------------------------------ */
/* Построение PNG-графика original + sine                       */
/* ------------------------------------------------------------ */
static int plot_filter_png(const char *datafile,
                           const char *pngfile,
                           int angle)
{
    if (!datafile || !pngfile) {
        return 1;
    }

    FILE *gp = popen("gnuplot", "w");
    if (!gp) {
        fprintf(stderr, "Could not start gnuplot for filter plot\n");
        return 2;
    }

    fprintf(gp, "set terminal pngcairo size 1400,900 enhanced font 'Arial,16'\n");
    fprintf(gp, "set output '%s'\n", pngfile);
    fprintf(gp, "set title 'Original signal and fitted sine, angle %03d'\n", angle);
    fprintf(gp, "set xlabel 'Sample index'\n");
    fprintf(gp, "set ylabel 'Amplitude'\n");
    fprintf(gp, "set grid\n");
    fprintf(gp, "set key bottom center horizontal font ',12' opaque\n");
    fprintf(gp, "set lmargin 10\n");
    fprintf(gp, "set rmargin 4\n");
    fprintf(gp, "set tmargin 3\n");
    fprintf(gp, "set bmargin 5\n");

    fprintf(gp,
            "plot '%s' using 1:2 with lines lw 2 lc rgb 'blue' title 'Original', "
            "'%s' using 1:3 with lines lw 3 lc rgb 'red' title 'Sine'\n",
            datafile, datafile);

    fflush(gp);
    pclose(gp);

    return 0;
}

/* ------------------------------------------------------------ */
/* Обработка одного измерения: angle и repeat                   */
/* Например: 030(0).array, 030(1).array ...                    */
/* ------------------------------------------------------------ */
static int process_one_measurement(int angle, int repeat, float *period_out)
{
    char input_file[256];
    char trim_dat[256];
    char trim_png[256];
    char filt_dat[256];
    char filt_png[256];

    snprintf(input_file, sizeof(input_file), "./data/%03d(%d).array", angle, repeat);

    snprintf(trim_dat, sizeof(trim_dat),
             "./res_trim/%03d_%d_trim.dat", angle, repeat);

    snprintf(trim_png, sizeof(trim_png),
             "./res_trim/%03d_%d_trim.png", angle, repeat);

    snprintf(filt_dat, sizeof(filt_dat),
             "./res/%03d_%d_filter.dat", angle, repeat);

    snprintf(filt_png, sizeof(filt_png),
             "./res/%03d_%d_filter.png", angle, repeat);

    size_t n = 0;
    double *raw = load_array(input_file, &n);

    if (!raw) {
        fprintf(stderr, "Warning: failed to load %s\n", input_file);
        return 1;
    }

    if (n == 0) {
        fprintf(stderr, "Warning: empty file %s\n", input_file);
        free(raw);
        return 2;
    }

    float *original = (float *)malloc(n * sizeof(float));
    float *filtered = (float *)malloc(n * sizeof(float));

    if (!original || !filtered) {
        fprintf(stderr, "Memory allocation error for %s\n", input_file);
        free(raw);
        free(original);
        free(filtered);
        return 3;
    }

    for (size_t i = 0; i < n; ++i) {
        original[i] = (float)raw[i];
        filtered[i] = (float)raw[i];
    }

    free(raw);

    /* ---------- trim ---------- */
    size_t trim_size = 0;
    size_t trim_offset = 0;

    float *trimmed = trim_array(original, n, &trim_size, &trim_offset);

    if (!trimmed) {
        fprintf(stderr, "trim_array() failed for %s\n", input_file);
        free(original);
        free(filtered);
        return 4;
    }

    size_t left = trim_offset;
    size_t right = trim_offset + trim_size - 1;

    /* ---------- period ---------- */
    float period_px = 0.0f;

    if (estimate_period_px(trimmed, trim_size, &period_px) != 0) {
        fprintf(stderr, "Warning: failed to estimate period for %s\n", input_file);
        free(trimmed);
        free(original);
        free(filtered);
        return 5;
    }

    if (period_out) {
        *period_out = period_px;
    }

    if (save_trim_plot_data(trim_dat, original, n, left, right) != 0) {
        fprintf(stderr, "Failed to save trim plot data for %s\n", input_file);
        free(trimmed);
        free(original);
        free(filtered);
        return 6;
    }

    if (plot_trim_png(trim_dat, trim_png, angle, left, right) != 0) {
        fprintf(stderr, "Failed to plot trim graph for %s\n", input_file);
        free(trimmed);
        free(original);
        free(filtered);
        return 7;
    }

    free(trimmed);

    /* ---------- filter ---------- */
    if (filter(filtered, n) != 0) {
        fprintf(stderr, "filter() failed for %s\n", input_file);
        free(original);
        free(filtered);
        return 8;
    }

    if (save_filter_plot_data(filt_dat, original, filtered, n) != 0) {
        fprintf(stderr, "Failed to save filter plot data for %s\n", input_file);
        free(original);
        free(filtered);
        return 9;
    }

    if (plot_filter_png(filt_dat, filt_png, angle) != 0) {
        fprintf(stderr, "Failed to plot filter graph for %s\n", input_file);
        free(original);
        free(filtered);
        return 10;
    }

    printf("Processed: %s\n", input_file);
    printf("  period     -> %.6f px\n", period_px);
    printf("  trim plot  -> %s\n", trim_png);
    printf("  filter plot-> %s\n", filt_png);

    free(original);
    free(filtered);

    return 0;
}

/* ------------------------------------------------------------ */
/* Обработка одного угла: 5 повторных измерений                 */
/* ------------------------------------------------------------ */
static int process_one_angle(int angle, FILE *period_file)
{
    float sum_period = 0.0f;
    int valid_count = 0;

    printf("\nAngle %03d\n", angle);

    for (int repeat = 0; repeat < 5; ++repeat) {
        float period_px = 0.0f;

        int rc = process_one_measurement(angle, repeat, &period_px);

        if (rc != 0) {
            fprintf(stderr,
                    "Warning: failed measurement angle %03d repeat %d\n",
                    angle, repeat);
            continue;
        }

        sum_period += period_px;
        valid_count++;
    }

    if (valid_count == 0) {
        fprintf(stderr, "No valid measurements for angle %03d\n", angle);
        return 1;
    }

    float mean_period = sum_period / (float)valid_count;

    fprintf(period_file, "%d %.6f\n", angle, mean_period);
    fflush(period_file);

    printf("Mean period for angle %03d = %.6f px, measurements = %d\n",
           angle, mean_period, valid_count);

    return 0;
}

/* ------------------------------------------------------------ */
/* main                                                         */
/* ------------------------------------------------------------ */
int main(void)
{
    if (ensure_dir("./res_trim") != 0) {
        fprintf(stderr, "Failed to create/open directory ./res_trim\n");
        return 1;
    }

    if (ensure_dir("./res") != 0) {
        fprintf(stderr, "Failed to create/open directory ./res\n");
        return 2;
    }

    if (ensure_dir("./res_period") != 0) {
        fprintf(stderr, "Failed to create/open directory ./res_period\n");
        return 3;
    }

    FILE *period_file = fopen("./res_period/periods.txt", "w");

    if (!period_file) {
        perror("Failed to open ./res_period/periods.txt");
        return 4;
    }

    fprintf(period_file, "# angle mean_period_px\n");

    int failed = 0;

    for (int angle = 30; angle <= 270; angle += 30) {
        int rc = process_one_angle(angle, period_file);

        if (rc != 0) {
            failed++;
        }
    }

    fclose(period_file);

    if (failed > 0) {
        printf("\nDone with %d failed angle(s).\n", failed);
        return 5;
    }

    printf("\nAll files processed successfully.\n");
    printf("Mean periods saved to ./res_period/periods.txt\n");

    return 0;
}