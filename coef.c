#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifdef _WIN32
    #define popen  _popen
    #define pclose _pclose
#endif

#define MAX_POINTS 1000
#define PI 3.14159265358979323846

#define WAVELENGTH_MM 0.00065

#define INPUT_FILE  "./res_period/periods.txt"
#define OUTPUT_DATA "./res_period/coef_mnk_offset.dat"
#define OUTPUT_PNG  "./res_period/coef_mnk_offset.png"

/* Диапазон поиска смещения нуля, угл. сек */
#define OFFSET_MIN_SEC (-30.0)
#define OFFSET_MAX_SEC (30.0)
#define OFFSET_STEP_SEC (0.01)

static double rad_to_arcsec(double rad)
{
    return rad * 180.0 * 3600.0 / PI;
}

static double calc_angle_arcsec(double k_mm_per_px, double period_px)
{
    double d_mm = k_mm_per_px * period_px;
    double arg = WAVELENGTH_MM / (2.0 * d_mm);

    if (d_mm <= 0.0 || arg <= 0.0 || arg > 1.0) {
        return NAN;
    }

    return rad_to_arcsec(0.5 * asin(arg));
}

static double calc_sse(
    double k,
    double offset_sec,
    const double alpha_set_sec[],
    const double period_px[],
    int n
)
{
    double sse = 0.0;

    for (int i = 0; i < n; ++i) {
        double alpha_target = alpha_set_sec[i] + offset_sec;
        double alpha_calc = calc_angle_arcsec(k, period_px[i]);

        if (isnan(alpha_calc) || alpha_target <= 0.0) {
            return INFINITY;
        }

        double err = alpha_calc - alpha_target;
        sse += err * err;
    }

    return sse;
}

/* Для заданного offset ищем лучший k методом золотого сечения */
static double find_best_k_for_offset(
    double offset_sec,
    const double alpha_set_sec[],
    const double period_px[],
    int n
)
{
    double k_min = 0.0005;  /* 0.5 мкм/px */
    double k_max = 0.0100;  /* 10 мкм/px */

    const double gr = (sqrt(5.0) - 1.0) / 2.0;

    double a = k_min;
    double b = k_max;

    double c = b - gr * (b - a);
    double d = a + gr * (b - a);

    double fc = calc_sse(c, offset_sec, alpha_set_sec, period_px, n);
    double fd = calc_sse(d, offset_sec, alpha_set_sec, period_px, n);

    for (int iter = 0; iter < 300; ++iter) {
        if (fabs(b - a) < 1e-15) {
            break;
        }

        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;

            c = b - gr * (b - a);
            fc = calc_sse(c, offset_sec, alpha_set_sec, period_px, n);
        } else {
            a = c;
            c = d;
            fc = fd;

            d = a + gr * (b - a);
            fd = calc_sse(d, offset_sec, alpha_set_sec, period_px, n);
        }
    }

    return 0.5 * (a + b);
}

int main(void)
{
    double alpha_set_sec[MAX_POINTS];
    double period_px[MAX_POINTS];

    int n = 0;

    FILE *fp = fopen(INPUT_FILE, "r");

    if (!fp) {
        perror("Failed to open input file");
        return 1;
    }

    char line[256];

    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#') {
            continue;
        }

        double alpha = 0.0;
        double period = 0.0;

        if (sscanf(line, "%lf %lf", &alpha, &period) != 2) {
            continue;
        }

        /* Точку 0 угл. сек пропускаем */
        if (alpha <= 0.0 || period <= 0.0) {
            continue;
        }

        if (n >= MAX_POINTS) {
            fprintf(stderr, "Too many points\n");
            fclose(fp);
            return 2;
        }

        alpha_set_sec[n] = alpha;
        period_px[n] = period;
        n++;
    }

    fclose(fp);

    if (n < 2) {
        fprintf(stderr, "Not enough valid data points\n");
        return 3;
    }

    double best_k = 0.0;
    double best_offset = 0.0;
    double best_sse = INFINITY;

    for (double offset = OFFSET_MIN_SEC;
         offset <= OFFSET_MAX_SEC;
         offset += OFFSET_STEP_SEC) {

        double k = find_best_k_for_offset(
            offset,
            alpha_set_sec,
            period_px,
            n
        );

        double sse = calc_sse(
            k,
            offset,
            alpha_set_sec,
            period_px,
            n
        );

        if (sse < best_sse) {
            best_sse = sse;
            best_k = k;
            best_offset = offset;
        }
    }

    double rmse = sqrt(best_sse / (double)n);

    printf("Points used: %d\n\n", n);

    printf("Wavelength:\n");
    printf("lambda = %.12f mm\n\n", WAVELENGTH_MM);

    printf("MNK with zero offset:\n");
    printf("k = %.15f mm/px = %.6f um/px\n", best_k, best_k * 1000.0);
    printf("alpha0 = %.6f arcsec\n", best_offset);
    printf("RMSE = %.10f arcsec\n\n", rmse);

    printf("Model:\n");
    printf("alpha_calc = 0.5 * asin(lambda / (2 * k * period_px))\n");
    printf("alpha_calc ~= alpha_set + alpha0\n\n");

    fp = fopen(OUTPUT_DATA, "w");

    if (!fp) {
        perror("Failed to open output data file");
        return 4;
    }

    fprintf(fp, "# alpha_set_sec alpha_corrected_sec period_px alpha_calc_sec error_sec\n");

    double min_x = alpha_set_sec[0] + best_offset;
    double max_x = alpha_set_sec[0] + best_offset;

    for (int i = 0; i < n; ++i) {
        double alpha_corrected = alpha_set_sec[i] + best_offset;
        double alpha_calc = calc_angle_arcsec(best_k, period_px[i]);
        double error = alpha_calc - alpha_corrected;

        if (alpha_corrected < min_x) min_x = alpha_corrected;
        if (alpha_corrected > max_x) max_x = alpha_corrected;

        fprintf(fp, "%.10f %.10f %.10f %.10f %.10f\n",
                alpha_set_sec[i],
                alpha_corrected,
                period_px[i],
                alpha_calc,
                error);
    }

    fclose(fp);

    FILE *gp = popen("gnuplot", "w");

    if (!gp) {
        fprintf(stderr, "Could not start gnuplot\n");
        return 5;
    }

    double margin = 0.1 * (max_x - min_x);

    if (margin < 10.0) {
        margin = 10.0;
    }

    double axis_min = min_x - margin;
    double axis_max = max_x + margin;

    if (axis_min < 0.0) {
        axis_min = 0.0;
    }

    fprintf(gp, "set terminal pngcairo size 1400,900 enhanced font 'Times New Roman,18'\n");
    fprintf(gp, "set output '%s'\n", OUTPUT_PNG);

    fprintf(gp, "set title 'Расчёт угла с учётом смещения нуля'\n");
    fprintf(gp, "set xlabel 'Заданный угол с поправкой на смещение, угл. сек'\n");
    fprintf(gp, "set ylabel 'Рассчитанный угол, угл. сек'\n");

    fprintf(gp, "set grid\n");
    fprintf(gp, "set key left top\n");
    fprintf(gp, "set size square\n");

    fprintf(gp, "set xrange [%.10f:%.10f]\n", axis_min, axis_max);
    fprintf(gp, "set yrange [%.10f:%.10f]\n", axis_min, axis_max);

    fprintf(gp,
            "plot "
            "x with lines lw 2 dt 2 title 'Идеал y = x', "
            "'%s' using 2:4 with linespoints lw 3 pt 7 ps 1.3 "
            "title 'Рассчитанные углы'\n",
            OUTPUT_DATA);

    fflush(gp);
    pclose(gp);

    printf("Data saved to: %s\n", OUTPUT_DATA);
    printf("Graph saved to: %s\n", OUTPUT_PNG);

    return 0;
}