#include "trim.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static float *copy_segment(const float *y,
                           size_t from,
                           size_t to,
                           size_t *out_size,
                           size_t *out_offset)
{
    if (!y || to <= from) {
        if (out_size) *out_size = 0;
        if (out_offset) *out_offset = 0;
        return NULL;
    }

    size_t len = to - from; // [от, до)

    float *res = (float *)malloc(len * sizeof(float));
    if (!res) {
        fprintf(stderr, "trim_array: memory allocation error\n");
        if (out_size) *out_size = 0;
        if (out_offset) *out_offset = 0;
        return NULL;
    }

    memcpy(res, y + from, len * sizeof(float));

    if (out_size) *out_size = len;
    if (out_offset) *out_offset = from;

    return res;
}

float *trim_array(const float *y,
                  size_t n,
                  size_t *out_size,
                  size_t *out_offset)
{
    if (out_size) *out_size = 0;
    if (out_offset) *out_offset = 0;

    if (!y || n == 0) {
        fprintf(stderr, "trim_array: empty input\n");
        return NULL;
    }

    size_t i;

    int window = 31;          // окно локального размаха
    int smooth_window = 21;   // окно сглаживания
    size_t min_run = 20;      // минимальная длина устойчивой зоны

    if (window > (int)n) window = (int)n;
    if (window < 5) window = 5;
    if ((window % 2) == 0) window++;

    if (smooth_window > (int)n) smooth_window = (int)n;
    if (smooth_window < 3) smooth_window = 3;
    if ((smooth_window % 2) == 0) smooth_window++;

    float *range = (float *)malloc(n * sizeof(float));
    float *range_smooth = (float *)malloc(n * sizeof(float));

    if (!range || !range_smooth) {
        fprintf(stderr, "trim_array: memory allocation error\n");
        free(range);
        free(range_smooth);
        return NULL;
    }

    // локальный размах: mx - mn в окне
    for (i = 0; i < n; ++i) {
        int half = window / 2;
        int i0 = (int)i - half;
        int i1 = (int)i + half;

        if (i0 < 0) i0 = 0;
        if (i1 >= (int)n) i1 = (int)n - 1;

        float ymin = y[i0];
        float ymax = y[i0];

        for (int k = i0 + 1; k <= i1; ++k) {
            if (y[k] < ymin) ymin = y[k];
            if (y[k] > ymax) ymax = y[k];
        }

        range[i] = ymax - ymin;
    }

    // сглаживание локального размаха
    for (i = 0; i < n; ++i) {
        int half = smooth_window / 2;
        int i0 = (int)i - half;
        int i1 = (int)i + half;

        if (i0 < 0) i0 = 0;
        if (i1 >= (int)n) i1 = (int)n - 1;

        float sum = 0.0f;
        int count = 0;

        for (int k = i0; k <= i1; ++k) {
            sum += range[k];
            ++count;
        }

        range_smooth[i] = (count > 0) ? sum / (float)count : 0.0f;
    }

    // максимум сглаженного локального размаха
    float max_range = 0.0f;

    for (i = 0; i < n; ++i) {
        if (range_smooth[i] > max_range) {
            max_range = range_smooth[i];
        }
    }

    if (max_range <= 0.0f) {
        free(range);
        free(range_smooth);
        return copy_segment(y, 0, n, out_size, out_offset);
    }

    // порог
    float threshold = 0.35f * max_range;

    size_t left = 0;
    size_t right = n - 1;
    int found_left = 0;
    int found_right = 0;

    // ищем первую длинную последовательность выше порога
    for (i = 0; i + min_run <= n; ++i) {
        int ok = 1;

        for (size_t j = 0; j < min_run; ++j) {
            if (range_smooth[i + j] < threshold) {
                ok = 0;
                break;
            }
        }

        if (ok) {
            left = i;
            found_left = 1;
            break;
        }
    }

    // ищем последнюю длинную последовательность выше порога
    for (i = n - min_run;; --i) {
        int ok = 1;

        for (size_t j = 0; j < min_run; ++j) {
            if (range_smooth[i + j] < threshold) {
                ok = 0;
                break;
            }
        }

        if (ok) {
            right = i + min_run - 1;
            found_right = 1;
            break;
        }

        if (i == 0) {
            break;
        }
    }

    free(range);
    free(range_smooth);

    if (!found_left || !found_right || right <= left) {
        return copy_segment(y, 0, n, out_size, out_offset);
    }

    // запас по краям
    size_t pad = (size_t)(window / 2);

    if (left > pad) {
        left -= pad;
    } else {
        left = 0;
    }

    if (right + pad < n) {
        right += pad;
    } else {
        right = n - 1;
    }

    return copy_segment(y, left, right + 1, out_size, out_offset);
}