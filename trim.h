#ifndef TRIM_H
#define TRIM_H

#include <stddef.h>

float *trim_array(const float *y,
                  size_t n,
                  size_t *out_size,
                  size_t *out_offset);

#endif