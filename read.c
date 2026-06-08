#include "read.h"
#include <stdio.h>
#include <stdlib.h>

double* load_array(const char *filename, size_t *out_size) {
    *out_size = 0;

    FILE *f = fopen(filename, "r");
    if (!f) {
        perror("Failed to open file");
        return NULL;
    }

    size_t capacity = 1024;
    double *data = (double *)malloc(capacity * sizeof(double));
    if (!data) {
        fprintf(stderr, "Memory allocation error\n");
        fclose(f);
        return NULL;
    }

    size_t count = 0;
    while (1) {
        double value;
        int res = fscanf(f, "%lf", &value);

        if (res == 1) {
            if (count == capacity) {
                capacity *= 2;
                double *tmp = (double *)realloc(data, capacity * sizeof(double));
                if (!tmp) {
                    fprintf(stderr, "Memory reallocation error\n");
                    free(data);
                    fclose(f);
                    return NULL;
                }
                data = tmp;
            }
            data[count++] = value;
        }
        else if (res == EOF) {
            break;
        }
        else {
            // пропускаем странные строки
            int c;
            do {
                c = fgetc(f);
            } while (c != '\n' && c != EOF);
        }
    }

    fclose(f);

    if (count == 0) {
        free(data);
        fprintf(stderr, "File is empty or contains no numbers\n");
        return NULL;
    }

    *out_size = count;
    return data;
}
