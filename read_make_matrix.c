#include "header.h"

static int max_int(int i, int j) { return (i > j) ? i : j; }

int read_matrix_from_file(const char* filename, double* a, int n) {
    FILE* f = fopen(filename, "r");
    if (f == NULL) {
        printf("Ошибка: не удалось открыть файл %s\n", filename);
        return 1;
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (fscanf(f, "%lf", &a[i * n + j]) != 1) {
                printf("Ошибка: недостаточно данных или неверный формат "
                       "в файле %s (строка %d, столбец %d)\n",
                       filename, i + 1, j + 1);
                fclose(f);
                return 1;
            }
        }
    }
    fclose(f);
    return 0;
}

void make_matrix(double* a, int n, int k) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double val = 0.0;
            switch (k) {
                case 1:
                    val = (double)(n - max_int(i + 1, j + 1) + 1);
                    break;
                case 2:
                    if (i == j) val = 2.0;
                    else if (abs(i - j) == 1) val = -1.0;
                    else val = 0.0;
                    break;
                case 3:
                    if (i == j && i + 1 < n) val = 1.0;
                    else if (j == n - 1) val = (double)(i + 1);
                    else if (i == n - 1) val = (double)(j + 1);
                    else val = 0.0;
                    break;
                case 4:
                    val = 1.0 / (double)(i + 1 + j + 1 - 1);
                    break;
                default:
                    val = 0.0;
            }
            a[i * n + j] = val;
        }
    }
}

void print_matrix(const double* a, int rows, int cols, int m) {
    int r = (rows < m) ? rows : m;
    int c = (cols < m) ? cols : m;
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < c; j++) {
            printf(" %10.3e", a[i * cols + j]);
        }
        printf("\n");
    }
}
  
void print_vector(const double* x, int n, int m) {
    int c = (n < m) ? n : m;
    for (int j = 0; j < c; j++) {
        printf(" %10.3e", x[j]);
    }
    printf("\n");
}
