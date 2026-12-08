#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include "header.h"

int main(int argc, char* argv[]) {
    int ret = -1;
    int  n, m, k, its, its1;
    double eps, res1, res2, t1, t2;
    double *a, *a_orig, *d, *e, *lambda;
    const char* filename;
    char* endptr;
    clock_t start, end;

    n = 0; m = 0; eps = 0.0; k = 0; filename = NULL;
    res1 = 0.0; res2 = 0.0; t1 = 0.0; t2 = 0.0;
    its = 0; its1 = 0;

    a = NULL; a_orig = NULL; d = NULL; e = NULL; lambda = NULL;

    if (argc < 5) {
        printf("Использование: %s n m eps k [filename]\n", argv[0]);
        goto cleanup;
    }

    n = (int)strtol(argv[1], &endptr, 10);
    if (*endptr != '\0' || n <= 0) {
        printf("Ошибка: неверный аргумент n\n");
        goto cleanup;
    }

    m = (int)strtol(argv[2], &endptr, 10);
    if (*endptr != '\0' || m <= 0) {
        printf("Ошибка: неверный аргумент m\n");
        goto cleanup;
    }

    eps = strtod(argv[3], &endptr);
    if (*endptr != '\0' || eps <= 0.0) {
        printf("Ошибка: неверный аргумент eps\n");
        goto cleanup;
    }

    k = (int)strtol(argv[4], &endptr, 10);
    if (*endptr != '\0' || k < 0 || k > 4) {
        printf("Ошибка: неверный аргумент k\n");
        goto cleanup;
    }

    if (k == 0) {
        if (argc < 6) {
            printf("Ошибка: при k=0 необходимо указать имя файла\n");
            goto cleanup;
        }
        filename = argv[5];
    }

    a      = (double*)malloc((size_t)n * n * sizeof(double));
    a_orig = (double*)malloc((size_t)n * n * sizeof(double));
    d      = (double*)malloc((size_t)n * sizeof(double));
    e      = (double*)malloc((size_t)(n > 1 ? n - 1 : 1) * sizeof(double));
    lambda = (double*)malloc((size_t)n * sizeof(double));
    
    if (!a || !a_orig || !d || !e || !lambda) {
        printf("Ошибка выделения памяти\n");
        goto cleanup;
    }

    if (k == 0) {
        if (read_matrix_from_file(filename, a, n) != 0) {
            goto cleanup;
        }
    } else {
        make_matrix(a, n, k);
    }

    memcpy(a_orig, a, (size_t)n * n * sizeof(double));

    printf("Исходная матрица:\n");
    print_matrix(a, n, n, m);

    start = clock();
    to_tridiagonal_rotations(a, d, e, n);
    end = clock();
    t1 = (double)(end - start) / CLOCKS_PER_SEC;

    start = clock();
    if (bisection_all(d, e, n, lambda, eps, &its) != 0) {
        printf("Ошибка в методе бисекции\n");
        goto cleanup;
    }
    end = clock();
    t2 = (double)(end - start) / CLOCKS_PER_SEC;

    its1 = (n > 0) ? its / n : 0;

    compute_residuals(a_orig, n, lambda, &res1, &res2);

    printf("Собственные значения:\n");
    print_vector(lambda, n, m);

    printf("%s : Residual1 = %e Residual2 = %e Iterations = %d "
           "Iterations1 = %d Elapsed1 = %.2f Elapsed2 = %.2f\n",
           argv[0], res1, res2, its, its1, t1, t2);

    ret = 0;

cleanup:
    free(a);
    free(a_orig);
    free(d);
    free(e);
    free(lambda);
    return ret;
}
