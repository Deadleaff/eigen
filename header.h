#ifndef HEADER_H
#define HEADER_H

#include <stdlib.h>
#include <stdio.h>
#include <time.h>
#include <math.h>
#include <float.h>

/* Ввод матрицы из файла */
int read_matrix_from_file(const char* filename, double* a, int n);

/* Инициализация матрицы по формуле k */
void make_matrix(double* a, int n, int k);

/* Приведение симметричной матрицы к трёхдиагональному виду */
void to_tridiagonal_rotations(double* a, double* d, double* e, int n);

/* Число перемен знака */
int count_sign_changes(const double* d, const double* e, int n, double lambda);

/* Бисекция */
int bisection_all(const double* d, const double* e, int n, double* lambda, double eps, int* its);

/* Вывод матрицы и вектора */
void print_matrix(const double* a, int rows, int cols, int m);
void print_vector(const double* x, int n, int m);

/* Невязки */
void compute_residuals(const double* a_orig, int n, const double* lambda, double* res1, double* res2);

#endif