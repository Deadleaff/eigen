#ifndef HEADER_H
#define HEADER_H

#include <stdlib.h>
#include <stdio.h>
#include <time.h>
#include <math.h>
#include <stdbool.h>

/* Ввод матрицы из файла — matrix_io.c */
int read_matrix_from_file(const char* filename, double* a, int n);

/* Инициализация матрицы по формуле k — matrix_io.c */
void make_matrix(double* a, int n, int k);

/* Приведение симметричной матрицы к трёхдиагональному виду
   методом вращений (§14.2) — algorithm.c */
void to_tridiagonal_rotations(double* a, double* d, double* e, int n);

/* Число перемен знака в последовательности главных миноров
   трёхдиагональной матрицы T - lambda*I по рекуррентным формулам (§6.4.2) */
int count_sign_changes(const double* d, const double* e, int n, double lambda);

/* Метод бисекции для всех собственных значений (§6.3).
   its — сюда записывается суммарное число итераций. */
int bisection_all(const double* d, const double* e, int n, double* lambda,
                  double eps, int* its);

/* Вывод матрицы (не более m строк и m столбцов) — output.c */
void print_matrix(const double* a, int rows, int cols, int m);

/* Вывод вектора (не более m элементов) — output.c */
void print_vector(const double* x, int n, int m);

/* Невязки в инвариантах — output.c */
void compute_residuals(const double* a_orig, int n, const double* lambda,
                       double* res1, double* res2);

#endif
