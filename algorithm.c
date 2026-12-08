#include "header.h"
#include <float.h>          /* DBL_EPSILON */


/*
 * Приведение симметричной матрицы A (n x n) к трёхдиагональному виду
 * методом вращений (Гивенса). На выходе:
 *   d[0..n-1] — диагональные элементы трёхдиагональной матрицы,
 *   e[0..n-2] — поддиагональные элементы (e[i] = T[i+1][i] = T[i][i+1]).
 * Матрица a разрушается.
 */
void to_tridiagonal_rotations(double* a, double* d, double* e, int n) {
    for (int j = 0; j < n - 2; j++) {
        /* масштаб столбца j: max |a[i][j]| для i = j+1..n-1 */
        double col_scale = 0.0;
        for (int i = j + 1; i < n; i++) {
            double v = fabs(a[i * n + j]);
            if (v > col_scale) col_scale = v;
        }
        if (col_scale == 0.0) continue;

        double tol = DBL_EPSILON * col_scale * (double)n;

        for (int i = j + 2; i < n; i++) {
            double ap = a[(j + 1) * n + j];
            double aq = a[i * n + j];

            if (fabs(aq) <= tol) {
                a[i * n + j] = 0.0;
                a[j * n + i] = 0.0;
                continue;
            }

            /* устойчивые c, s (формула Гивенса) */
            double r = sqrt(ap * ap + aq * aq);
            double c = ap / r;
            double s = aq / r;

            for (int k = j; k < n; k++) {
                double ak1 = a[(j + 1) * n + k];
                double ak2 = a[i * n + k];
                a[(j + 1) * n + k] = c * ak1 + s * ak2;
                a[i * n + k]       = -s * ak1 + c * ak2;
            }
            for (int k = j; k < n; k++) {
                double ak1 = a[k * n + (j + 1)];
                double ak2 = a[k * n + i];
                a[k * n + (j + 1)] = c * ak1 + s * ak2;
                a[k * n + i]       = -s * ak1 + c * ak2;
            }

            a[i * n + j] = 0.0;
            a[j * n + i] = 0.0;
        }
    }

    for (int i = 0; i < n; i++)     d[i] = a[i * n + i];
    for (int i = 0; i < n - 1; i++) e[i] = a[(i + 1) * n + i];
}

/*
 * Число перемен знака в последовательности главных миноров
 * трёхдиагональной матрицы T - lambda*I по рекуррентным формулам (§6.4.2):
 *   p_0 = 1
 *   p_1 = d[0] - lambda
 *   p_i = (d[i-1] - lambda) * p_{i-1} - e[i-2]^2 * p_{i-2},  i = 2..n
 * Нулевые p_i обрабатываются как совпадающие со знаком предыдущего элемента.
 */
int count_sign_changes(const double* d, const double* e, int n, double lambda) {
    if (n == 0) return 0;

    const double eps_mash = DBL_EPSILON;

    double max_a = 0.0;
    for (int i = 0; i < n; i++) {
        double v = fabs(d[i] - lambda);
        if (v > max_a) max_a = v;
    }
    double max_b = 0.0;
    for (int i = 0; i < n - 1; i++) {
        double v = fabs(e[i]);
        if (v > max_b) max_b = v;
    }
    double mx = (max_a > max_b) ? max_a : max_b;
    if (mx == 0.0) return 0;

    double alpha = 4.0 * mx;
    double inv_alpha = 1.0 / alpha;

    double x = (d[0] - lambda) * inv_alpha;
    double y = 1.0;
    int m = (x * y < 0.0) ? 1 : 0;

    for (int k = 1; k < n; k++) {
        double a = (d[k] - lambda) * inv_alpha;
        double b = e[k - 1] * inv_alpha;
        if (fabs(b) < eps_mash) b = 0.0;

        double by = b * y;
        double denom = fabs(x);
        if (fabs(by) > denom) denom = fabs(by);
        if (denom == 0.0) denom = eps_mash;

        double gamma = (1.0 / eps_mash) / denom;
        double u = gamma * (a * x - b * b * y);
        double v = gamma * x;

        /* Если x == 0 (δ_{k-1} = 0), сравниваем u с y (δ_{k-2}). */
        double cmp = (x != 0.0) ? x : y;
        if (u * cmp < 0.0) m++;

        x = u;
        y = v;
    }

    return m;
}



/* Метод бисекции для всех n собственных значений симметричной
 * трёхдиагональной матрицы (d, e).
 *
 * Собственные значения упорядочены lambda_1 <= ... <= lambda_n.
 * По теореме Штурма: count_sign_changes(lambda) >= k  <=>  lambda_k <= lambda.
 * Для каждого k = 1..n — бисекция на [L, R], где L, R — границы спектра
 * по теореме Гершгорина для трёхдиагональной матрицы.
 *
 * its — сюда записывается суммарное число итераций (для отчёта).
 * Возвращает 0 при успехе, 1 при ошибке.
 */
int bisection_all(const double* d, const double* e, int n, double* lambda,
                  double eps, int* its) {
    *its = 0;
    if (n == 0) return 0;
    if (n == 1) {
        lambda[0] = d[0];
        return 0;
    }

    /* Границы спектра по Гершгорину (учитываем все круги) */
    double L =  d[0];
    double R =  d[0];
    for (int i = 0; i < n; i++) {
        double rad = 0.0;
        if (i > 0)     rad += fabs(e[i - 1]);
        if (i < n - 1) rad += fabs(e[i]);
        double lo = d[i] - rad;
        double hi = d[i] + rad;
        if (lo < L) L = lo;
        if (hi > R) R = hi;
    }

    /* Небольшой запас на границах */
    double delta = (R - L) * 1e-12 + eps;
    L -= delta;
    R += delta;

    int per = 0;
    if (R > L && eps > 0.0) {
        per = (int)ceil(log2((R - L) / eps));
        if (per < 0) per = 0;
    }

    for (int k = 1; k <= n; k++) {
        double lo = L, hi = R;
        int iter = 0;
        while (hi - lo > eps) {
            double mid = 0.5 * (lo + hi);
            int cnt = count_sign_changes(d, e, n, mid);
            if (cnt >= k) hi = mid;
            else          lo = mid;
            iter++;
        }
        lambda[k - 1] = 0.5 * (lo + hi);
        if (iter > per) per = iter;
    }

    *its = per * n;
    return 0;
}

void compute_residuals(const double* a_orig, int n, const double* lambda,
                       double* res1, double* res2) {
    double normA = 0.0;
    for (int i = 0; i < n * n; i++) normA += a_orig[i] * a_orig[i];
    normA = sqrt(normA);

    double traceA = 0.0;
    for (int i = 0; i < n; i++) traceA += a_orig[i * n + i];

    double sumLambda = 0.0;
    for (int i = 0; i < n; i++) sumLambda += lambda[i];

    double sumAA = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            sumAA += a_orig[i * n + j] * a_orig[j * n + i];
    double sqrtAA = sqrt(fabs(sumAA));

    double sumLambda2 = 0.0;
    for (int i = 0; i < n; i++) sumLambda2 += lambda[i] * lambda[i];
    double sqrtLambda2 = sqrt(sumLambda2);

    if (normA > 0.0) {
        *res1 = fabs(traceA - sumLambda) / normA;
        *res2 = fabs(sqrtAA - sqrtLambda2) / normA;
    } else {
        *res1 = 0.0;
        *res2 = 0.0;
    }
}
