#include "header.h"

void to_tridiagonal_rotations(double* a, double* d, double* e, int n) {
    int i, j, k;
    double col_scale, tol, ap, aq, r, c, s, ak1, ak2, v;

    for (j = 0; j < n - 2; j++) {
        col_scale = 0.0;
        for (i = j + 1; i < n; i++) {
            v = fabs(a[i * n + j]);
            if (v > col_scale) col_scale = v;
        }
        
        if (col_scale == 0.0) continue;
        
        tol = DBL_EPSILON * col_scale * (double)n;
        
        for (i = j + 2; i < n; i++) {
            ap = a[(j + 1) * n + j];
            aq = a[i * n + j];
            
            if (fabs(aq) <= tol) {
                a[i * n + j] = 0.0;
                a[j * n + i] = 0.0;
                continue;
            }
            
            /* Обычная формула Гивенса */
            r = sqrt(ap * ap + aq * aq);
            c = ap / r;
            s = aq / r;
            
            for (k = j; k < n; k++) {
                ak1 = a[(j + 1) * n + k];
                ak2 = a[i * n + k];
                a[(j + 1) * n + k] = c * ak1 + s * ak2;
                a[i * n + k]       = -s * ak1 + c * ak2;
            }
            for (k = j; k < n; k++) {
                ak1 = a[k * n + (j + 1)];
                ak2 = a[k * n + i];
                a[k * n + (j + 1)] = c * ak1 + s * ak2;
                a[k * n + i]       = -s * ak1 + c * ak2;
            }
            
            a[i * n + j] = 0.0;
            a[j * n + i] = 0.0;
        }
    }
    
    for (i = 0; i < n; i++) {
        d[i] = a[i * n + i];
    }
    for (i = 0; i < n - 1; i++) {
        e[i] = a[(i + 1) * n + i];
    }
}

int count_sign_changes(const double* d, const double* e, int n, double lambda) {
    int i, m;
    double eps_mash = DBL_EPSILON;
    double max_a, max_b, mx, alpha, inv_alpha;
    double x, y, a, b, by, denom, gamma, u, v, cmp;
    double val;

    if (n == 0) return 0;

    max_a = 0.0;
    for (i = 0; i < n; i++) {
        val = fabs(d[i] - lambda);
        if (val > max_a) max_a = val;
    }
    
    max_b = 0.0;
    for (i = 0; i < n - 1; i++) {
        val = fabs(e[i]);
        if (val > max_b) max_b = val;
    }
    
    mx = (max_a > max_b) ? max_a : max_b;
    if (mx == 0.0) return 0;
    
    alpha = 4.0 * mx;
    inv_alpha = 1.0 / alpha;
    
    x = (d[0] - lambda) * inv_alpha;
    y = 1.0;
    m = (x * y < 0.0) ? 1 : 0;
    
    for (i = 1; i < n; i++) {
        a = (d[i] - lambda) * inv_alpha;
        b = e[i - 1] * inv_alpha;
        
        if (fabs(b) < eps_mash) b = 0.0;
        
        by = b * y;
        denom = fabs(x);
        if (fabs(by) > denom) denom = fabs(by);
        if (denom == 0.0) denom = eps_mash;
        
        gamma = (1.0 / eps_mash) / denom;
        u = gamma * (a * x - b * b * y);
        v = gamma * x;
        
        cmp = (x != 0.0) ? x : y;
        if (u * cmp < 0.0) m++;
        
        x = u;
        y = v;
    }
    
    return m;
}

int bisection_all(const double* d, const double* e, int n, double* lambda, double eps, int* its) {
    int i, k, iter, per;
    double L, R, rad, lo, hi, mid, delta;
    int cnt;

    *its = 0;
    if (n == 0) return 0;
    if (n == 1) {
        lambda[0] = d[0];
        return 0;
    }
    
    L = d[0];
    R = d[0];
    for (i = 0; i < n; i++) {
        rad = 0.0;
        if (i > 0) rad += fabs(e[i - 1]);
        if (i < n - 1) rad += fabs(e[i]);
        
        if (d[i] - rad < L) L = d[i] - rad;
        if (d[i] + rad > R) R = d[i] + rad;
    }
    
    delta = (R - L) * 1e-12 + eps;
    L -= delta;
    R += delta;
    
    per = 0;
    if (R > L && eps > 0.0) {
        per = (int)ceil(log2((R - L) / eps));
        if (per < 0) per = 0;
    }
    
    for (k = 1; k <= n; k++) {
        lo = L;
        hi = R;
        iter = 0;
        while (hi - lo > eps) {
            mid = 0.5 * (lo + hi);
            if (mid <= lo || mid >= hi) break;
            
            cnt = count_sign_changes(d, e, n, mid);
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

void compute_residuals(const double* a_orig, int n, const double* lambda, double* res1, double* res2) {
    int i, j;
    double normA, traceA, sumLambda, sumAA, sqrtAA, sumLambda2, sqrtLambda2;

    normA = 0.0;
    for (i = 0; i < n * n; i++) normA += a_orig[i] * a_orig[i];
    normA = sqrt(normA);
    
    traceA = 0.0;
    for (i = 0; i < n; i++) traceA += a_orig[i * n + i];
    
    sumLambda = 0.0;
    for (i = 0; i < n; i++) sumLambda += lambda[i];
    
    sumAA = 0.0;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            sumAA += a_orig[i * n + j] * a_orig[j * n + i];
        }
    }
    sqrtAA = sqrt(fabs(sumAA));
    
    sumLambda2 = 0.0;
    for (i = 0; i < n; i++) sumLambda2 += lambda[i] * lambda[i];
    sqrtLambda2 = sqrt(sumLambda2);
    
    if (normA > 0.0) {
        *res1 = fabs(traceA - sumLambda) / normA;
        *res2 = fabs(sqrtAA - sqrtLambda2) / normA;
    } else {
        *res1 = 0.0;
        *res2 = 0.0;
    }
}
