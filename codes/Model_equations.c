/* Nine model parameters. Treatment times are fixed protocol constants.
 * x = cccDNA; y = intracellular HBV DNA.
 * ETV multiplies BOTH HBV-DNA production terms by 1-epsilon.
 * Tet removes ONLY the integrated-DNA source; alpha*x remains.
 */
#include <R.h>
#include <math.h>

/* parameter vector */
static double parms[9];

#define x0      parms[0]
#define y0      parms[1]
#define dx      parms[2]
#define epsilon parms[3]
#define lambda  parms[4]
#define f       parms[5]
#define alpha   parms[6]
#define rho     parms[7]
#define rr      parms[8]
#define DAY30 30.0
#define DAY45 45.0

void initparms(void (* odeparms)(int *, double *)) {
    int N = 9;
    odeparms(&N, parms);
}

/* states for fitting conditions (1-4) */
#define x   var[0]
#define y   var[1]
#define x1s var[2]
#define y1s var[3]
#define x2s var[4]
#define y2s var[5]
#define x3s var[6]
#define y3s var[7]

/* derivatives for fitting conditions (1-4) */
#define dxdt  vardot[0]
#define dydt  vardot[1]
#define dx1dt vardot[2]
#define dy1dt vardot[3]
#define dx2dt vardot[4]
#define dy2dt vardot[5]
#define dx3dt vardot[6]
#define dy3dt vardot[7]

/* Conditions 1-4 for fitting */
void derivs(int *neq, double *t, double *var, double *vardot, double *varout, int *ip) {
    /* No auxiliary output is required; initialize it for legacy callers. */
    if (ip[0] > 0) varout[0] = 0.0;

    /* condition1: untreated */
    dxdt = f * rho * y - dx * x;
    dydt = lambda * (-expm1(-rr * (*t))) + alpha * x - rho * y;

    /* condition2: ETV from day 0 */
    dx1dt = f * rho * y1s - dx * x1s;
    dy1dt = (1.0 - epsilon) * (lambda * (-expm1(-rr * (*t))) + alpha * x1s) - rho * y1s;

    /* condition3: ETV from day 30 */
    dx2dt = f * rho * y2s - dx * x2s;
    if ((*t) < DAY30) {
        dy2dt = lambda * (-expm1(-rr * (*t))) + alpha * x2s - rho * y2s;
    } else {
        dy2dt = (1.0 - epsilon) * (lambda * (-expm1(-rr * (*t))) + alpha * x2s) - rho * y2s;
    }

    /* condition4: Tet from day 30 */
    dx3dt = f * rho * y3s - dx * x3s;
    if ((*t) < DAY30) {
        dy3dt = lambda * (-expm1(-rr * (*t))) + alpha * x3s - rho * y3s;
    } else {
        dy3dt = alpha * x3s - rho * y3s;
    }
}

/* states for validation conditions (5-8) */
#define xv5  var[0]
#define yv5  var[1]
#define xv6  var[2]
#define yv6  var[3]
#define xv7  var[4]
#define yv7  var[5]
#define xv8  var[6]
#define yv8  var[7]

/* derivatives for validation conditions (5-8) */
#define dxv5dt vardot[0]
#define dyv5dt vardot[1]
#define dxv6dt vardot[2]
#define dyv6dt vardot[3]
#define dxv7dt vardot[4]
#define dyv7dt vardot[5]
#define dxv8dt vardot[6]
#define dyv8dt vardot[7]

/* Conditions 5-8 for validation */
void derivs1(int *neq, double *t, double *var, double *vardot, double *varout, int *ip) {
    /* No auxiliary output is required; initialize it for legacy callers. */
    if (ip[0] > 0) varout[0] = 0.0;

    /* condition5: ETV from day 0, Tet from day 30 */
    dxv5dt = f * rho * yv5 - dx * xv5;
    if ((*t) < DAY30) {
        dyv5dt = (1.0 - epsilon) * (lambda * (-expm1(-rr * (*t))) + alpha * xv5) - rho * yv5;
    } else {
        dyv5dt = (1.0 - epsilon) * (alpha * xv5) - rho * yv5;
    }

    /* condition6: ETV from day 30, Tet from day 30 */
    dxv6dt = f * rho * yv6 - dx * xv6;
    if ((*t) < DAY30) {
        dyv6dt = lambda * (-expm1(-rr * (*t))) + alpha * xv6 - rho * yv6;
    } else {
        dyv6dt = (1.0 - epsilon) * (alpha * xv6) - rho * yv6;
    }

    /* condition7: ETV from day 30, Tet from day 45 */
    dxv7dt = f * rho * yv7 - dx * xv7;
    if ((*t) < DAY30) {
        dyv7dt = lambda * (-expm1(-rr * (*t))) + alpha * xv7 - rho * yv7;
    } else if ((*t) < DAY45) {
        dyv7dt = (1.0 - epsilon) * (lambda * (-expm1(-rr * (*t))) + alpha * xv7) - rho * yv7;
    } else {
        dyv7dt = (1.0 - epsilon) * (alpha * xv7) - rho * yv7;
    }

    /* condition8: ETV from day 45, Tet from day 30 */
    dxv8dt = f * rho * yv8 - dx * xv8;
    if ((*t) < DAY30) {
        dyv8dt = lambda * (-expm1(-rr * (*t))) + alpha * xv8 - rho * yv8;
    } else if ((*t) < DAY45) {
        dyv8dt = alpha * xv8 - rho * yv8;
    } else {
        dyv8dt = (1.0 - epsilon) * (alpha * xv8) - rho * yv8;
    }
}

/* Exact piecewise-linear propagation via a 4x4 matrix exponential.
 * Augmented state (x,y,s,u): s=lambda*(1-exp(-r*t)), u=lambda*r*exp(-r*t).
 * Scaling/squaring Taylor expansion avoids subtracting nearly equal exponentials.
 * This is cross-checked against deSolve in codes/tests/test_model.R. */
static void matmul4(const double *a, const double *b, double *c) {
    int i, j, k;
    double tmp[16];
    /* A temporary matrix makes multiplication safe when c aliases a or b. */
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            tmp[4*i+j] = 0;
            for (k = 0; k < 4; k++) {
                tmp[4*i+j] += a[4*i+k] * b[4*k+j];
            }
        }
    }
    for (i = 0; i < 16; i++) c[i] = tmp[i];
}

static void transition4(double h, const double *p, double etv, double tet, double *out) {
    double a[16] = {0}, term[16] = {0}, sum[16] = {0};
    double norm = 0, rowsum, fac;
    int i, j, n, s;

    /* Generator for (C, D, integrated-source flux, its derivative). */
    a[0] = -p[2];
    a[1] = p[5] * p[7];
    a[4] = etv * p[6];
    a[5] = -p[7];
    a[6] = etv * tet;
    a[11] = 1;
    a[15] = -p[8];
    for (i = 0; i < 4; i++) {
        rowsum = 0;
        for (j = 0; j < 4; j++) rowsum += fabs(a[4*i+j] * h);
        if (rowsum > norm) norm = rowsum;
    }
    /* Scale to a small norm before the Taylor series, then square back. */
    s = norm > .5 ? (int)ceil(log2(norm / .5)) : 0;
    if (s > 60) {
        for (i = 0; i < 16; i++) out[i] = R_PosInf;
        return;
    }
    fac = ldexp(h, -s);
    for (i = 0; i < 16; i++) a[i] *= fac;
    for (i = 0; i < 4; i++) {
        term[5*i] = 1;
        sum[5*i] = 1;
    }
    for (n = 1; n <= 24; n++) {
        matmul4(term, a, term);
        for (i = 0; i < 16; i++) {
            term[i] /= n;
            sum[i] += term[i];
        }
    }
    for (i = 0; i < s; i++) matmul4(sum, sum, sum);
    for (i = 0; i < 16; i++) out[i] = sum[i];
}

void exact_all(double *p, double *times, int *nt, int *conds, int *nc, double *result) {
    const double etimes[8] = {R_PosInf, 0, 30, R_PosInf, 0, 30, 30, 45};
    const double ttimes[8] = {R_PosInf, R_PosInf, R_PosInf, 30, 30, 30, 45, 30};
    int k, i, j, l;
    double state[4], next[4], T[16], now, end, stop, etv, tet;
    for (k = 0; k < *nc; k++) {
        state[0] = p[0];
        state[1] = p[1];
        state[2] = 0;
        state[3] = p[4] * p[8];
        now = 0;
        for (i = 0; i < *nt; i++) {
            end = times[i];
            while (now < end) {
                /* Never propagate across an intervention in a single segment. */
                stop = end;
                if (now < 30 && stop > 30) stop = 30;
                if (now < 45 && stop > 45) stop = 45;
                etv = now >= etimes[conds[k]-1] ? 1-p[3] : 1;
                tet = now >= ttimes[conds[k]-1] ? 0 : 1;
                transition4(stop-now, p, etv, tet, T);
                for (j = 0; j < 4; j++) {
                    next[j] = 0;
                    for (l = 0; l < 4; l++) next[j] += T[4*j+l] * state[l];
                }
                for (j = 0; j < 4; j++) state[j] = next[j];
                now = stop;
            }
            /* Column-major output: C,D columns for each requested condition. */
            result[i+(*nt)*(2*k)] = state[0];
            result[i+(*nt)*(2*k+1)] = state[1];
        }
    }
}
