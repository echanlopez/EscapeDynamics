/*
 * escape_map.c
 *
 * Escape-time maps of a Rydberg electron near a topologically insulating surface (l_z = 0).
 * Companion code of E. Chan-Lopez and A. Martin-Ruiz, "Ionization channel of a Rydberg
 * hydrogen atom near a topologically insulating surface".
 *
 * The orbits obey the Levi-Civita regularized Hamiltonian
 *     H = (pu^2 + pv^2)/2 + W(u, v) = 2,   rho = u v,   z = (u^2 - v^2)/2,   dt = (u^2 + v^2) ds,
 * and start on the surface of section u = 0, pu > 0. They are integrated with the fourth-order
 * symplectic scheme PEFRL (I. P. Omelyan, I. M. Mryglod and R. Folk, Comput. Phys. Commun. 146, 188 (2002)).
 *
 * Build:  gcc -O3 -march=native -ffast-math -fno-finite-math-only -o escape_map escape_map.c -lm
 * Usage:  escape_map xi kappa g N smax ds zdet zside output [inclusive]
 *
 *   xi      scaled energy                    kappa   strength of the image charge
 *   g       scaled monopole coupling         N       the section is sampled with N x N points
 *   smax    maximal fictitious time          ds      step in the fictitious time
 *   zdet    detection plane (e.g. -0.9)      zside   saddle z_c; only v^2 < -2 zside is sampled
 *   output  binary file, or - for none
 *   inclusive   use the fixed grid [-1.414, 1.414] x [-2.2, 2.2] with its end points
 *               (the grid of the Wolfram Language maps); by default the cells are centred
 *
 * Output: N*N doubles (escape time t; -1 outside the allowed region; -2 not escaped at smax),
 *         N*N int32   (returns to the section before the escape),
 *         N*N doubles (fictitious time at the escape; minus the physical time if not escaped).
 *         Rows run over pv and columns over v.
 *
 * License: MIT
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BLOCK 64 /* orbits advanced together, so that the force loop is vectorized */

static double xi, kappa, g2;

static double potential(double u, double v)
{
    double z = 0.5 * (u * u - v * v), rho = u * v, h = z + 2;
    double R = sqrt(rho * rho + h * h), D = R * R + h * R;
    return (u * u + v * v) * (-xi + kappa / R - 0.25 * kappa / (z + 1) + 0.5 * g2 * rho * rho / D / D);
}

static inline void force(const double *restrict u, const double *restrict v,
                         double *restrict fu, double *restrict fv)
{
#pragma GCC ivdep
    for (int i = 0; i < BLOCK; i++) {
        double a = u[i] * u[i], b = v[i] * v[i], Q = a + b;
        double z = 0.5 * (a - b), rho = u[i] * v[i], h = z + 2, q = 1 / (z + 1);
        double R2 = rho * rho + h * h, R = sqrt(R2), iR = 1 / R, iR3 = iR * iR * iR;
        double D = R2 + h * R, iD = 1 / D, iD2 = iD * iD;
        double G = -xi + kappa * iR - 0.25 * kappa * q + 0.5 * g2 * rho * rho * iD2;
        double Grho = -kappa * rho * iR3 + g2 * (rho * iD2 - rho * rho * (2 * rho + h * rho * iR) * iD2 * iD);
        double Gz = -kappa * h * iR3 + 0.25 * kappa * q * q - g2 * rho * rho * (2 * h + R + h * h * iR) * iD2 * iD;
        fu[i] = -(2 * u[i] * G + Q * (Grho * v[i] + Gz * u[i]));
        fv[i] = -(2 * v[i] * G + Q * (Grho * u[i] - Gz * v[i]));
    }
}

typedef struct {
    double u[BLOCK], v[BLOCK], pu[BLOCK], pv[BLOCK], t[BLOCK];
} State;

static void drift(State *s, double c)
{
    for (int i = 0; i < BLOCK; i++) { s->u[i] += c * s->pu[i]; s->v[i] += c * s->pv[i]; }
}

static void kick(State *s, double c)
{
    double fu[BLOCK], fv[BLOCK];
    force(s->u, s->v, fu, fv);
    for (int i = 0; i < BLOCK; i++) {
        s->pu[i] += c * fu[i];
        s->pv[i] += c * fv[i];
        s->t[i] += c * (s->u[i] * s->u[i] + s->v[i] * s->v[i]);
    }
}

static void step(State *s, double ds)
{
    const double X = 0.1786178958448091, L = -0.2123418310626054, C = -0.06626458266981849;
    drift(s, X * ds);                   kick(s, 0.5 * (1 - 2 * L) * ds);
    drift(s, C * ds);                   kick(s, L * ds);
    drift(s, (1 - 2 * (C + X)) * ds);   kick(s, L * ds);
    drift(s, C * ds);                   kick(s, 0.5 * (1 - 2 * L) * ds);
    drift(s, X * ds);
}

int main(int argc, char **argv)
{
    if (argc < 10) {
        fprintf(stderr, "usage: %s xi kappa g N smax ds zdet zside output [inclusive]\n", argv[0]);
        return 1;
    }
    xi = atof(argv[1]); kappa = atof(argv[2]); g2 = atof(argv[3]) * atof(argv[3]);
    const int N = atoi(argv[4]), inclusive = argc > 10;
    const double smax = atof(argv[5]), ds = atof(argv[6]), zdet = atof(argv[7]), zside = atof(argv[8]);
    if (N < 2 || ds <= 0 || smax <= 0 || zside >= 0 || zdet <= -1) {
        fprintf(stderr, "invalid parameters\n");
        return 1;
    }

    /* extent of the section */
    double vmax = inclusive ? 1.414 : sqrt(-2 * zside), pmax = inclusive ? 2.2 : 0;
    if (!inclusive)
        for (int i = 0; i <= 2000; i++) {
            double q = 4 - 2 * potential(0, vmax * i / 2000. * .999999);
            if (q > pmax * pmax) pmax = sqrt(q);
        }

    /* initial conditions */
    const long total = (long)N * N;
    double *time = malloc(total * sizeof *time), *fict = malloc(total * sizeof *fict);
    int *returns = malloc(total * sizeof *returns);
    double *v0 = malloc(total * sizeof *v0), *p0 = malloc(total * sizeof *p0);
    long *cell = malloc(total * sizeof *cell), m = 0;
    if (!time || !fict || !returns || !v0 || !p0 || !cell) { fprintf(stderr, "out of memory\n"); return 1; }
    for (int j = 0; j < N; j++)
        for (int i = 0; i < N; i++) {
            double v = inclusive ? -vmax + 2 * vmax * i / (N - 1) : -vmax + 2 * vmax * (i + .5) / N;
            double p = inclusive ? -pmax + 2 * pmax * j / (N - 1) : -pmax + 2 * pmax * (j + .5) / N;
            long k = (long)j * N + i;
            time[k] = -1; returns[k] = -1; fict[k] = 0;
            if (4 - p * p - 2 * potential(0, v) > 0 && v * v < -2 * zside && -v * v / 2 > zdet) {
                cell[m] = k; v0[m] = v; p0[m] = p; m++; time[k] = -2;
            }
        }

    /* integration: finished orbits are replaced by new ones */
    State s;
    long next = 0, nsteps = (long)(smax / ds + .5), count[BLOCK], id[BLOCK];
    int live = 0, hits[BLOCK];
    double zold[BLOCK], told[BLOCK], uold[BLOCK], maxError = 0;
#define LOAD(i)                                                                              \
    do {                                                                                     \
        if (next < m) {                                                                      \
            long k = next++;                                                                 \
            id[i] = cell[k]; s.u[i] = 0; s.v[i] = v0[k]; s.pv[i] = p0[k];                    \
            s.pu[i] = sqrt(4 - p0[k] * p0[k] - 2 * potential(0, v0[k]));                     \
            s.t[i] = 0; count[i] = 0; hits[i] = 0; live++;                                   \
        } else { id[i] = -1; s.u[i] = 1; s.v[i] = s.pu[i] = s.pv[i] = s.t[i] = 0; }          \
    } while (0)
    for (int i = 0; i < BLOCK; i++) LOAD(i);
    while (live) {
        for (int i = 0; i < BLOCK; i++) {
            zold[i] = 0.5 * (s.u[i] * s.u[i] - s.v[i] * s.v[i]); told[i] = s.t[i]; uold[i] = s.u[i];
        }
        step(&s, ds);
        for (int i = 0; i < BLOCK; i++) {
            if (id[i] < 0) continue;
            double z = 0.5 * (s.u[i] * s.u[i] - s.v[i] * s.v[i]);
            int done = 0;
            count[i]++;
            if (uold[i] < 0 && s.u[i] >= 0 && s.pu[i] > 0) hits[i]++;
            if (!(z > zdet)) { /* crossing, interpolated inside the step */
                double f = (zold[i] - zdet) / (zold[i] - z), dt = s.t[i] - told[i];
                if (!(f >= 0 && f <= 1)) f = 0;
                if (!(dt >= 0 && dt < 1)) dt = 0;
                time[id[i]] = told[i] + f * dt;
                fict[id[i]] = (count[i] - 1 + f) * ds;
                done = 1;
            } else if (count[i] >= nsteps) {
                double e = fabs(0.5 * (s.pu[i] * s.pu[i] + s.pv[i] * s.pv[i]) + potential(s.u[i], s.v[i]) - 2);
                if (e > maxError) maxError = e;
                fict[id[i]] = -s.t[i];
                done = 1;
            }
            if (done) { returns[id[i]] = hits[i]; live--; LOAD(i); }
        }
    }

    long escaped = 0;
    for (long k = 0; k < total; k++) escaped += time[k] >= 0;
    printf("xi=%g kappa=%.7f g=%g N=%d smax=%g ds=%g zdet=%g points=%ld fraction=%.6f max|H-2|=%.2e\n",
           xi, kappa, sqrt(g2), N, smax, ds, zdet, m, m ? (double)escaped / m : 0., maxError);
    if (strcmp(argv[9], "-")) {
        FILE *f = fopen(argv[9], "wb");
        if (!f) { perror(argv[9]); return 1; }
        fwrite(time, sizeof *time, total, f); fwrite(returns, sizeof *returns, total, f);
        fwrite(fict, sizeof *fict, total, f); fclose(f);
    }
    free(time); free(fict); free(returns); free(v0); free(p0); free(cell);
    return 0;
}
