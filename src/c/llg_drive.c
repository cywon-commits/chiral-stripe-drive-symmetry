/* Damped LLG on an N x N periodic square lattice with exchange J = 1 and interfacial DMI D,
 * driven by a uniform field  h(t) = Hs + A cos(w t) + B sin(w t).
 * Same model and sign conventions as src/stripe_drive/llg.py (the Python reference).
 * Output (one CSV line): seed,Q_mean,Q_std,Q_min,Q_max,Q_final,mz_mean,max_angle_deg,V_first,V_last,V_max
 * V = <|m - <m>|^2> is the spatial variance of the spins (0 for a uniform state), sampled like Q.
 * where Q is the Berg-Luscher skyrmion number sampled NS times per period over the
 * last NAVG periods.
 * If the environment variable CSDS_TRACE names a file, t,V,Q are also written there at t = 0 and NS times per period for the whole run.
 * If CSDS_YSPEC names a file, the power S_n of the Fourier components along y (n = 1..NY, wavenumber 2 pi n / N,
 * summed over x and spin components) is written there at t = 0 and after every whole period. CSDS_NOISE overrides the
 * noise amplitude of init = 1 and 4. With CSDS_DIAG set, the Fourier components are taken along the lines
 * (c + j, -j), i.e. along diagonal stripes; the wavenumber is then 2 pi n / (N sqrt 2).
 * If CSDS_RAMP is set to a time, the oscillating part A cos + B sin is multiplied by min(1, t / CSDS_RAMP).
 * usage: llg_drive N D alpha dt w nper navg seed init  Hsx Hsy Hsz  Ax Ay Az  Bx By Bz
 *   init = 0: random spins; init = 1: stripes (q along x, tan q = D) plus noise 1e-3;
 *   init = 3: uniform state along (Ax, 0, -w), or along CSDS_N0 = "nx,ny,nz" if set, plus noise 1e-4 or CSDS_NOISE
 *             (stability test of the uniform rotating state);
 *   init = 4: stripes with q along the diagonal (1,1), tan p = D / sqrt 2 per lattice step, plus noise as init = 1;
 *   init = 2: read init.bin (N*N*3 doubles, index order i, j, component) and write final.bin
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NS 16
#define NY 16
static int N, S;
static double D, alpha;
#define IDX(i, j) (((i) + 1) * S + (j) + 1)
static void ghosts(double *a) {
  for (int i = 0; i < N; i++) { a[IDX(i, -1)] = a[IDX(i, N - 1)]; a[IDX(i, N)] = a[IDX(i, 0)]; }
  for (int j = -1; j <= N; j++) { a[IDX(-1, j)] = a[IDX(N - 1, j)]; a[IDX(N, j)] = a[IDX(0, j)]; }
}
static void rhs(double *mx, double *my, double *mz, const double h[3], double *kx, double *ky, double *kz) {
  ghosts(mx); ghosts(my); ghosts(mz);
  const double c = 1.0 / (1.0 + alpha * alpha);
  for (int i = 0; i < N; i++) {
    for (int j = 0; j < N; j++) {
      int p = IDX(i, j), xp = p + S, xm = p - S, yp = p + 1, ym = p - 1;
      double Hx = mx[xp] + mx[xm] + mx[yp] + mx[ym] + D * (mz[xp] - mz[xm]) + h[0];
      double Hy = my[xp] + my[xm] + my[yp] + my[ym] + D * (mz[yp] - mz[ym]) + h[1];
      double Hz = mz[xp] + mz[xm] + mz[yp] + mz[ym] - D * ((mx[xp] - mx[xm]) + (my[yp] - my[ym])) + h[2];
      double ax = mx[p], ay = my[p], az = mz[p];
      double cx = ay * Hz - az * Hy, cy = az * Hx - ax * Hz, cz = ax * Hy - ay * Hx; /* m x H */
      double dx = ay * cz - az * cy, dy = az * cx - ax * cz, dz = ax * cy - ay * cx; /* m x (m x H) */
      kx[p] = -c * (cx + alpha * dx); ky[p] = -c * (cy + alpha * dy); kz[p] = -c * (cz + alpha * dz);
    }
  }
}
static double tri(const double *a, const double *b, const double *c) {
  double num = a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  double den = 1 + a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + b[0] * c[0] + b[1] * c[1] + b[2] * c[2] + c[0] * a[0] + c[1] * a[1] + c[2] * a[2];
  return 2 * atan2(num, den);
}
static double variance(double *mx, double *my, double *mz) {
  double s[3] = {0, 0, 0}, n2 = (double)N * N, v = 0;
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { int p = IDX(i, j); s[0] += mx[p]; s[1] += my[p]; s[2] += mz[p]; }
  for (int k = 0; k < 3; k++) s[k] /= n2;
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { int p = IDX(i, j); double a = mx[p] - s[0], b = my[p] - s[1], c = mz[p] - s[2]; v += a * a + b * b + c * c; }
  return v / n2;
}
static void yspec(FILE *f, double t, double **m) {
  int diag = getenv("CSDS_DIAG") != NULL;
  double P[NY + 1]; for (int n = 0; n <= NY; n++) P[n] = 0;
  for (int n = 1; n <= NY; n++) for (int k = 0; k < 3; k++) for (int i = 0; i < N; i++) {
    double re = 0, im = 0;
    for (int j = 0; j < N; j++) { double ph = 2 * M_PI * n * j / N, v = diag ? m[k][IDX((i + j) % N, (N - j) % N)] : m[k][IDX(i, j)]; re += v * cos(ph); im -= v * sin(ph); }
    P[n] += (re * re + im * im) / ((double)N * N * N);
  }
  fprintf(f, "%.6f", t); for (int n = 1; n <= NY; n++) fprintf(f, ",%.6e", P[n]); fprintf(f, "\n");
}
static double charge(double *mx, double *my, double *mz, double *maxang, double *mzmean) {
  ghosts(mx); ghosts(my); ghosts(mz);
  double q = 0, cmin = 1, sz = 0;
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
    int p = IDX(i, j), b = p + S, c = p + S + 1, d = p + 1;
    double A[3] = {mx[p], my[p], mz[p]}, B[3] = {mx[b], my[b], mz[b]}, C[3] = {mx[c], my[c], mz[c]}, Dd[3] = {mx[d], my[d], mz[d]};
    q += tri(A, B, C) + tri(A, C, Dd);
    double c1 = A[0] * B[0] + A[1] * B[1] + A[2] * B[2], c2 = A[0] * Dd[0] + A[1] * Dd[1] + A[2] * Dd[2];
    if (c1 < cmin) cmin = c1; if (c2 < cmin) cmin = c2; sz += A[2];
  }
  *maxang = acos(cmin < -1 ? -1 : cmin) * 180 / M_PI; *mzmean = sz / (N * N);
  return q / (4 * M_PI);
}
int main(int argc, char **argv) {
  if (argc < 19) { fprintf(stderr, "bad args\n"); return 1; }
  N = atoi(argv[1]); D = atof(argv[2]); alpha = atof(argv[3]);
  double dt = atof(argv[4]), w = atof(argv[5]); int nper = atoi(argv[6]), navg = atoi(argv[7]);
  long seed = atol(argv[8]); int init = atoi(argv[9]);
  double Hs[3], A[3], B[3];
  for (int k = 0; k < 3; k++) { Hs[k] = atof(argv[10 + k]); A[k] = atof(argv[13 + k]); B[k] = atof(argv[16 + k]); }
  S = N + 2; size_t n = (size_t)S * S;
  double *m[3], *k1[3], *k2[3], *k3[3], *k4[3], *t[3];
  for (int k = 0; k < 3; k++) { m[k] = calloc(n, 8); k1[k] = calloc(n, 8); k2[k] = calloc(n, 8); k3[k] = calloc(n, 8); k4[k] = calloc(n, 8); t[k] = calloc(n, 8); }
  srand48(seed);
  double q0 = atan(D);
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
    double v[3];
    for (int k = 0; k < 3; k++) { double u1 = drand48() + 1e-300, u2 = drand48(); v[k] = sqrt(-2 * log(u1)) * cos(2 * M_PI * u2); }
    if (init == 3) { double Om = sqrt(A[0] * A[0] + w * w), e = getenv("CSDS_NOISE") ? atof(getenv("CSDS_NOISE")) : 1e-4, n0[3] = {A[0] / Om, 0.0, -w / Om};
      if (getenv("CSDS_N0")) sscanf(getenv("CSDS_N0"), "%lf,%lf,%lf", &n0[0], &n0[1], &n0[2]);
      v[0] = n0[0] + e * v[0]; v[1] = n0[1] + e * v[1]; v[2] = n0[2] + e * v[2]; }
    if (init == 1) { double e = getenv("CSDS_NOISE") ? atof(getenv("CSDS_NOISE")) : 1e-3; v[0] = -sin(q0 * i) + e * v[0]; v[1] = e * v[1]; v[2] = cos(q0 * i) + e * v[2]; }
    if (init == 4) { double e = getenv("CSDS_NOISE") ? atof(getenv("CSDS_NOISE")) : 1e-3, ph = atan(D / sqrt(2.0)) * (i + j); v[0] = -sin(ph) / sqrt(2.0) + e * v[0]; v[1] = -sin(ph) / sqrt(2.0) + e * v[1]; v[2] = cos(ph) + e * v[2]; }
    double r = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    for (int k = 0; k < 3; k++) m[k][IDX(i, j)] = v[k] / r;
  }
  if (init == 2) { FILE *f = fopen("init.bin", "rb"); if (!f) return 2; for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < 3; k++) if (fread(&m[k][IDX(i, j)], 8, 1, f) != 1) return 2; fclose(f); }
  double T = 2 * M_PI / w; int spp = (int)ceil(T / dt); spp += (NS - spp % NS) % NS; dt = T / spp; /* steps per period, multiple of NS */
  double qs = 0, qss = 0, qmin = 1e9, qmax = -1e9, mzs = 0, angmax = 0, qfin = 0, vfirst = -1, vlast = 0, vmax = 0; long cnt = 0;
  double ramp = getenv("CSDS_RAMP") ? atof(getenv("CSDS_RAMP")) : 0;
  FILE *ys = getenv("CSDS_YSPEC") ? fopen(getenv("CSDS_YSPEC"), "w") : NULL;
  if (ys) yspec(ys, 0.0, m);
  FILE *tr = getenv("CSDS_TRACE") ? fopen(getenv("CSDS_TRACE"), "w") : NULL;
  if (tr) { double ang, mzm; fprintf(tr, "%.6f,%.6e,%.4f\n", 0.0, variance(m[0], m[1], m[2]), charge(m[0], m[1], m[2], &ang, &mzm)); }
  for (long step = 0; step < (long)nper * spp; step++) {
    double tt = step * dt, h1[3], h2[3], h3[3];
    for (int k = 0; k < 3; k++) {
      double f1 = ramp > 0 && tt < ramp ? tt / ramp : 1, f2 = ramp > 0 && tt + 0.5 * dt < ramp ? (tt + 0.5 * dt) / ramp : 1, f3 = ramp > 0 && tt + dt < ramp ? (tt + dt) / ramp : 1;
      h1[k] = Hs[k] + f1 * (A[k] * cos(w * tt) + B[k] * sin(w * tt));
      h2[k] = Hs[k] + f2 * (A[k] * cos(w * (tt + 0.5 * dt)) + B[k] * sin(w * (tt + 0.5 * dt)));
      h3[k] = Hs[k] + f3 * (A[k] * cos(w * (tt + dt)) + B[k] * sin(w * (tt + dt)));
    }
    rhs(m[0], m[1], m[2], h1, k1[0], k1[1], k1[2]);
    for (int k = 0; k < 3; k++) for (size_t p = 0; p < n; p++) t[k][p] = m[k][p] + 0.5 * dt * k1[k][p];
    rhs(t[0], t[1], t[2], h2, k2[0], k2[1], k2[2]);
    for (int k = 0; k < 3; k++) for (size_t p = 0; p < n; p++) t[k][p] = m[k][p] + 0.5 * dt * k2[k][p];
    rhs(t[0], t[1], t[2], h2, k3[0], k3[1], k3[2]);
    for (int k = 0; k < 3; k++) for (size_t p = 0; p < n; p++) t[k][p] = m[k][p] + dt * k3[k][p];
    rhs(t[0], t[1], t[2], h3, k4[0], k4[1], k4[2]);
    for (size_t p = 0; p < n; p++) {
      double v[3];
      for (int k = 0; k < 3; k++) v[k] = m[k][p] + dt * (k1[k][p] + 2 * k2[k][p] + 2 * k3[k][p] + k4[k][p]) / 6;
      double r = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); if (r == 0) r = 1;
      for (int k = 0; k < 3; k++) m[k][p] = v[k] / r;
    }
    long done = step + 1;
    if (ys && done % spp == 0) yspec(ys, done * dt, m);
    if (tr && done % (spp / NS) == 0) { double ang, mzm; fprintf(tr, "%.6f,%.6e,%.4f\n", done * dt, variance(m[0], m[1], m[2]), charge(m[0], m[1], m[2], &ang, &mzm)); }
    if (done > (long)(nper - navg) * spp && done % (spp / NS) == 0) {
      double ang, mzm, q = charge(m[0], m[1], m[2], &ang, &mzm);
      qs += q; qss += q * q; if (q < qmin) qmin = q; if (q > qmax) qmax = q; mzs += mzm; if (ang > angmax) angmax = ang; cnt++; qfin = q;
      double v = variance(m[0], m[1], m[2]); if (vfirst < 0) vfirst = v; vlast = v; if (v > vmax) vmax = v;
    }
  }
  if (tr) fclose(tr);
  if (ys) fclose(ys);
  if (init == 2) { FILE *f = fopen("final.bin", "wb"); for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < 3; k++) fwrite(&m[k][IDX(i, j)], 8, 1, f); fclose(f); }
  double qm = qs / cnt;
  printf("%ld,%.4f,%.4f,%.1f,%.1f,%.1f,%.4f,%.1f,%.3e,%.3e,%.3e\n", seed, qm, sqrt(fabs(qss / cnt - qm * qm)), qmin, qmax, qfin, mzs / cnt, angmax, vfirst, vlast, vmax);
  return 0;
}
