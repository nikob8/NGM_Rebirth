/*
 * main.c - command-line driver: run a forecast and write frames for the viewer
 *
 *   ngm --case cases/superstorm93 --out runs/demo --hours 48
 *   ngm --ideal wave --out runs/wave --hours 240 --every 6
 */
#include <stdio.h>
#include <time.h>
#include "ngm.h"

typedef struct {
    NgmAnalysis a;
    float *buf;
    int year, month, day, hour;
} AnFile;

static int read_analysis(const char *path, AnFile *f)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return -1;
    fseek(fp, 0, SEEK_END);
    long n = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (n < 66 || n > (1L << 31)) { fclose(fp); return -2; }
    void *raw = malloc((size_t)n);
    if (!raw || fread(raw, 1, (size_t)n, fp) != (size_t)n) { fclose(fp); free(raw); return -3; }
    fclose(fp);
    int date[4];
    memset(f, 0, sizeof(*f));
    int rc = ngm_parse_analysis(raw, (size_t)n, &f->a, date, &f->buf);
    free(raw);
    if (rc) return rc;
    f->year = date[0]; f->month = date[1]; f->day = date[2]; f->hour = date[3];
    return 0;
}

static void write_frame(NgmModel *M, const char *dir, const char *prefix, int hour)
{
    char path[1024], tmp[1040];
    snprintf(path, sizeof path, "%s/%s_%03d.bin", dir, prefix, hour);
    snprintf(tmp, sizeof tmp, "%s.part", path);
    FILE *fp = fopen(tmp, "wb");
    if (!fp) { fprintf(stderr, "cannot write %s\n", tmp); return; }
    for (int gi = 0; gi < M->ngrids; gi++) {
        size_t n2 = (size_t)M->g[gi].nx * M->g[gi].ny;
        float *b = (float *)malloc(n2 * sizeof(float));
        for (int f = 0; f < NGM_F_COUNT; f++) {
            ngm_diag(M, gi, f, b);
            fwrite(b, sizeof(float), n2, fp);
        }
        free(b);
    }
    fclose(fp);
    rename(tmp, path);
}

/* root-mean-square difference of a field between two models on one grid, away from the edges */
static double rmse(NgmModel *A, NgmModel *B, int gi, int field, double *bias)
{
    NgmGrid *g = &A->g[gi];
    size_t n2 = (size_t)g->nx * g->ny;
    float *a = (float *)malloc(n2 * sizeof(float)), *b = (float *)malloc(n2 * sizeof(float));
    ngm_diag(A, gi, field, a);
    ngm_diag(B, gi, field, b);
    double s = 0, sb = 0, w = 0;
    const int m = NGM_NBAND + 2;
    for (int j = m; j < g->ny - m; j++)
        for (int i = m; i < g->nx - m; i++) {
            size_t ij = (size_t)j * g->nx + i;
            if (g->isghost && g->isghost[ij]) continue;
            if (g->lat[ij] < 20.0) continue;
            double d = a[ij] - b[ij], ar = 1.0 / g->map2[ij];
            s += d * d * ar; sb += d * ar; w += ar;
        }
    free(a); free(b);
    if (bias) *bias = sb / w;
    return sqrt(s / w);
}

static void write_status(const char *dir, const char *state, double hour, double total, double wall, const char *msg)
{
    char path[1024], tmp[1040];
    snprintf(path, sizeof path, "%s/status.json", dir);
    snprintf(tmp, sizeof tmp, "%s.part", path);
    FILE *fp = fopen(tmp, "w");
    if (!fp) return;
    fprintf(fp, "{\"state\":\"%s\",\"hour\":%.2f,\"hours\":%.2f,\"wall\":%.2f,\"message\":\"%s\"}\n", state, hour, total, wall, msg);
    fclose(fp);
    rename(tmp, path);
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void usage(void)
{
    puts("ngm - a compact re-creation of the NMC Nested Grid Model\n"
         "\n"
         "  --case DIR       start from the analysis in DIR (made by tools/fetch_era5.py)\n"
         "  --ideal NAME     idealised start instead: wave (dry baroclinic wave), moist, rest\n"
         "  --out DIR        where to write frames (default runs/latest)\n"
         "  --hours H        forecast length (default 48)\n"
         "  --every H        hours between output frames (default 3)\n"
         "  --layout N       the grids: 4 for 182, 91 and 45 km (default with the modern numerics),\n"
         "                   2 for the 363, 182 and 91 km of 1985 (default with the original), 0 or 1 for\n"
         "                   the outermost or the outer two of these, 3 for the 1991 set-up, 182 and 91 km\n"
         "  --layers N       modern: 24 (default), or the 16 that it had until the end of December 2026\n"
         "  --numerics NAME  modern (default): fourth-order differences, Runge-Kutta, weak filter\n"
         "                   original: the NGM's own Lax-Wendroff scheme on its staggered grid,\n"
         "                   with its smoothing, nesting and layers (Phillips 1979, Hoke et al. 1989)\n"
         "  --package NAME   physics: modern or original (the operational NGM's radiation, boundary layer,\n"
         "                   convection and rain).  Default: the one that goes with the numerics\n"
         "  --dt S           time step on the outermost grid, seconds (default 800 for a 363 km grid and\n"
         "                   400 for a 182 km one; original 300 and 150)\n"
         "  --terrain NAME   mountains under the nested grids: mean (the mean height of the land around each\n"
         "                   point) or smooth (the starting analysis's, which is coarse, smoothed twice).\n"
         "                   Default: mean with the modern numerics, smooth with the original\n"
         "  --k4 X           modern: strength of the fourth-order filter (default 0.004; the nested grids\n"
         "                   get 1.5 times that)\n"
         "  --radiation MIN  original physics: minutes between radiation calculations (default 60;\n"
         "                   the NGM used 15 on its finest grid from December 1987)\n"
         "  --hold-mean N    original physics: 1 (default) holds the hemispheric mean temperature of each\n"
         "                   layer, as NMC did from October 1987; 0 lets the model cool, as before that\n"
         "  --smooth H       original: hours between passes of the NGM smoothing (default 0.5 as in 1988;\n"
         "                   3 as in 1979; 0 = never)\n"
         "  --smooth-outer N original: 1 also smooths the hemispheric grid, which the NGM did not (default 0)\n"
         "  --rhcrit X       modern physics: relative humidity at which grid-scale rain starts (default 0.95)\n"
         "  --physics N      bit mask of physics packages, 0 = none, 63 = all (default)\n"
         "  --verify-only    write only the analysis frames (a_HHH.bin), without running the forecast\n"
         "  --quiet          no progress lines\n");
}

int main(int argc, char **argv)
{
    const char *casedir = 0, *ideal = 0, *out = "runs/latest";
    double hours = 48, every = 3, dt = 0, k4 = -1, rhcrit = -1, smooth = -1, rad = 0;
    int layout = -1, layers = 0, physics = -1, quiet = 0, verify_only = 0, numerics = NGM_NUM_MODERN, smooth_outer = -1, package = -1, terrain = -1, hold_mean = -1;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i], *v = i + 1 < argc ? argv[i + 1] : 0;
        if (!strcmp(a, "--quiet")) quiet = 1;
        else if (!strcmp(a, "--help") || !strcmp(a, "-h")) { usage(); return 0; }
        else if (!v) { usage(); return 2; }
        else if (!strcmp(a, "--case")) { casedir = v; i++; }
        else if (!strcmp(a, "--ideal")) { ideal = v; i++; }
        else if (!strcmp(a, "--out")) { out = v; i++; }
        else if (!strcmp(a, "--hours")) { hours = atof(v); i++; }
        else if (!strcmp(a, "--verify-only")) verify_only = 1;
        else if (!strcmp(a, "--every")) { every = atof(v); i++; }
        else if (!strcmp(a, "--layout")) { layout = atoi(v); i++; }
        else if (!strcmp(a, "--layers")) { layers = atoi(v); i++; }
        else if (!strcmp(a, "--numerics")) {
            if (!strcmp(v, "original") || !strcmp(v, "ngm") || !strcmp(v, "lw")) numerics = NGM_NUM_ORIGINAL;
            else if (!strcmp(v, "modern") || !strcmp(v, "rk4")) numerics = NGM_NUM_MODERN;
            else { fprintf(stderr, "--numerics must be modern or original\n"); return 2; }
            i++;
        }
        else if (!strcmp(a, "--package")) {
            if (!strcmp(v, "original") || !strcmp(v, "ngm")) package = NGM_PKG_ORIGINAL;
            else if (!strcmp(v, "modern")) package = NGM_PKG_MODERN;
            else { fprintf(stderr, "--package must be modern or original\n"); return 2; }
            i++;
        }
        else if (!strcmp(a, "--terrain")) {
            if (!strcmp(v, "mean")) terrain = NGM_TERRAIN_MEAN;
            else if (!strcmp(v, "smooth")) terrain = NGM_TERRAIN_SMOOTH;
            else { fprintf(stderr, "--terrain must be mean or smooth\n"); return 2; }
            i++;
        }
        else if (!strcmp(a, "--radiation")) { rad = atof(v); i++; }
        else if (!strcmp(a, "--hold-mean")) { hold_mean = atoi(v); i++; }
        else if (!strcmp(a, "--smooth")) { smooth = atof(v); i++; }
        else if (!strcmp(a, "--smooth-outer")) { smooth_outer = atoi(v); i++; }
        else if (!strcmp(a, "--dt")) { dt = atof(v); i++; }
        else if (!strcmp(a, "--k4")) { k4 = atof(v); i++; }
        else if (!strcmp(a, "--rhcrit")) { rhcrit = atof(v); i++; }
        else if (!strcmp(a, "--physics")) { physics = atoi(v); i++; }
        else { usage(); return 2; }
    }
    if (!casedir && !ideal) ideal = "moist";
    if (hours < 0 || hours > 24 * 30 || every <= 0) { fprintf(stderr, "bad --hours or --every\n"); return 2; }

    NgmConfig c;
    if (layout < 0) layout = numerics == NGM_NUM_ORIGINAL ? NGM_LAYOUT_1985 : NGM_LAYOUT_FINE;
    ngm_default_config(&c, layout);
    if (numerics != NGM_NUM_MODERN) ngm_set_numerics(&c, numerics);
    if (layers && (numerics != NGM_NUM_MODERN || !ngm_set_layers(&c, layers))) {
        fprintf(stderr, "--layers must be 24 or 16, and goes with the modern numerics only\n");
        return 2;
    }
    if (package >= 0) c.package = package;
    if (terrain >= 0) c.terrain = terrain;
    if (rad > 0) c.rad_every = 60.0 * rad;
    if (hold_mean >= 0) c.hold_mean = hold_mean;
    if (smooth >= 0) c.smooth_hours = smooth;
    if (smooth_outer >= 0) c.smooth_outer = smooth_outer;
    if (dt > 0) c.dt0 = dt;
    if (k4 >= 0) c.k4 = k4;
    if (rhcrit > 0) c.rhcrit = rhcrit;
    if (physics >= 0) c.physics = physics;

    char path[1024];
    AnFile an;
    memset(&an, 0, sizeof an);
    char title[256] = "", start[64] = "";
    if (casedir) {
        snprintf(path, sizeof path, "%s/analysis_000.ngma", casedir);
        int rc = read_analysis(path, &an);
        if (rc) { fprintf(stderr, "cannot read %s (%d)\n", path, rc); return 1; }
        c.year = an.year; c.month = an.month; c.day = an.day; c.hour = an.hour;
        snprintf(start, sizeof start, "%04d-%02d-%02dT%02d:00Z", an.year, an.month, an.day, an.hour);
        snprintf(title, sizeof title, "%s", casedir);
    } else {
        c.year = 2000; c.month = 3; c.day = 21; c.hour = 0;
        if (!strcmp(ideal, "wave") || !strcmp(ideal, "rest")) c.physics = physics >= 0 ? physics : 0;
        snprintf(title, sizeof title, "idealised: %s", ideal);
    }
    /* the time step must divide the output interval */
    {
        double per = every * 3600.0;
        long n = (long)(per / c.dt0 + 0.999);
        c.dt0 = per / n;
    }

    NgmModel *M = ngm_create(&c), *V = 0;
    if (!M) { fprintf(stderr, "out of memory\n"); return 1; }
    if (casedir) {
        if (ngm_init_analysis(M, &an.a)) { fprintf(stderr, "bad analysis\n"); return 1; }
        V = ngm_create(&c);
        ngm_init_analysis(V, &an.a);
    } else if (!strcmp(ideal, "wave")) ngm_init_baroclinic(M, 0, 20.0, 40.0, 1.0);
    else if (!strcmp(ideal, "rest")) ngm_init_rest(M, 3000.0);
    else ngm_init_baroclinic(M, 1, 20.0, 40.0, 3.0);

    /* clear frames left by an earlier run in the same directory */
    for (int h = 0; h <= 24 * 31; h++) {
        snprintf(path, sizeof path, "%s/f_%03d.bin", out, h); remove(path);
        snprintf(path, sizeof path, "%s/a_%03d.bin", out, h); remove(path);
    }
    snprintf(path, sizeof path, "%s/scores.csv", out); remove(path);

    /* metadata for the viewer */
    snprintf(path, sizeof path, "%s/meta.json", out);
    FILE *fp = fopen(path, "w");
    if (!fp) { fprintf(stderr, "cannot write to %s (does the directory exist?)\n", out); return 1; }
    fprintf(fp, "{\n \"title\": \"%s\",\n \"start\": \"%s\",\n \"hours\": %g,\n \"every\": %g,\n", title, start, hours, every);
    fprintf(fp, " \"lonc\": %g,\n \"re\": %.3f,\n \"nz\": %d,\n \"dt\": %g,\n \"verification\": %s,\n", c.lonc, M->re, M->nz, c.dt0, casedir ? "true" : "false");
    fprintf(fp, " \"numerics\": \"%s\",\n \"package\": \"%s\",\n", c.numerics == NGM_NUM_ORIGINAL ? "original" : "modern",
            c.package == NGM_PKG_ORIGINAL ? "original" : "modern");
    if (casedir) fprintf(fp, " \"terrain\": \"%s\",\n", c.terrain == NGM_TERRAIN_SMOOTH ? "smooth" : "mean");
    fprintf(fp, " \"fields\": [");
    for (int f = 0; f < NGM_F_COUNT; f++) fprintf(fp, "%s\"%s\"", f ? "," : "", ngm_field_name(f));
    fprintf(fp, "],\n \"grids\": [\n");
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        fprintf(fp, "  {\"nx\": %d, \"ny\": %d, \"dx\": %.3f, \"x0\": %.3f, \"y0\": %.3f, \"dt\": %g, \"parent\": %d}%s\n",
                g->nx, g->ny, g->dx, g->x0, g->y0, g->dt, g->parent, gi < M->ngrids - 1 ? "," : "");
    }
    fprintf(fp, " ]\n}\n");
    fclose(fp);

    snprintf(path, sizeof path, "%s/scores.csv", out);
    FILE *sc = casedir ? fopen(path, "w") : 0;
    if (sc) fprintf(sc, "hour,grid,mslp_rmse_hpa,mslp_persist_hpa,z500_rmse_m,z500_persist_m,z500_bias_m\n");

    const long per = (long)(every * 3600.0 / c.dt0 + 0.5);
    const long nout = (long)(hours / every + 0.5);
    double t0 = now();
    write_frame(M, out, "f", 0);
    if (V) write_frame(V, out, "a", 0);
    write_status(out, hours > 0 ? "running" : "done", 0, hours, 0, "");
    if (!quiet) printf("NGM  %s  grids %d  dt %.0f s  %g h forecast  %s numerics, %s physics\n", title, M->ngrids, c.dt0, hours,
                       c.numerics == NGM_NUM_ORIGINAL ? "original" : "modern", c.package == NGM_PKG_ORIGINAL ? "original" : "modern");

    NgmModel *P = 0;      /* the initial analysis, kept as the persistence reference */
    if (casedir) { P = ngm_create(&c); ngm_init_analysis(P, &an.a); }

    for (long o = 1; o <= nout; o++) {
        for (long s = 0; s < per && !M->blown && !verify_only; s++) ngm_step(M);
        int hr = (int)(o * every + 0.5);
        if (M->blown) {
            write_status(out, "failed", hr, hours, now() - t0, "the integration became unstable");
            fprintf(stderr, "integration became unstable near hour %d\n", hr);
            return 3;
        }
        if (!verify_only) write_frame(M, out, "f", hr);
        double a, b, v, m;
        ngm_stats(M, M->ngrids - 1, &a, &b, &v, &m);
        if (!quiet) printf("  +%3d h   ps %6.1f..%6.1f hPa   max wind %5.1f m/s   %5.1f s\n", hr, a / 100, b / 100, v, now() - t0);
        if (V) {
            snprintf(path, sizeof path, "%s/analysis_%03d.ngma", casedir, hr);
            AnFile vf;
            if (read_analysis(path, &vf) == 0) {
                ngm_init_analysis(V, &vf.a);
                write_frame(V, out, "a", hr);
                for (int gi = 0; gi < M->ngrids; gi++) {
                    double zb, r1 = rmse(M, V, gi, NGM_F_MSLP, 0), r2 = rmse(P, V, gi, NGM_F_MSLP, 0);
                    double r3 = rmse(M, V, gi, NGM_F_Z500, &zb), r4 = rmse(P, V, gi, NGM_F_Z500, 0);
                    if (sc && !verify_only) { fprintf(sc, "%d,%d,%.2f,%.2f,%.1f,%.1f,%.1f\n", hr, gi, r1, r2, r3, r4, zb); fflush(sc); }
                    if (!quiet && !verify_only && gi == M->ngrids - 1)
                        printf("           vs analysis: MSLP rmse %.1f hPa (persistence %.1f), Z500 rmse %.0f m (persistence %.0f)\n", r1, r2, r3, r4);
                }
                free(vf.buf);
            }
        }
        write_status(out, o == nout ? "done" : "running", hr, hours, now() - t0, "");
        fflush(stdout);
    }
    if (sc) fclose(sc);
    if (!quiet) printf("done in %.1f s\n", now() - t0);
    return 0;
}
