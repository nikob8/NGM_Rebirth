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

/* what --also asks for: a field of the frames, or with field < 0 one on a pressure level (ngm_diag_at) */
#define MAX_ALSO 40
typedef struct { const char *name; int field; char part; double P; } Also;

static int read_also(char *name, Also *a)
{
    static const char *const parts[] = { "u", "v", "z", "avor" };
    a->name = name;
    for (a->field = 0; a->field < NGM_F_COUNT; a->field++)
        if (!strcmp(name, ngm_field_name(a->field))) return 1;
    a->field = -1;
    for (int k = 0; k < 4; k++) {
        const size_t n = strlen(parts[k]);
        char *end;
        if (strncmp(name, parts[k], n) || name[n] < '0' || name[n] > '9') continue;
        a->part = parts[k][0];
        a->P = 100.0 * strtod(name + n, &end);
        return !*end && a->P >= 100 && a->P <= 110000;
    }
    return 0;
}

static void write_also(NgmModel *M, const char *dir, int hour, const Also *also, int n)
{
    char path[1024], tmp[1040];
    snprintf(path, sizeof path, "%s/w_%03d.bin", dir, hour);
    snprintf(tmp, sizeof tmp, "%s.part", path);
    FILE *fp = fopen(tmp, "wb");
    if (!fp) { fprintf(stderr, "cannot write %s\n", tmp); return; }
    for (int gi = 0; gi < M->ngrids; gi++) {
        size_t n2 = (size_t)M->g[gi].nx * M->g[gi].ny;
        float *b = (float *)malloc(n2 * sizeof(float));
        for (int k = 0; k < n; k++) {
            if (also[k].field >= 0) ngm_diag(M, gi, also[k].field, b);
            else ngm_diag_at(M, gi, also[k].part, also[k].P, b);
            fwrite(b, sizeof(float), n2, fp);
        }
        free(b);
    }
    fclose(fp);
    rename(tmp, path);
}

/* what --soundings writes, to s_HHH.bin: the pressure and the height of the ground, and then the temperature, how far the dew point is below it, and
 * the wind towards the east and the north, each near the ground first and then in the layers from the lowest up to about 100 hPa.  Of all grids but
 * the finest, unless it is the only one: the next one lies under it and has its averages */
#define TOP 0.08
static const char *const air[] = { "t", "dew", "u", "v" };
static void write_soundings(NgmModel *M, const char *dir, int hour)
{
    char path[1024], tmp[1040];
    snprintf(path, sizeof path, "%s/s_%03d.bin", dir, hour);
    snprintf(tmp, sizeof tmp, "%s.part", path);
    FILE *fp = fopen(tmp, "wb");
    if (!fp) { fprintf(stderr, "cannot write %s\n", tmp); return; }
    for (int gi = 0; gi < (M->ngrids > 1 ? M->ngrids - 1 : 1); gi++) {
        const size_t n2 = (size_t)M->g[gi].nx * M->g[gi].ny;
        float *b = (float *)malloc(n2 * sizeof(float));
        ngm_diag(M, gi, NGM_F_PSFC, b); fwrite(b, sizeof(float), n2, fp);
        ngm_diag(M, gi, NGM_F_ZS, b); fwrite(b, sizeof(float), n2, fp);
        for (int part = 0; part < 4; part++) {
            if (part < 2) ngm_diag_layer(M, gi, air[part][0], M->nz, b);
            else ngm_diag(M, gi, part == 2 ? NGM_F_U10 : NGM_F_V10, b);
            fwrite(b, sizeof(float), n2, fp);
            for (int k = M->nz - 1; k >= 0 && M->sigf[k] > TOP; k--) {
                ngm_diag_layer(M, gi, air[part][0], k, b);
                fwrite(b, sizeof(float), n2, fp);
            }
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

/* ---- pressure at stations: the obs.csv that tools/fetch_obs.py writes ---- */

typedef struct { int hour; char name[16]; NgmObs o; } ObsLine;

static int by_hour(const void *a, const void *b)
{
    const ObsLine *x = a, *y = b;
    return x->hour != y->hour ? x->hour - y->hour : strcmp(x->name, y->name);
}

/* returns the number of lines, -1 if the file cannot be read; other lines, such as those of obs_fit.csv, are skipped */
static int read_obs(const char *path, ObsLine **out)
{
    FILE *fp = fopen(path, "r");
    if (!fp) return -1;
    int n = 0, room = 0;
    char line[256];
    *out = 0;
    while (fgets(line, sizeof line, fp)) {
        ObsLine b;
        char more;
        memset(&b, 0, sizeof b);
        if (sscanf(line, "%d,%15[^,],%lf,%lf,%lf,%lf,%d %c", &b.hour, b.name, &b.o.lat, &b.o.lon, &b.o.height, &b.o.p, &b.o.use, &more) != 7) continue;
        if (!(b.o.p > 300 && b.o.p < 1100 && b.o.lat > 0 && b.o.lat <= 90 && fabs(b.o.lon) <= 360 && b.o.height > -500 && b.o.height < 9000)) continue;
        b.o.p *= 100.0;
        b.o.use = b.o.use ? NGM_OBS_USE : NGM_OBS_COMPARE;
        if (n == room) {
            room = room ? 2 * room : 4096;
            ObsLine *bigger = realloc(*out, sizeof(ObsLine) * (size_t)room);
            if (!bigger) { fclose(fp); free(*out); return -1; }
            *out = bigger;
        }
        (*out)[n++] = b;
    }
    fclose(fp);
    if (n) qsort(*out, (size_t)n, sizeof(ObsLine), by_hour);
    return n;
}

/* the lines for this hour: assimilate them, or only compare if none is there to be used, and write down how it went */
static int take_obs(NgmModel *M, const NgmAssim *as, ObsLine *line, int n, int hour, FILE *out, int quiet)
{
    int a = 0, b, use = 0, rc = 0;
    while (a < n && line[a].hour < hour) a++;
    for (b = a; b < n && line[b].hour == hour; b++) use += line[b].o.use == NGM_OBS_USE;
    if (a == b) return 0;
    NgmObs *o = malloc(sizeof(NgmObs) * (size_t)(b - a));
    if (!o) return -1;
    for (int i = a; i < b; i++) o[i - a] = line[i].o;
    if (use) rc = ngm_assimilate(M, as, o, b - a);
    else ngm_compare(M, o, b - a);
    double s[2][2] = { { 0 } };       /* squares before and after, at the stations used and at the others */
    int count[2] = { 0 };
    for (int i = a; i < b; i++) {
        const NgmObs *x = &o[i - a];
        if (x->use == NGM_OBS_OUTSIDE) continue;
        fprintf(out, "%d,%s,%.4f,%.4f,%.1f,%.1f,%.2f,%.3f,%.3f,%d\n", hour, line[i].name, x->lat, x->lon, x->height, x->zs,
                0.01 * x->p, 0.01 * x->guess, 0.01 * x->analysis, x->use);
        if (x->use == NGM_OBS_REJECTED) continue;
        const int used = x->use == NGM_OBS_USE;
        const double e0 = 1000 * log(x->p / x->guess), e1 = 1000 * log(x->p / x->analysis);
        s[used][0] += e0 * e0; s[used][1] += e1 * e1; count[used]++;
    }
    fflush(out);
    if (!quiet && use) {
        printf("  +%3d h   %d stations assimilated: rms difference %.2f hPa before, %.2f after", hour, rc,
               sqrt(s[1][0] / (count[1] + 1e-9)), sqrt(s[1][1] / (count[1] + 1e-9)));
        if (count[0]) printf("; at %d stations held back %.2f before, %.2f after", count[0], sqrt(s[0][0] / count[0]), sqrt(s[0][1] / count[0]));
        printf("\n");
    }
    free(o);
    return rc;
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
         "  --also F,F,...   write these fields too, to w_HHH.bin: those of the frames by the names in meta.json,\n"
         "                   or u, v, z and avor with a pressure in hPa, such as z850, for the wind towards the\n"
         "                   east and the north, the height and the absolute vorticity there\n"
         "  --soundings H    write the air above every point too, every H hours, to s_HHH.bin: temperature, dew\n"
         "                   point and wind near the ground and in the layers up to about 100 hPa, on all grids\n"
         "                   but the finest.  \"air\" and \"sigma\" in meta.json say what is in it\n"
         "  --layout N       the grids: 6 for 182, 91 and 45 km, with the outermost from the pole to 18 S (default\n"
         "                   with the modern numerics), 7 without the 45 km one, 5 with a wall at the equator,\n"
         "                   4 for that with the smaller 45 km grid of the end of December 2026,\n"
         "                   2 for the 363, 182 and 91 km of 1985 (default with the original), 0 or 1 for\n"
         "                   the outermost or the outer two of these, 3 for the 1991 set-up, 182 and 91 km\n"
         "  --layers N       modern: 25 (default), or the 24 or 16 that it had until the end of December 2026\n"
         "  --numerics NAME  modern (default): fourth-order differences, Runge-Kutta, weak filter\n"
         "                   original: the NGM's own Lax-Wendroff scheme on its staggered grid,\n"
         "                   with its smoothing, nesting and layers (Phillips 1979, Hoke et al. 1989)\n"
         "  --package NAME   physics: modern or original (the operational NGM's radiation, boundary layer,\n"
         "                   convection and rain).  Default: the one that goes with the numerics\n"
         "  --dt S           time step on the outermost grid, seconds (default 800 for a 363 km grid and\n"
         "                   400 for a 182 km one, 200 with --layout 6 and 7; original 300 and 150)\n"
         "  --terrain NAME   mountains under the nested grids: mean (the mean height of the land around each\n"
         "                   point) or smooth (the starting analysis's, which is coarse, smoothed twice).\n"
         "                   Default: mean with the modern numerics, smooth with the original\n"
         "  --k4 X           modern: strength of the fourth-order filter at each step (default 0.004; the\n"
         "                   nested grids get 1.5 times that, and the outermost of --layout 6 and 7, with steps\n"
         "                   half as long, half)\n"
         "  --radiation MIN  original physics: minutes between radiation calculations (default 60;\n"
         "                   the NGM used 15 on its finest grid from December 1987)\n"
         "  --hold-mean N    original physics: 1 (default) holds the hemispheric mean temperature of each\n"
         "                   layer, as NMC did from October 1987; 0 lets the model cool, as before that;\n"
         "                   modern: 1 (default) holds the mean state of the tropics, 0 lets it drift\n"
         "  --smooth H       original: hours between passes of the NGM smoothing (default 0.5 as in 1988;\n"
         "                   3 as in 1979; 0 = never)\n"
         "  --smooth-outer N original: 1 also smooths the hemispheric grid, which the NGM did not (default 0)\n"
         "  --rhcrit X       modern physics: relative humidity at which grid-scale rain starts (default 0.95)\n"
         "  --quiet-start H  modern: hours over which a digital filter calms the start from an analysis\n"
         "                   (default 6, at most 24; 0 = none)\n"
         "  --learned N      modern, with --layout 6 and 7, 25 layers and the modern physics: 1 (default) takes out\n"
         "                   what the model gets wrong every time, as learned from 72 dates (src/ngm_learned.c),\n"
         "                   0 does not\n"
         "  --physics N      bit mask of physics packages, 0 = none, 63 = all (default)\n"
         "  --obs FILE       modern: assimilate the pressure at airports in FILE (made by tools/fetch_obs.py)\n"
         "                   and write how well the model fits them to obs_fit.csv\n"
         "  --spread KM      distance at which a station's correction is half as large (default 400)\n"
         "  --insert H       hours over which the correction is fed in (default 3; 0 = at once,\n"
         "                   as it always is at hour 0 when the filter of --quiet-start follows)\n"
         "  --errors G,O     standard errors of the first guess and of a station, hPa (default 0.4,0.25)\n"
         "  --obs-wind X     how much of the wind that balances the correction is added with it (default 1;\n"
         "                   0 = none)\n"
         "  --fade X         how fast the correction fades with height, as sigma to this power (default 2;\n"
         "                   0 = the same at all heights)\n"
         "  --follow H       draw the forecast to the analyses of the case, which must be 6 hours apart, within H\n"
         "                   hours, and write what that takes to taken.bin (tools/learn.py); --every has to divide 6 hours\n"
         "  --verify-only    write only the analysis frames (a_HHH.bin), without running the forecast\n"
         "  --quiet          no progress lines\n");
}

int main(int argc, char **argv)
{
    const char *casedir = 0, *ideal = 0, *out = "runs/latest", *obsfile = 0;
    NgmAssim as;
    ngm_assim_defaults(&as);
    Also also[MAX_ALSO];
    int nalso = 0, soundings = 0;
    double quiet_start = -1, hours = 48, every = 3, dt = 0, k4 = -1, rhcrit = -1, smooth = -1, rad = 0;
    int layout = -1, layers = 0, physics = -1, quiet = 0, verify_only = 0, follow = 0, learned = -1, numerics = NGM_NUM_MODERN, smooth_outer = -1, package = -1, terrain = -1, hold_mean = -1;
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
        else if (!strcmp(a, "--follow")) { follow = atoi(v); i++; }
        else if (!strcmp(a, "--also")) {
            char *p = strtok(argv[++i], ",");
            for (nalso = 0; p && nalso < MAX_ALSO && read_also(p, &also[nalso]); nalso++) p = strtok(0, ",");
            if (p || !nalso) { fprintf(stderr, "bad --also: 1 to %d names, such as u10,v10,z850,avor850\n", MAX_ALSO); return 2; }
        }
        else if (!strcmp(a, "--soundings")) {
            soundings = atoi(v); i++;
            if (soundings < 1) { fprintf(stderr, "bad --soundings: a number of hours, 1 or more\n"); return 2; }
        }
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
        else if (!strcmp(a, "--obs")) { obsfile = v; i++; }
        else if (!strcmp(a, "--spread")) { as.spread = 1000.0 * atof(v); i++; }
        else if (!strcmp(a, "--insert")) { as.hours = atof(v); i++; }
        else if (!strcmp(a, "--obs-wind")) { as.wind = atof(v); i++; }
        else if (!strcmp(a, "--fade")) { as.fade = atof(v); i++; }
        else if (!strcmp(a, "--errors")) {
            if (sscanf(v, "%lf,%lf", &as.err_guess, &as.err_obs) != 2) { usage(); return 2; }
            i++;
        }
        else if (!strcmp(a, "--quiet-start")) { quiet_start = atof(v); i++; }
        else if (!strcmp(a, "--learned")) { learned = atoi(v); i++; }
        else if (!strcmp(a, "--physics")) { physics = atoi(v); i++; }
        else { usage(); return 2; }
    }
    if (!casedir && !ideal) ideal = "moist";
    if (hours < 0 || hours > 24 * 30 || every <= 0) { fprintf(stderr, "bad --hours or --every\n"); return 2; }
    if (quiet_start != -1 && !(quiet_start >= 0 && quiet_start <= 24)) { fprintf(stderr, "bad --quiet-start: 0 to 24 hours\n"); return 2; }

    if (obsfile && (numerics != NGM_NUM_MODERN || !(as.spread >= 5e4 && as.spread <= 3e6) || !(as.hours >= 0) || !(as.err_guess > 0) || !(as.err_obs > 0) || !(as.wind >= 0) || !(as.fade >= 0))) {
        fprintf(stderr, "--obs goes with the modern numerics only; --spread must be 50 to 3000 km, and the errors more than 0\n");
        return 2;
    }
    ObsLine *obs = 0;
    int nobs = 0;
    if (obsfile) {
        nobs = read_obs(obsfile, &obs);
        if (nobs <= 0) { fprintf(stderr, nobs ? "cannot read %s\n" : "%s has no usable reports\n", obsfile); return 1; }
        if (obs[0].hour < 0 || obs[nobs - 1].hour > hours)
            fprintf(stderr, "note: %s goes from hour %d to %d; only the reports within the forecast count\n", obsfile, obs[0].hour, obs[nobs - 1].hour);
    }

    NgmConfig c;
    if (layout < 0) layout = numerics == NGM_NUM_ORIGINAL ? NGM_LAYOUT_1985 : NGM_LAYOUT_WIDE;
    ngm_default_config(&c, layout);
    if (numerics != NGM_NUM_MODERN) ngm_set_numerics(&c, numerics);
    if (layers && (numerics != NGM_NUM_MODERN || !ngm_set_layers(&c, layers))) {
        fprintf(stderr, "--layers must be 25, 24 or 16, and goes with the modern numerics only\n");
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
    if (quiet_start >= 0) c.quiet = 3600.0 * quiet_start;
    if (learned >= 0 || follow > 0) c.learned = follow > 0 ? 0 : learned;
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
        snprintf(path, sizeof path, "%s/w_%03d.bin", out, h); remove(path);
        snprintf(path, sizeof path, "%s/s_%03d.bin", out, h); remove(path);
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
    if (nalso) fprintf(fp, "],\n \"also\": [");
    for (int k = 0; k < nalso; k++) fprintf(fp, "%s\"%s\"", k ? "," : "", also[k].name);
    if (soundings) {
        int n = 0;
        fprintf(fp, "],\n \"sigma\": [1");
        for (int k = M->nz - 1; k >= 0 && M->sigf[k] > TOP; k--, n++) fprintf(fp, ",%.5f", M->sigf[k]);
        fprintf(fp, "],\n \"air\": [\"psfc\",\"zs\"");
        for (int part = 0; part < 4; part++)
            for (int k = 0; k <= n; k++) fprintf(fp, ",\"%s@%d\"", air[part], k);
    }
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

    FILE *of = 0;
    int next = 1;         /* the hour whose reports are the next to be taken */
    snprintf(path, sizeof path, "%s/obs_fit.csv", out);
    remove(path);
    if (obsfile) {
        if (!(of = fopen(path, "w"))) { fprintf(stderr, "cannot write %s\n", path); return 1; }
        fprintf(of, "hour,station,lat,lon,height_m,model_height_m,pressure_hpa,guess_hpa,analysis_hpa,use\n");
        if (take_obs(M, &as, obs, nobs, 0, of, quiet) < 0) { fprintf(stderr, "the assimilation failed\n"); return 1; }
    }

    if (follow > 0 && (!V || verify_only || every > 6 || fabs(6 / every - floor(6 / every + 0.5)) > 1e-6 || ngm_follow_begin(M, V, 3600.0 * follow))) { fprintf(stderr, "--follow needs a --case, and an --every that divides 6 hours\n"); return 2; }

    const long per = (long)(every * 3600.0 / c.dt0 + 0.5);
    const long nout = (long)(hours / every + 0.5);
    double t0 = now();
    write_frame(M, out, "f", 0);
    if (nalso) write_also(M, out, 0, also, nalso);
    if (soundings) write_soundings(M, out, 0);
    if (V) write_frame(V, out, "a", 0);
    write_status(out, hours > 0 ? "running" : "done", 0, hours, 0, "");
    if (!quiet) printf("NGM  %s  grids %d  dt %.0f s  %g h forecast  %s numerics, %s physics\n", title, M->ngrids, c.dt0, hours,
                       c.numerics == NGM_NUM_ORIGINAL ? "original" : "modern", c.package == NGM_PKG_ORIGINAL ? "original" : "modern");

    NgmModel *P = 0;      /* the initial analysis, kept as the persistence reference */
    if (casedir) { P = ngm_create(&c); ngm_init_analysis(P, &an.a); }

    for (long o = 1; o <= nout; o++) {
        while (follow > 0 && ngm_follow_until(M) < o * every * 3600.0 - 1) {
            const int next = (int)(ngm_follow_until(M) / 3600 + 0.5) + 6;
            AnFile vf;
            snprintf(path, sizeof path, "%s/analysis_%03d.ngma", casedir, next);
            if (read_analysis(path, &vf)) { fprintf(stderr, "--follow needs an analysis every 6 hours, and there is no %s\n", path); return 1; }
            ngm_init_analysis(V, &vf.a);
            ngm_follow_on(M, V, 3600.0 * next);
            free(vf.buf);
        }
        for (long s = 0; s < per && !M->blown && !verify_only; s++) {
            ngm_step(M);
            for (; of && !M->blown && M->time >= 3600.0 * next - 0.5 * c.dt0 - 1.0; next++)      /* at the step nearest to the hour */
                if (take_obs(M, &as, obs, nobs, next, of, quiet) < 0) {
                    write_status(out, "failed", next, hours, now() - t0, "the assimilation failed");
                    fprintf(stderr, "the assimilation failed\n");
                    return 1;
                }
        }
        int hr = (int)(o * every + 0.5);
        if (M->blown) {
            write_status(out, "failed", M->time / 3600, hours, now() - t0, "the integration became unstable");
            fprintf(stderr, "integration became unstable near hour %.0f\n", M->time / 3600);
            return 3;
        }
        if (!verify_only) write_frame(M, out, "f", hr);
        if (!verify_only && nalso) write_also(M, out, hr, also, nalso);
        if (!verify_only && soundings && hr % soundings == 0) write_soundings(M, out, hr);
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
    snprintf(path, sizeof path, "%s/taken.bin", out);
    if (follow > 0 && ngm_follow_write(M, path)) { fprintf(stderr, "cannot write %s\n", path); return 1; }
    if (sc) fclose(sc);
    if (of) fclose(of);
    free(obs);
    if (!quiet) printf("done in %.1f s\n", now() - t0);
    return 0;
}
