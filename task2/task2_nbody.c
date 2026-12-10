#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define G_CONST 6.67430e-11
#define SOFTENING2 1e-12

typedef struct {
    double x, y, z;
} Vec3;

typedef struct {
    double m;
    double x, y, z;
    double vx, vy, vz;
} Body;

/* Portable barrier for macOS (Apple libc has no pthread_barrier_t) */
typedef struct {
    pthread_mutex_t mutex;
    pthread_cond_t cond;
    int count;
    int trip_count;
    int generation;
} my_barrier_t;

static int my_barrier_init(my_barrier_t *b, int trip_count) {
    if (trip_count <= 0) return -1;
    if (pthread_mutex_init(&b->mutex, NULL) != 0) return -1;
    if (pthread_cond_init(&b->cond, NULL) != 0) {
        pthread_mutex_destroy(&b->mutex);
        return -1;
    }
    b->count = 0;
    b->trip_count = trip_count;
    b->generation = 0;
    return 0;
}

static void my_barrier_destroy(my_barrier_t *b) {
    pthread_mutex_destroy(&b->mutex);
    pthread_cond_destroy(&b->cond);
}

static void my_barrier_wait(my_barrier_t *b) {
    pthread_mutex_lock(&b->mutex);
    int gen = b->generation;
    b->count++;
    if (b->count == b->trip_count) {
        b->count = 0;
        b->generation++;
        pthread_cond_broadcast(&b->cond);
    } else {
        while (gen == b->generation) {
            pthread_cond_wait(&b->cond, &b->mutex);
        }
    }
    pthread_mutex_unlock(&b->mutex);
}

typedef enum {
    METHOD_EULER = 0,
    METHOD_VERLET = 1
} IntegratorMethod;

typedef struct {
    int n;
    int nthreads;
    int nsteps;
    double dt;
    int use_newton3;
    IntegratorMethod method;
    int print_csv;
    Body *bodies;
    Vec3 *forces;       /* Global force array [n] */
    Vec3 *acc_prev;     /* Previous acceleration for Velocity Verlet [n] */
    Vec3 **local_forces;/* Per-thread force buffers [nthreads][n] for Newton3 */
    my_barrier_t barrier;
} SimContext;

typedef struct {
    int tid;
    SimContext *ctx;
} WorkerArg;

static void compute_forces_newton3(SimContext *ctx, int tid) {
    int n = ctx->n;
    int nthreads = ctx->nthreads;
    Body *b = ctx->bodies;
    Vec3 *lf = ctx->local_forces[tid];

    memset(lf, 0, (size_t)n * sizeof(Vec3));

    /* Cyclic distribution over p balances the triangular loop N(N-1)/2 */
    for (int p = tid; p < n; p += nthreads) {
        double px = b[p].x, py = b[p].y, pz = b[p].z, pm = b[p].m;
        double fpx = 0.0, fpy = 0.0, fpz = 0.0;

        for (int q = p + 1; q < n; ++q) {
            double dx = b[q].x - px;
            double dy = b[q].y - py;
            double dz = b[q].z - pz;
            double dist2 = dx * dx + dy * dy + dz * dz + SOFTENING2;
            double inv_dist = 1.0 / sqrt(dist2);
            double inv_dist3 = inv_dist * inv_dist * inv_dist;
            double mag = G_CONST * pm * b[q].m * inv_dist3;

            double fx = mag * dx;
            double fy = mag * dy;
            double fz = mag * dz;

            fpx += fx;
            fpy += fy;
            fpz += fz;

            lf[q].x -= fx;
            lf[q].y -= fy;
            lf[q].z -= fz;
        }
        lf[p].x += fpx;
        lf[p].y += fpy;
        lf[p].z += fpz;
    }
}

static void reduce_forces_newton3(SimContext *ctx, int tid) {
    int n = ctx->n;
    int nthreads = ctx->nthreads;
    for (int i = tid; i < n; i += nthreads) {
        double sx = 0.0, sy = 0.0, sz = 0.0;
        for (int t = 0; t < nthreads; ++t) {
            sx += ctx->local_forces[t][i].x;
            sy += ctx->local_forces[t][i].y;
            sz += ctx->local_forces[t][i].z;
        }
        ctx->forces[i].x = sx;
        ctx->forces[i].y = sy;
        ctx->forces[i].z = sz;
    }
}

static void compute_forces_naive(SimContext *ctx, int tid) {
    int n = ctx->n;
    int nthreads = ctx->nthreads;
    Body *b = ctx->bodies;

    for (int p = tid; p < n; p += nthreads) {
        double px = b[p].x, py = b[p].y, pz = b[p].z, pm = b[p].m;
        double fpx = 0.0, fpy = 0.0, fpz = 0.0;

        for (int q = 0; q < n; ++q) {
            if (p == q) continue;
            double dx = b[q].x - px;
            double dy = b[q].y - py;
            double dz = b[q].z - pz;
            double dist2 = dx * dx + dy * dy + dz * dz + SOFTENING2;
            double inv_dist = 1.0 / sqrt(dist2);
            double inv_dist3 = inv_dist * inv_dist * inv_dist;
            double mag = G_CONST * pm * b[q].m * inv_dist3;

            fpx += mag * dx;
            fpy += mag * dy;
            fpz += mag * dz;
        }
        ctx->forces[p].x = fpx;
        ctx->forces[p].y = fpy;
        ctx->forces[p].z = fpz;
    }
}

static void print_csv_row(double t, const Body *b, int n) {
    printf("%.6f", t);
    for (int i = 0; i < n; ++i) {
        printf(",%.6e,%.6e", b[i].x, b[i].y);
    }
    printf("\n");
}

static void *sim_worker(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    SimContext *ctx = wa->ctx;
    int tid = wa->tid;
    int n = ctx->n;
    int nthreads = ctx->nthreads;
    double dt = ctx->dt;
    Body *b = ctx->bodies;

    if (ctx->method == METHOD_VERLET) {
        /* Initial force calculation at t = 0 */
        if (ctx->use_newton3) {
            compute_forces_newton3(ctx, tid);
            my_barrier_wait(&ctx->barrier);
            reduce_forces_newton3(ctx, tid);
        } else {
            compute_forces_naive(ctx, tid);
        }
        for (int i = tid; i < n; i += nthreads) {
            double inv_m = 1.0 / b[i].m;
            ctx->acc_prev[i].x = ctx->forces[i].x * inv_m;
            ctx->acc_prev[i].y = ctx->forces[i].y * inv_m;
            ctx->acc_prev[i].z = ctx->forces[i].z * inv_m;
        }
        my_barrier_wait(&ctx->barrier);
    }

    for (int step = 0; step < ctx->nsteps; ++step) {
        if (ctx->method == METHOD_EULER) {
            if (ctx->use_newton3) {
                compute_forces_newton3(ctx, tid);
                my_barrier_wait(&ctx->barrier);
                reduce_forces_newton3(ctx, tid);
            } else {
                compute_forces_naive(ctx, tid);
            }
            my_barrier_wait(&ctx->barrier);

            /* 1st-order Semi-implicit / Explicit Euler (from manual: x += v*dt, v += a*dt) */
            for (int i = tid; i < n; i += nthreads) {
                double inv_m = 1.0 / b[i].m;
                b[i].x += b[i].vx * dt;
                b[i].y += b[i].vy * dt;
                b[i].z += b[i].vz * dt;
                b[i].vx += ctx->forces[i].x * inv_m * dt;
                b[i].vy += ctx->forces[i].y * inv_m * dt;
                b[i].vz += ctx->forces[i].z * inv_m * dt;
            }
            my_barrier_wait(&ctx->barrier);
        } else {
            /* Velocity Verlet:
               1) x(t+dt) = x(t) + v(t)*dt + 0.5*a(t)*dt^2
               2) compute F(t+dt) -> a(t+dt)
               3) v(t+dt) = v(t) + 0.5*(a(t) + a(t+dt))*dt */
            double half_dt2 = 0.5 * dt * dt;
            for (int i = tid; i < n; i += nthreads) {
                b[i].x += b[i].vx * dt + ctx->acc_prev[i].x * half_dt2;
                b[i].y += b[i].vy * dt + ctx->acc_prev[i].y * half_dt2;
                b[i].z += b[i].vz * dt + ctx->acc_prev[i].z * half_dt2;
            }
            my_barrier_wait(&ctx->barrier);

            if (ctx->use_newton3) {
                compute_forces_newton3(ctx, tid);
                my_barrier_wait(&ctx->barrier);
                reduce_forces_newton3(ctx, tid);
            } else {
                compute_forces_naive(ctx, tid);
            }
            my_barrier_wait(&ctx->barrier);

            for (int i = tid; i < n; i += nthreads) {
                double inv_m = 1.0 / b[i].m;
                double ax_new = ctx->forces[i].x * inv_m;
                double ay_new = ctx->forces[i].y * inv_m;
                double az_new = ctx->forces[i].z * inv_m;

                b[i].vx += 0.5 * (ctx->acc_prev[i].x + ax_new) * dt;
                b[i].vy += 0.5 * (ctx->acc_prev[i].y + ay_new) * dt;
                b[i].vz += 0.5 * (ctx->acc_prev[i].z + az_new) * dt;

                ctx->acc_prev[i].x = ax_new;
                ctx->acc_prev[i].y = ay_new;
                ctx->acc_prev[i].z = az_new;
            }
            my_barrier_wait(&ctx->barrier);
        }

        if (ctx->print_csv && tid == 0) {
            print_csv_row((step + 1) * dt, b, n);
        }
    }

    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr,
                "Usage: %s <tend> <input_file> [options]\n"
                "Options:\n"
                "  --threads T    Number of threads (default: 4)\n"
                "  --dt DT        Time step (default: 0.01)\n"
                "  --verlet       Use Velocity Verlet (default: Euler)\n"
                "  --no-newton3   Disable Newton's 3rd law optimization\n"
                "  --bench        Suppress CSV output for benchmarking\n",
                argv[0]);
        return 1;
    }

    double tend = atof(argv[1]);
    const char *filename = argv[2];
    int nthreads = 4;
    double dt = 0.01;
    IntegratorMethod method = METHOD_EULER;
    int use_newton3 = 1;
    int print_csv = 1;

    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--dt") == 0 && i + 1 < argc) {
            dt = atof(argv[++i]);
        } else if (strcmp(argv[i], "--verlet") == 0) {
            method = METHOD_VERLET;
        } else if (strcmp(argv[i], "--no-newton3") == 0) {
            use_newton3 = 0;
        } else if (strcmp(argv[i], "--bench") == 0) {
            print_csv = 0;
        } else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            return 1;
        }
    }

    if (tend <= 0.0 || dt <= 0.0 || nthreads <= 0) {
        fprintf(stderr, "Error: tend, dt, and nthreads must be positive.\n");
        return 1;
    }

    FILE *fp = fopen(filename, "r");
    if (!fp) {
        fprintf(stderr, "Error: cannot open file '%s'\n", filename);
        return 1;
    }

    int n = 0;
    if (fscanf(fp, "%d", &n) != 1 || n <= 0) {
        fprintf(stderr, "Error: invalid body count in '%s'\n", filename);
        fclose(fp);
        return 1;
    }

    Body *bodies = (Body *)malloc((size_t)n * sizeof(Body));
    if (!bodies) {
        fclose(fp);
        return 1;
    }

    for (int i = 0; i < n; ++i) {
        if (fscanf(fp, "%lf %lf %lf %lf %lf %lf %lf",
                   &bodies[i].m,
                   &bodies[i].x, &bodies[i].y, &bodies[i].z,
                   &bodies[i].vx, &bodies[i].vy, &bodies[i].vz) != 7) {
            fprintf(stderr, "Error: invalid body data at line %d\n", i + 2);
            free(bodies);
            fclose(fp);
            return 1;
        }
    }
    fclose(fp);

    SimContext ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.n = n;
    ctx.nthreads = nthreads;
    ctx.dt = dt;
    ctx.nsteps = (int)llround(tend / dt);
    if (ctx.nsteps < 1) ctx.nsteps = 1;
    ctx.use_newton3 = use_newton3;
    ctx.method = method;
    ctx.print_csv = print_csv;
    ctx.bodies = bodies;
    ctx.forces = (Vec3 *)calloc((size_t)n, sizeof(Vec3));
    ctx.acc_prev = (Vec3 *)calloc((size_t)n, sizeof(Vec3));

    if (use_newton3) {
        ctx.local_forces = (Vec3 **)malloc((size_t)nthreads * sizeof(Vec3 *));
        for (int t = 0; t < nthreads; ++t) {
            ctx.local_forces[t] = (Vec3 *)calloc((size_t)n, sizeof(Vec3));
        }
    }

    my_barrier_init(&ctx.barrier, nthreads);

    if (print_csv) {
        printf("t");
        for (int i = 0; i < n; ++i) {
            printf(",x%d,y%d", i + 1, i + 1);
        }
        printf("\n");
        print_csv_row(0.0, bodies, n);
    }

    pthread_t *threads = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
    WorkerArg *args = (WorkerArg *)malloc((size_t)nthreads * sizeof(WorkerArg));

    struct timespec t_start, t_end;
    clock_gettime(CLOCK_MONOTONIC, &t_start);

    for (int t = 0; t < nthreads; ++t) {
        args[t].tid = t;
        args[t].ctx = &ctx;
        pthread_create(&threads[t], NULL, sim_worker, &args[t]);
    }
    for (int t = 0; t < nthreads; ++t) {
        pthread_join(threads[t], NULL);
    }

    clock_gettime(CLOCK_MONOTONIC, &t_end);
    double elapsed = (double)(t_end.tv_sec - t_start.tv_sec) +
                     (double)(t_end.tv_nsec - t_start.tv_nsec) * 1e-9;

    fprintf(stderr, "N=%d, threads=%d, steps=%d, method=%s, newton3=%d, time=%.6f s\n",
            n, nthreads, ctx.nsteps,
            method == METHOD_VERLET ? "verlet" : "euler",
            use_newton3, elapsed);

    my_barrier_destroy(&ctx.barrier);
    if (use_newton3) {
        for (int t = 0; t < nthreads; ++t) free(ctx.local_forces[t]);
        free(ctx.local_forces);
    }
    free(args);
    free(threads);
    free(ctx.acc_prev);
    free(ctx.forces);
    free(bodies);
    return 0;
}