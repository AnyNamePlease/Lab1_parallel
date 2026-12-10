#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define MAX_ITER 1000

typedef struct {
    double x;
    double y;
} Point;

typedef struct {
    int tid;
    size_t start_idx;
    size_t count;
    Point *points;
    uint64_t seed;
} ThreadArg;

/* Fast thread-local PRNG (xorshift64*) */
static inline uint64_t xorshift64star(uint64_t *state) {
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * UINT64_C(2685821657736338717);
}

/* Uniform double in [0, 1) */
static inline double rand_unit(uint64_t *state) {
    return (double)(xorshift64star(state) >> 11) * (1.0 / 9007199254740992.0);
}

/* Check Mandelbrot membership: z_{n+1} = z_n^2 + c, |z_n| < 2, z_1 = 0 */
static inline int in_mandelbrot(double cx, double cy) {
    /* Quick cardioid and period-2 bulb check to speed up sampling */
    double q = (cx - 0.25) * (cx - 0.25) + cy * cy;
    if (q * (q + (cx - 0.25)) <= 0.25 * cy * cy) {
        return 1;
    }
    if ((cx + 1.0) * (cx + 1.0) + cy * cy <= 0.0625) {
        return 1;
    }

    double zx = 0.0;
    double zy = 0.0;
    for (int iter = 0; iter < MAX_ITER; ++iter) {
        double zx2 = zx * zx;
        double zy2 = zy * zy;
        if (zx2 + zy2 >= 4.0) {
            return 0;
        }
        zy = 2.0 * zx * zy + cy;
        zx = zx2 - zy2 + cx;
    }
    return 1;
}

static void *worker(void *arg) {
    ThreadArg *targ = (ThreadArg *)arg;
    uint64_t rng = targ->seed;
    if (rng == 0) {
        rng = 0x9E3779B97F4A7C15ULL ^ (uint64_t)(targ->tid + 1);
    }

    size_t found = 0;
    size_t target = targ->count;
    Point *out = targ->points + targ->start_idx;

    /* Sampling box covering the entire Mandelbrot set: x in [-2.0, 0.6], y in [-1.2, 1.2] */
    while (found < target) {
        double cx = -2.0 + 2.6 * rand_unit(&rng);
        double cy = -1.2 + 2.4 * rand_unit(&rng);
        if (in_mandelbrot(cx, cy)) {
            out[found].x = cx;
            out[found].y = cy;
            found++;
        }
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <nthreads> <npoints> [--no-csv]\n", argv[0]);
        return 1;
    }

    int nthreads = atoi(argv[1]);
    long long npoints_ll = atoll(argv[2]);
    int no_csv = (argc >= 4 && argv[3][0] == '-' && argv[3][1] == '-');

    if (nthreads <= 0 || npoints_ll <= 0) {
        fprintf(stderr, "Error: nthreads and npoints must be positive integers.\n");
        return 1;
    }

    size_t npoints = (size_t)npoints_ll;
    Point *points = (Point *)malloc(npoints * sizeof(Point));
    if (!points) {
        fprintf(stderr, "Error: failed to allocate memory for %zu points.\n", npoints);
        return 1;
    }

    pthread_t *threads = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
    ThreadArg *args = (ThreadArg *)malloc((size_t)nthreads * sizeof(ThreadArg));
    if (!threads || !args) {
        fprintf(stderr, "Error: failed to allocate thread structures.\n");
        free(points);
        free(threads);
        free(args);
        return 1;
    }

    struct timespec t_start, t_end;
    clock_gettime(CLOCK_MONOTONIC, &t_start);

    size_t base = npoints / (size_t)nthreads;
    size_t rem = npoints % (size_t)nthreads;
    size_t offset = 0;
    uint64_t time_seed = (uint64_t)t_start.tv_nsec ^ ((uint64_t)t_start.tv_sec << 32);

    for (int i = 0; i < nthreads; ++i) {
        size_t count = base + ((size_t)i < rem ? 1 : 0);
        args[i].tid = i;
        args[i].start_idx = offset;
        args[i].count = count;
        args[i].points = points;
        /* SplitMix-like per-thread seed */
        uint64_t s = time_seed + (uint64_t)(i + 1) * UINT64_C(0x9E3779B97F4A7C15);
        s = (s ^ (s >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
        s = (s ^ (s >> 27)) * UINT64_C(0x94D049BB133111EB);
        args[i].seed = s ^ (s >> 31);
        offset += count;

        if (pthread_create(&threads[i], NULL, worker, &args[i]) != 0) {
            fprintf(stderr, "Error: pthread_create failed at thread %d\n", i);
            return 1;
        }
    }

    for (int i = 0; i < nthreads; ++i) {
        pthread_join(threads[i], NULL);
    }

    clock_gettime(CLOCK_MONOTONIC, &t_end);
    double elapsed = (double)(t_end.tv_sec - t_start.tv_sec) +
                     (double)(t_end.tv_nsec - t_start.tv_nsec) * 1e-9;

    if (!no_csv) {
        printf("x,y\n");
        for (size_t i = 0; i < npoints; ++i) {
            printf("%.10f,%.10f\n", points[i].x, points[i].y);
        }
    }

    fprintf(stderr, "Threads: %d, Points: %zu, Time: %.6f s\n", nthreads, npoints, elapsed);

    free(args);
    free(threads);
    free(points);
    return 0;
}