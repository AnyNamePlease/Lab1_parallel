#define _POSIX_C_SOURCE 200809L
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ==================== Custom RWLock (Section 2.3.2) ==================== */
typedef struct {
    pthread_mutex_t mutex;
    pthread_cond_t read_cond;
    pthread_cond_t write_cond;
    int active_readers;
    int waiting_readers;
    int waiting_writers;
    int active_writers;
} my_rwlock_t;

static int my_rwlock_init(my_rwlock_t *rw) {
    if (pthread_mutex_init(&rw->mutex, NULL) != 0) return -1;
    if (pthread_cond_init(&rw->read_cond, NULL) != 0) {
        pthread_mutex_destroy(&rw->mutex);
        return -1;
    }
    if (pthread_cond_init(&rw->write_cond, NULL) != 0) {
        pthread_cond_destroy(&rw->read_cond);
        pthread_mutex_destroy(&rw->mutex);
        return -1;
    }
    rw->active_readers = 0;
    rw->waiting_readers = 0;
    rw->waiting_writers = 0;
    rw->active_writers = 0;
    return 0;
}

static void my_rwlock_destroy(my_rwlock_t *rw) {
    pthread_cond_destroy(&rw->write_cond);
    pthread_cond_destroy(&rw->read_cond);
    pthread_mutex_destroy(&rw->mutex);
}

static void my_rwlock_rdlock(my_rwlock_t *rw) {
    pthread_mutex_lock(&rw->mutex);
    rw->waiting_readers++;
    while (rw->active_writers > 0 || rw->waiting_writers > 0) {
        pthread_cond_wait(&rw->read_cond, &rw->mutex);
    }
    rw->waiting_readers--;
    rw->active_readers++;
    pthread_mutex_unlock(&rw->mutex);
}

static void my_rwlock_wrlock(my_rwlock_t *rw) {
    pthread_mutex_lock(&rw->mutex);
    rw->waiting_writers++;
    while (rw->active_readers > 0 || rw->active_writers > 0) {
        pthread_cond_wait(&rw->write_cond, &rw->mutex);
    }
    rw->waiting_writers--;
    rw->active_writers = 1;
    pthread_mutex_unlock(&rw->mutex);
}

static void my_rwlock_unlock(my_rwlock_t *rw) {
    pthread_mutex_lock(&rw->mutex);
    if (rw->active_writers > 0) {
        rw->active_writers = 0;
    } else {
        rw->active_readers--;
    }

    if (rw->active_readers == 0 && rw->waiting_writers > 0) {
        pthread_cond_signal(&rw->write_cond);
    } else if (rw->waiting_writers == 0 && rw->waiting_readers > 0) {
        pthread_cond_broadcast(&rw->read_cond);
    }
    pthread_mutex_unlock(&rw->mutex);
}

/* ==================== Sorted Singly Linked List ==================== */
typedef struct list_node_s {
    int data;
    struct list_node_s *next;
} list_node_t;

static int Member(list_node_t *head, int value) {
    list_node_t *curr = head;
    while (curr != NULL && curr->data < value) {
        curr = curr->next;
    }
    return (curr != NULL && curr->data == value);
}

static int Insert(list_node_t **head_pp, int value) {
    list_node_t *curr = *head_pp;
    list_node_t *pred = NULL;
    while (curr != NULL && curr->data < value) {
        pred = curr;
        curr = curr->next;
    }
    if (curr != NULL && curr->data == value) {
        return 0; /* Already present */
    }
    list_node_t *temp = (list_node_t *)malloc(sizeof(list_node_t));
    if (!temp) return 0;
    temp->data = value;
    temp->next = curr;
    if (pred == NULL) {
        *head_pp = temp;
    } else {
        pred->next = temp;
    }
    return 1;
}

static int Delete(list_node_t **head_pp, int value) {
    list_node_t *curr = *head_pp;
    list_node_t *pred = NULL;
    while (curr != NULL && curr->data < value) {
        pred = curr;
        curr = curr->next;
    }
    if (curr != NULL && curr->data == value) {
        if (pred == NULL) {
            *head_pp = curr->next;
        } else {
            pred->next = curr->next;
        }
        free(curr);
        return 1;
    }
    return 0;
}

static void FreeList(list_node_t *head) {
    while (head != NULL) {
        list_node_t *next = head->next;
        free(head);
        head = next;
    }
}

/* ==================== Benchmark Harness ==================== */
typedef enum {
    LOCK_MY_RWLOCK = 0,
    LOCK_PTHREAD_RWLOCK = 1,
    LOCK_MUTEX = 2
} LockType;

typedef struct {
    list_node_t *head;
    LockType lock_type;
    my_rwlock_t my_rwlock;
    pthread_rwlock_t sys_rwlock;
    pthread_mutex_t mutex;
    int nthreads;
    long total_ops;
    double member_frac;
    double insert_frac;
    int max_key;
} BenchCtx;

typedef struct {
    int tid;
    BenchCtx *ctx;
    uint64_t seed;
    long member_cnt;
    long insert_cnt;
    long delete_cnt;
} WorkerArg;

static inline uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * UINT64_C(2685821657736338717);
}

static inline double rand_01(uint64_t *s) {
    return (double)(xorshift64(s) >> 11) * (1.0 / 9007199254740992.0);
}

static inline void rdlock_acquire(BenchCtx *ctx) {
    if (ctx->lock_type == LOCK_MY_RWLOCK) my_rwlock_rdlock(&ctx->my_rwlock);
    else if (ctx->lock_type == LOCK_PTHREAD_RWLOCK) pthread_rwlock_rdlock(&ctx->sys_rwlock);
    else pthread_mutex_lock(&ctx->mutex);
}

static inline void wrlock_acquire(BenchCtx *ctx) {
    if (ctx->lock_type == LOCK_MY_RWLOCK) my_rwlock_wrlock(&ctx->my_rwlock);
    else if (ctx->lock_type == LOCK_PTHREAD_RWLOCK) pthread_rwlock_wrlock(&ctx->sys_rwlock);
    else pthread_mutex_lock(&ctx->mutex);
}

static inline void lock_release(BenchCtx *ctx) {
    if (ctx->lock_type == LOCK_MY_RWLOCK) my_rwlock_unlock(&ctx->my_rwlock);
    else if (ctx->lock_type == LOCK_PTHREAD_RWLOCK) pthread_rwlock_unlock(&ctx->sys_rwlock);
    else pthread_mutex_unlock(&ctx->mutex);
}

static void *ll_worker(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    BenchCtx *ctx = wa->ctx;
    uint64_t rng = wa->seed;

    long my_ops = ctx->total_ops / ctx->nthreads;
    if (wa->tid < ctx->total_ops % ctx->nthreads) my_ops++;

    double m_thresh = ctx->member_frac;
    double i_thresh = ctx->member_frac + ctx->insert_frac;

    for (long i = 0; i < my_ops; ++i) {
        double choice = rand_01(&rng);
        int val = (int)(xorshift64(&rng) % (uint64_t)ctx->max_key);

        if (choice < m_thresh) {
            rdlock_acquire(ctx);
            Member(ctx->head, val);
            lock_release(ctx);
            wa->member_cnt++;
        } else if (choice < i_thresh) {
            wrlock_acquire(ctx);
            Insert(&ctx->head, val);
            lock_release(ctx);
            wa->insert_cnt++;
        } else {
            wrlock_acquire(ctx);
            Delete(&ctx->head, val);
            lock_release(ctx);
            wa->delete_cnt++;
        }
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr,
                "Usage: %s <lock_type: my_rwlock|pthread_rwlock|mutex> <nthreads> "
                "<init_keys> <total_ops> <member_frac> [insert_frac]\n",
                argv[0]);
        return 1;
    }

    BenchCtx ctx;
    memset(&ctx, 0, sizeof(ctx));

    if (strcmp(argv[1], "my_rwlock") == 0) ctx.lock_type = LOCK_MY_RWLOCK;
    else if (strcmp(argv[1], "pthread_rwlock") == 0) ctx.lock_type = LOCK_PTHREAD_RWLOCK;
    else if (strcmp(argv[1], "mutex") == 0) ctx.lock_type = LOCK_MUTEX;
    else {
        fprintf(stderr, "Error: unknown lock_type '%s'\n", argv[1]);
        return 1;
    }

    ctx.nthreads = atoi(argv[2]);
    int init_keys = atoi(argv[3]);
    ctx.total_ops = atol(argv[4]);
    ctx.member_frac = atof(argv[5]);
    ctx.insert_frac = (argc >= 7) ? atof(argv[6]) : (1.0 - ctx.member_frac) * 0.5;
    ctx.max_key = 65536;

    if (ctx.nthreads <= 0 || init_keys < 0 || ctx.total_ops <= 0) {
        fprintf(stderr, "Error: invalid numeric parameters.\n");
        return 1;
    }

    my_rwlock_init(&ctx.my_rwlock);
    pthread_rwlock_init(&ctx.sys_rwlock, NULL);
    pthread_mutex_init(&ctx.mutex, NULL);

    uint64_t init_rng = 0x123456789ABCDEF0ULL;
    int inserted = 0;
    while (inserted < init_keys) {
        int val = (int)(xorshift64(&init_rng) % (uint64_t)ctx.max_key);
        if (Insert(&ctx.head, val)) {
            inserted++;
        }
    }

    pthread_t *threads = (pthread_t *)malloc((size_t)ctx.nthreads * sizeof(pthread_t));
    WorkerArg *args = (WorkerArg *)calloc((size_t)ctx.nthreads, sizeof(WorkerArg));

    struct timespec t_start, t_end;
    clock_gettime(CLOCK_MONOTONIC, &t_start);

    uint64_t base_seed = (uint64_t)t_start.tv_nsec ^ ((uint64_t)t_start.tv_sec << 32);
    for (int i = 0; i < ctx.nthreads; ++i) {
        args[i].tid = i;
        args[i].ctx = &ctx;
        uint64_t s = base_seed + (uint64_t)(i + 1) * UINT64_C(0x9E3779B97F4A7C15);
        args[i].seed = s ? s : (uint64_t)(i + 1);
        pthread_create(&threads[i], NULL, ll_worker, &args[i]);
    }
    for (int i = 0; i < ctx.nthreads; ++i) {
        pthread_join(threads[i], NULL);
    }

    clock_gettime(CLOCK_MONOTONIC, &t_end);
    double elapsed = (double)(t_end.tv_sec - t_start.tv_sec) +
                     (double)(t_end.tv_nsec - t_start.tv_nsec) * 1e-9;

    printf("lock=%s threads=%d init=%d ops=%ld member=%.3f insert=%.3f time=%.6f\n",
           argv[1], ctx.nthreads, init_keys, ctx.total_ops,
           ctx.member_frac, ctx.insert_frac, elapsed);

    free(args);
    free(threads);
    FreeList(ctx.head);
    my_rwlock_destroy(&ctx.my_rwlock);
    pthread_rwlock_destroy(&ctx.sys_rwlock);
    pthread_mutex_destroy(&ctx.mutex);
    return 0;
}