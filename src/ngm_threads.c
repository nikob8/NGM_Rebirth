/*
 * ngm_threads.c - the model on several processor cores in a browser
 *
 * The compiler turns each "omp parallel for" of the model into calls to a library that shares the work out, and
 * WebAssembly comes without one.  This is as much of it as the model needs.
 *
 * Every core has a worker of the page with an instance of the model's code, and all of them share one memory
 * (web/worker.js).  Thread 0 runs the model.  The others are in ngm_w_help(): they wait until it comes to a parallel
 * loop, do their part of it, and wait again.  Two loops of a forecast follow each other so closely that a thread
 * looks out for the next one for a while before it goes to sleep, because waking up takes longer than that.
 */
#if defined(NGM_WASM) && defined(_OPENMP)
#include "ngm.h"

#define MOST  16                /* threads */
#define STACK 524288            /* bytes for the local variables of a helper */
#define LOOK  20000             /* how often to look before going to sleep */

typedef void (*Loop)(void);     /* what the compiler makes of a loop; the true type depends on how many variables it needs */

static int threads = 1;
static struct { Loop loop; int argc, *argv; } job;
static int jobs, busy;          /* loops begun so far, and helpers that are still at work on the last of them */
static int next;                /* of a loop that is dealt out bit by bit: the first turn that nobody has taken yet */
static __attribute__((address_space(1))) int me;        /* a global of WebAssembly's own: every instance has another */
static char stacks[MOST][STACK] __attribute__((aligned(16)));

#define LOAD(x)     __atomic_load_n(&(x), __ATOMIC_SEQ_CST)
#define STORE(x, v) __atomic_store_n(&(x), v, __ATOMIC_SEQ_CST)
#define ADD(x, v)   __atomic_fetch_add(&(x), v, __ATOMIC_SEQ_CST)
#define WAKE(x, n)  __builtin_wasm_memory_atomic_notify(&(x), n)

static void wait_while(int *x, int is)
{
    for (int i = 0; i < LOOK; i++) if (LOAD(*x) != is) return;
    while (LOAD(*x) == is) __builtin_wasm_memory_atomic_wait32(x, is, -1);
}

/* this thread's part of the loop.  WebAssembly wants a function to be called with just as many arguments as it has. */
static void work(void)
{
    int id = me, zero = 0;
    const int *a = job.argv;
    switch (job.argc) {
#define CALL(n, types, args) case n: ((void (*)(int *, int *, types))job.loop)(&id, &zero, args); break;
#define T4 int, int, int, int
#define A4(i) a[i], a[i + 1], a[i + 2], a[i + 3]
#define T(...) __VA_ARGS__
    CALL(1, int, a[0])
    CALL(2, T(int, int), T(a[0], a[1]))
    CALL(3, T(int, int, int), T(a[0], a[1], a[2]))
    CALL(4, T(T4), T(A4(0)))
    CALL(5, T(T4, int), T(A4(0), a[4]))
    CALL(6, T(T4, int, int), T(A4(0), a[4], a[5]))
    CALL(7, T(T4, int, int, int), T(A4(0), a[4], a[5], a[6]))
    CALL(8, T(T4, T4), T(A4(0), A4(4)))
    CALL(9, T(T4, T4, int), T(A4(0), A4(4), a[8]))
    CALL(10, T(T4, T4, int, int), T(A4(0), A4(4), a[8], a[9]))
    CALL(11, T(T4, T4, int, int, int), T(A4(0), A4(4), a[8], a[9], a[10]))
    CALL(12, T(T4, T4, T4), T(A4(0), A4(4), A4(8)))
    CALL(13, T(T4, T4, T4, int), T(A4(0), A4(4), A4(8), a[12]))
    CALL(14, T(T4, T4, T4, int, int), T(A4(0), A4(4), A4(8), a[12], a[13]))
    CALL(15, T(T4, T4, T4, int, int, int), T(A4(0), A4(4), A4(8), a[12], a[13], a[14]))
    CALL(16, T(T4, T4, T4, T4), T(A4(0), A4(4), A4(8), A4(12)))
    default: __builtin_trap();
    }
}

/* ---- what the compiled model calls ---- */

int omp_get_thread_num(void) { return me; }
int omp_get_max_threads(void) { return threads; }

void __kmpc_fork_call(void *where, int argc, Loop loop, ...)
{
    __builtin_va_list a;
    __builtin_va_start(a, loop);
    job.loop = loop;
    job.argc = argc;
    job.argv = (int *)a;         /* one after the other in memory */
    next = 0;
    if (threads > 1) {
        STORE(busy, threads - 1);
        ADD(jobs, 1);
        WAKE(jobs, threads - 1);
    }
    work();
    for (int n; (n = LOAD(busy)) > 0;) wait_while(&busy, n);
    __builtin_va_end(a);
    (void)where;
}

/* schedule(static): one part for each thread, all of about the same length */
void __kmpc_for_static_init_4(void *where, int id, int kind, int *last, int *lo, int *hi, int *stride, int step, int chunk)
{
    const int first = *lo, n = *hi - first + 1;
    *lo = first + (int)((long long)n * id / threads);
    *hi = first + (int)((long long)n * (id + 1) / threads) - 1;
    *last = id == threads - 1;
    *stride = n;
    (void)where; (void)kind; (void)step; (void)chunk;
}
void __kmpc_for_static_init_4u(void *where, int id, int kind, int *last, unsigned *lo, unsigned *hi, int *stride, int step, int chunk)
{
    __kmpc_for_static_init_4(where, id, kind, last, (int *)lo, (int *)hi, stride, step, chunk);
}
void __kmpc_for_static_fini(void *where, int id) { (void)where; (void)id; }

/* schedule(dynamic, chunk): whoever is free takes the next few turns */
static struct { int lo, hi, step, chunk; } deal[MOST];
void __kmpc_dispatch_init_4(void *where, int id, int kind, int lo, int hi, int step, int chunk)
{
    deal[id].lo = lo; deal[id].hi = hi; deal[id].step = step; deal[id].chunk = chunk;
    (void)where; (void)kind;
}
int __kmpc_dispatch_next_4(void *where, int id, int *last, int *lo, int *hi, int *step)
{
    const int first = deal[id].lo, by = deal[id].step, turns = deal[id].hi < first ? 0 : (deal[id].hi - first) / by + 1;
    const int from = ADD(next, deal[id].chunk), to = from + deal[id].chunk < turns ? from + deal[id].chunk : turns;
    if (from >= turns) return 0;
    *lo = first + from * by;
    *hi = first + (to - 1) * by;
    *step = by;
    *last = to == turns;
    (void)where;
    return 1;
}
void __kmpc_dispatch_init_4u(void *where, int id, int kind, unsigned lo, unsigned hi, int step, int chunk)
{
    __kmpc_dispatch_init_4(where, id, kind, (int)lo, (int)hi, step, chunk);
}
int __kmpc_dispatch_next_4u(void *where, int id, int *last, unsigned *lo, unsigned *hi, int *step)
{
    return __kmpc_dispatch_next_4(where, id, last, (int *)lo, (int *)hi, step);
}

/* ---- what the page calls ---- */

#define EXPORT __attribute__((visibility("default")))

/* before the model is set up, and once all helpers are there: the number of threads with this one */
EXPORT void ngm_w_threads(int n) { threads = n < 1 ? 1 : (n > MOST ? MOST : n); }

/* where the stack of a helper begins, which its instance has to be told; id counts from 1 */
EXPORT void *ngm_w_stack(int id) { return stacks[id] + STACK; }

/* the life of a helper, which ends when its worker does */
EXPORT void ngm_w_help(int id)
{
    me = id;
    for (int seen = 0;; seen++) {
        wait_while(&jobs, seen);
        work();
        if (ADD(busy, -1) == 1) WAKE(busy, 1);
    }
}
#endif
