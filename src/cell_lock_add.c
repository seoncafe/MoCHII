/*---------------------------------------------------------------------------
 * MoCHII: add the contributions of one photon path to the sums of one cell,
 * while the other threads of the process may add to the same cell.
 *
 * A cell is guarded by one of 65536 locks, chosen by a hash of its number, so
 * two threads wait for each other only in the same cell or, rarely, in two
 * cells with the same lock.  A lock fills a cache line of 64 bytes.  All sums
 * of the cell are updated while the lock is held once; the contributions are
 * computed before the call.  The lock is taken with an acquire operation and
 * returned with a release operation, so the sums are plain memory inside.
 *-------------------------------------------------------------------------*/
#include <stdint.h>
#include <stddef.h>
#if defined(__x86_64__) || defined(__i386__)
#define WAIT_HINT() __builtin_ia32_pause()
#else
#define WAIT_HINT() ((void)0)
#endif

#define LOCK_BITS 16
typedef struct { uint32_t taken; char fill[60]; } cell_lock;
static cell_lock locks[1 << LOCK_BITS] __attribute__((aligned(64)));

/* sums[0..n-1] += add[0..n-1] for the cell with this number, and
 * *single += single_add unless single is NULL (one energy bin of the cell) */
void add_under_cell_lock(double *restrict sums, const double *restrict add, int64_t n,
                         int64_t cell, double *single, double single_add)
{
    /* multiplication by 2^64/golden ratio; the upper bits are the lock */
    uint32_t *taken = &locks[((uint64_t)cell*0x9E3779B97F4A7C15u) >> (64 - LOCK_BITS)].taken;
    for (;;) {
        if (!__atomic_exchange_n(taken, 1u, __ATOMIC_ACQUIRE)) break;
        while (__atomic_load_n(taken, __ATOMIC_RELAXED)) WAIT_HINT();
    }
    for (int64_t i = 0; i < n; i++) sums[i] += add[i];
    if (single) *single += single_add;
    __atomic_store_n(taken, 0u, __ATOMIC_RELEASE);
}
