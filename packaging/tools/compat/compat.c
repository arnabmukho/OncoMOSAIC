#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <sys/types.h>
#include "sys/resource.h"
#include "sys/mman.h"
#include "sys/wait.h"

static uint64_t rand48_x = 0x1234ABCD330EULL;
void srand48(long seed) { rand48_x = (((uint64_t)(uint32_t)seed) << 16) | 0x330E; }
static uint64_t next48(void) {
    rand48_x = (0x5DEECE66DULL * rand48_x + 0xB) & 0xFFFFFFFFFFFFULL;
    return rand48_x;
}
double drand48(void) { return (double)next48() / 281474976710656.0; }
long lrand48(void) { return (long)(next48() >> 17); }

static void ft2tv(FILETIME ft, struct timeval *tv) {
    uint64_t t = ((uint64_t)ft.dwHighDateTime << 32 | ft.dwLowDateTime) / 10; /* microseconds */
    tv->tv_sec = (long)(t / 1000000); tv->tv_usec = (long)(t % 1000000);
}
int getrusage(int who, struct rusage *r) {
    FILETIME c, e, k, u; PROCESS_MEMORY_COUNTERS pmc;
    (void)who;
    GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u);
    ft2tv(u, &r->ru_utime); ft2tv(k, &r->ru_stime);
    r->ru_maxrss = GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof pmc) ? (long)(pmc.PeakWorkingSetSize / 1024) : 0;
    return 0;
}
int getrlimit(int res, struct rlimit *r) { (void)res; r->rlim_cur = r->rlim_max = 8192; return 0; } /* CRT stream limit raised via _setmaxstdio */
int setrlimit(int res, const struct rlimit *r) { (void)res; _setmaxstdio(r->rlim_cur > 8192 ? 8192 : (int)r->rlim_cur); return 0; }
/* Shared-memory index (bwa shm) and command pipes are not supported on Windows. */
void *mmap(void *a, size_t l, int p, int f, int fd, off_t o) { (void)a;(void)l;(void)p;(void)f;(void)fd;(void)o; errno = ENOSYS; return MAP_FAILED; }
int munmap(void *a, size_t l) { (void)a;(void)l; return 0; }
int shm_open(const char *n, int o, int m) { (void)n;(void)o;(void)m; errno = ENOSYS; return -1; }
int shm_unlink(const char *n) { (void)n; errno = ENOSYS; return -1; }
pid_t waitpid(pid_t p, int *s, int o) { (void)p;(void)o; if (s) *s = 0; return -1; }
int http_open(const char *f) { (void)f; errno = ENOSYS; return -1; }
int ftp_open(const char *f) { (void)f; errno = ENOSYS; return -1; }
pid_t vfork(void) { errno = ENOSYS; return -1; }
int kill(pid_t p, int s) { (void)p;(void)s; return -1; }
#endif
