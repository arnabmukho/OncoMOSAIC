/* Minimal POSIX shims for building Unix bioinformatics tools natively with MinGW-w64. */
#ifndef ONCOMOSAIC_COMPAT_H
#define ONCOMOSAIC_COMPAT_H
#ifdef _WIN32
#ifdef __cplusplus
extern "C" {
#endif
/* Exact POSIX drand48 family (48-bit LCG) so random streams match Linux bit-for-bit. */
double drand48(void);
long lrand48(void);
void srand48(long seed);
#include <io.h>
#define fsync(fd) _commit(fd)
#ifndef SIGKILL
#define SIGKILL 9
#endif
#ifdef __cplusplus
}
#endif
#endif
#endif
