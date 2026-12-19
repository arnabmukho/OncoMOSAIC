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
#include <fcntl.h>
#include <string.h>
#define index(s, c) strchr((s), (c))
#define pipe(fds) _pipe((fds), 65536, _O_BINARY)
int http_open(const char *fn);   /* network URLs unsupported on Windows builds */
int ftp_open(const char *fn);
#ifndef SIGKILL
#define SIGKILL 9
#endif
#ifdef __cplusplus
}
#endif
#endif
#endif
