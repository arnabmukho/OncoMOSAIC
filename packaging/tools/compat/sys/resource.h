#ifndef COMPAT_SYS_RESOURCE_H
#define COMPAT_SYS_RESOURCE_H
#include <sys/time.h>
#define RUSAGE_SELF 0
struct rusage { struct timeval ru_utime, ru_stime; long ru_maxrss; };
int getrusage(int who, struct rusage *r);
#define RLIMIT_NOFILE 7
typedef unsigned long rlim_t;
struct rlimit { rlim_t rlim_cur, rlim_max; };
int getrlimit(int res, struct rlimit *r);
int setrlimit(int res, const struct rlimit *r);
#endif
