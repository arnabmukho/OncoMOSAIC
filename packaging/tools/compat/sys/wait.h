#ifndef COMPAT_SYS_WAIT_H
#define COMPAT_SYS_WAIT_H
#include <sys/types.h>
#define WNOHANG 1
#define WIFEXITED(s) 1
#define WEXITSTATUS(s) (s)
pid_t waitpid(pid_t pid, int *status, int options);
pid_t vfork(void);
int kill(pid_t pid, int sig);
#endif
