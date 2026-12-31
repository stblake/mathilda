/*
 * process.c -- Run and RunProcess (see process.h).
 *
 * Run is ISO C system(): the command shares Mathilda's terminal, and the value
 * is the status system() returns, undecoded (256 for exit code 1 on a POSIX
 * host), as in the reference.
 *
 * RunProcess (POSIX) is fork + execve with three pipes and a poll() loop that
 * feeds the child's input and drains both of its outputs at once, so no amount
 * of data on any of the three can deadlock.  Points worth knowing:
 *
 *   - Everything the child needs (argv, environment, the PATH candidates) is
 *     built before the fork: Mathilda has threads, so between fork and execve
 *     only async-signal-safe calls are allowed.
 *   - A failed chdir / execve reports its stage and errno through a fourth,
 *     close-on-exec pipe, which is how "no such program" is told apart from a
 *     program that ran and exited with 127.
 *   - The loop wakes every POLL_MS to look at Ctrl-C and at the TimeConstrained
 *     deadline; either one kills the child, and the evaluator's next poll raises
 *     the abort.  An AbortProtect defers both, as everywhere.
 *   - tc_async_defer_push/pop keep TimeConstrained's SIGPROF backstop from
 *     jumping out of the loop, which would leak the child and the descriptors.
 *
 * Native Windows has no fork: RunProcess::nosup and $Failed there.
 */

/* fork, pipe, poll, sigaction, F_DUPFD_CLOEXEC: POSIX.1-2008, which glibc hides
 * under -std=c99 unless asked for before the first include. */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "process.h"

#include "assoc.h"
#include "attr.h"
#include "checked_alloc.h"
#include "common.h"
#include "core.h"
#include "files.h"
#include "memacct.h"
#include "message.h"
#include "mtime.h"
#include "print.h"
#include "sym_names.h"
#include "symtab.h"
#include "term/term_interrupt.h"
#include "term/term_status.h"

#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef _WIN32
#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;
#else
#include <windows.h>
#endif

/* ------------------------------------------------------------------ Run */

static bool g_private_stdin = false;

void process_set_private_stdin(bool is_private) { g_private_stdin = is_private; }

/* The OutputForm texts of args[0..n), separated by single spaces. */
static char* join_outputform(Expr* const* args, size_t n) {
    char* cmd = NULL;
    size_t len = 0;
    for (size_t i = 0; i < n; i++) {
        char* t = expr_to_string_outputform(args[i]);
        size_t tl = t ? strlen(t) : 0;
        char* grown = realloc(cmd, len + tl + 2);
        if (!grown) { free(t); free(cmd); return NULL; }
        cmd = grown;
        if (i) cmd[len++] = ' ';
        if (tl) memcpy(cmd + len, t, tl);
        len += tl;
        cmd[len] = '\0';
        free(t);
    }
    return cmd;
}

/* system(cmd), reading an empty input when Mathilda's own is private. */
static int run_shell(const char* cmd) {
#ifndef _WIN32
    int saved = -1;
    if (g_private_stdin) {
        int null = open("/dev/null", O_RDONLY);
        saved = fcntl(0, F_DUPFD_CLOEXEC, 3);
        if (null >= 0 && saved >= 0) dup2(null, 0);
        if (null > 0) close(null);
    }
#endif
    int st = system(cmd);
#ifndef _WIN32
    if (saved >= 0) { dup2(saved, 0); close(saved); }
    /* system() ignores SIGINT while it waits: pass a Ctrl-C that ended the
     * command on to the evaluation (contract in term_interrupt.h). */
    if (st != -1 && ((WIFSIGNALED(st) && WTERMSIG(st) == SIGINT) ||
                     (WIFEXITED(st) && WEXITSTATUS(st) == 128 + SIGINT)))
        mth_interrupt_request();
#endif
    return st;
}

/*
 * Run[expr, ...] -- the shell runs the OutputForm text of the arguments, joined
 * by spaces.  The value is system()'s, undecoded.
 */
Expr* builtin_run(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count == 0) return NULL;
    char* cmd = join_outputform(res->data.function.args, res->data.function.arg_count);
    if (!cmd) return mth_nomem_abort();
    /* What Mathilda printed so far comes before what the command prints. */
    fflush(stdout);
    fflush(stderr);
    term_status_suspend();      /* the command owns the terminal while it runs */
    int st = run_shell(cmd);
    term_status_resume();
    free(cmd);
    return expr_new_integer(st);
}

/* ------------------------------------------------------------ RunProcess */

#ifndef _WIN32   /* used only by the POSIX RunProcess */
typedef enum { PROP_ALL, PROP_EXITCODE, PROP_STDOUT, PROP_STDERR, PROP_BAD, PROP_NONE } Prop;

/* PROP_BAD: a string that names no property.  PROP_NONE: not a property at all. */
static Prop read_prop(const Expr* e) {
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_All) return PROP_ALL;
    if (e->type != EXPR_STRING) return PROP_NONE;
    if (strcmp(e->data.string, "ExitCode") == 0) return PROP_EXITCODE;
    if (strcmp(e->data.string, "StandardOutput") == 0) return PROP_STDOUT;
    if (strcmp(e->data.string, "StandardError") == 0) return PROP_STDERR;
    return PROP_BAD;
}

/* The value of option `name`: the call's own (from args[from] on; the first one
 * wins), else the Options[RunProcess] default.  Borrowed. */
static const Expr* read_option(const Expr* call, size_t from, const char* name) {
    const Expr* src[2] = { call, symtab_get_options("RunProcess") };
    size_t start[2] = { from, 0 };
    for (int k = 0; k < 2; k++) {
        if (!src[k] || src[k]->type != EXPR_FUNCTION) continue;
        for (size_t i = start[k]; i < src[k]->data.function.arg_count; i++) {
            const Expr* r = src[k]->data.function.args[i];
            if (is_rule2(r) && r->data.function.args[0]->type == EXPR_SYMBOL &&
                r->data.function.args[0]->data.symbol.name == name)
                return r->data.function.args[1];
        }
    }
    return NULL;
}

static bool is_inherited(const Expr* e) {
    return !e || (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Inherited);
}

#endif

static Expr* failed(void) { return expr_new_symbol(SYM_DollarFailed); }

#define POLL_MS 50          /* how often a running child is checked for an abort */

/* Must the wait end now?  Records a passed deadline, so the evaluator's next
 * poll raises the abort. */
static bool wait_aborted(void) {
    if (tc_deadline_passed()) tc_note_deadline();
    return mth_interrupt_should_stop() || cf_abort_actionable();
}

#ifdef _WIN32

/* Is p[0, n) an absolute path: "X:\..." / "X:/..." or a UNC "\\server\..."? A
 * relative PATH entry ("bin", ".", "") is resolved against the current
 * directory, which is exactly what must never supply the program. */
static bool win_path_absolute(const char* p, size_t n) {
    if (n >= 3 && ((p[0] >= 'A' && p[0] <= 'Z') || (p[0] >= 'a' && p[0] <= 'z')) &&
        p[1] == ':' && (p[2] == '\\' || p[2] == '/'))
        return true;
    return n >= 2 && (p[0] == '\\' || p[0] == '/') && (p[1] == '\\' || p[1] == '/');
}

static bool win_is_file(const char* path) {
    DWORD a = GetFileAttributesA(path);
    return a != INVALID_FILE_ATTRIBUTES && !(a & FILE_ATTRIBUTE_DIRECTORY);
}

/* dir[0, n) \ name ext, malloc'd; NULL when out of memory. */
static char* win_join(const char* dir, size_t n, const char* name, const char* ext) {
    size_t nl = strlen(name), el = strlen(ext);
    bool sep = n > 0 && dir[n - 1] != '\\' && dir[n - 1] != '/';
    char* s = malloc(n + 1 + nl + el + 1);
    if (!s) return NULL;
    memcpy(s, dir, n);
    if (sep) s[n++] = '\\';
    memcpy(s + n, name, nl);
    memcpy(s + n + nl, ext, el + 1);
    return s;
}

/* The full path of program `name` (malloc'd), or NULL when there is none: the
 * system directory (System32) first, then the ABSOLUTE entries of the PATH, in
 * order. The current directory and relative PATH entries are never searched --
 * CreateProcess given no application name would look in the current directory
 * (and beside Mathilda.exe) first, so a curl.exe planted in the folder a user
 * works in would run instead. A name without an extension gets ".exe". A name
 * that is itself a path is used only when absolute. */
static char* win_find_program(const char* name) {
    const char* base = name + strcspn(name, "\\/:");
    if (*base) {
        size_t n = strlen(name);
        return win_path_absolute(name, n) && win_is_file(name) ? mathilda_strdup(name) : NULL;
    }
    const char* ext = strchr(name, '.') ? "" : ".exe";
    char sys[MAX_PATH];
    UINT sn = GetSystemDirectoryA(sys, (UINT)sizeof sys);
    if (sn > 0 && sn < sizeof sys) {
        char* c = win_join(sys, sn, name, ext);
        if (!c || win_is_file(c)) return c;
        free(c);
    }
    const char* path = getenv("PATH");
    while (path && *path) {
        const char* end = strchr(path, ';');
        size_t len = end ? (size_t)(end - path) : strlen(path);
        const char* d = path;
        if (len >= 2 && d[0] == '"' && d[len - 1] == '"') { d++; len -= 2; }
        if (win_path_absolute(d, len)) {
            char* c = win_join(d, len, name, ext);
            if (!c || win_is_file(c)) return c;
            free(c);
        }
        path = end ? end + 1 : NULL;
    }
    return NULL;
}

/* No fork here: CreateProcess, given the program's full path as its application
 * name (win_find_program), so that it searches nowhere itself. */
ProcessOutcome process_run(const char* const* argv, int* code) {
    char* prog = win_find_program(argv[0]);
    if (!prog) return PROCESS_NOT_STARTED;
    size_t len = strlen(prog) + 4;
    for (size_t i = 1; argv[i]; i++) len += strlen(argv[i]) + 3;
    char* cmd = malloc(len);
    if (!cmd) { free(prog); return PROCESS_NOT_STARTED; }
    char* w = cmd + sprintf(cmd, "\"%s\"", prog);
    for (size_t i = 1; argv[i]; i++) w += sprintf(w, " \"%s\"", argv[i]);

    STARTUPINFOA si;
    PROCESS_INFORMATION pi;
    memset(&si, 0, sizeof si);
    memset(&pi, 0, sizeof pi);
    si.cb = sizeof si;
    BOOL ok = CreateProcessA(prog, cmd, NULL, NULL, FALSE, CREATE_NO_WINDOW, NULL, NULL, &si, &pi);
    free(cmd);
    free(prog);
    if (!ok) return PROCESS_NOT_STARTED;
    ProcessOutcome how = PROCESS_EXITED;
    while (WaitForSingleObject(pi.hProcess, POLL_MS) == WAIT_TIMEOUT) {
        if (!wait_aborted()) continue;
        TerminateProcess(pi.hProcess, 1);
        WaitForSingleObject(pi.hProcess, INFINITE);
        how = PROCESS_ABORTED;
        break;
    }
    DWORD st = 1;
    GetExitCodeProcess(pi.hProcess, &st);
    *code = (int)st;
    CloseHandle(pi.hThread);
    CloseHandle(pi.hProcess);
    return how;
}

Expr* builtin_runprocess(Expr* res) {
    (void)res;
    mth_message("RunProcess", "nosup", "RunProcess is not supported on this platform; use Run.");
    return failed();
}

#else /* POSIX */

/* A NULL-terminated vector of owned strings. */
typedef struct { char** v; size_t n; } StrVec;

static void sv_free(StrVec* s) {
    for (size_t i = 0; i < s->n; i++) free(s->v[i]);
    free(s->v);
    s->v = NULL;
    s->n = 0;
}

/* Append `str` (adopted; NULL is an allocation failure). */
static bool sv_push(StrVec* s, char* str) {
    if (!str) return false;
    char** v = realloc(s->v, (s->n + 2) * sizeof *v);
    if (!v) { free(str); return false; }
    s->v = v;
    v[s->n++] = str;
    v[s->n] = NULL;
    return true;
}

/* a <> sep <> b, malloc'd. */
static char* join3(const char* a, size_t alen, char sep, const char* b) {
    size_t bl = strlen(b);
    char* s = malloc(alen + bl + 2);
    if (!s) return NULL;
    memcpy(s, a, alen);
    s[alen] = sep;
    memcpy(s + alen + 1, b, bl + 1);
    return s;
}

typedef struct {
    StrVec argv;
    StrVec env;             /* used when own_env */
    bool   own_env;
    StrVec paths;           /* the files to try, in order */
    char*  dir;             /* NULL: the current directory */
    char*  input;           /* bytes for the standard input */
    size_t input_len;
} Spec;

static void spec_free(Spec* s) {
    sv_free(&s->argv);
    sv_free(&s->env);
    sv_free(&s->paths);
    free(s->dir);
    free(s->input);
}

/* The program's name: a String or File["s"]; NULL otherwise. */
static const char* program_name(const Expr* e) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_File && e->data.function.arg_count == 1)
        e = e->data.function.args[0];
    return e->type == EXPR_STRING ? e->data.string : NULL;
}

/* ProcessEnvironment's value as "name=value" strings.  An association or a list
 * of rules between strings; a repeated name keeps its last value. */
static bool build_env(const Expr* val, StrVec* env, bool* oom) {
    bool list = val->type == EXPR_FUNCTION && val->data.function.head->type == EXPR_SYMBOL &&
                val->data.function.head->data.symbol.name == SYM_List;
    if (!list && !is_association(val)) return false;
    size_t n = val->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        const Expr* r = val->data.function.args[i];
        if (!is_rule2(r)) return false;
        const Expr* k = r->data.function.args[0];
        const Expr* v = r->data.function.args[1];
        if (k->type != EXPR_STRING || v->type != EXPR_STRING ||
            k->data.string[0] == '\0' || strchr(k->data.string, '='))
            return false;
    }
    Expr* a = assoc_from_rules(val->data.function.args, n);
    if (!a) { *oom = true; return false; }
    for (size_t i = 0; i < a->data.function.arg_count && !*oom; i++) {
        Expr** kv = a->data.function.args[i]->data.function.args;
        const char* k = kv[0]->data.string;
        if (!sv_push(env, join3(k, strlen(k), '=', kv[1]->data.string))) *oom = true;
    }
    expr_free(a);
    return !*oom;
}

/* The files `prog` may name: itself when it has a separator, else one per
 * directory of the PATH the child will see. */
static bool build_paths(Spec* s, const char* prog) {
    if (prog[0] == '\0') return true;
    if (strchr(prog, '/')) return sv_push(&s->paths, strdup(prog));
    const char* path = NULL;
    if (s->own_env) {
        for (size_t i = 0; i < s->env.n; i++)
            if (strncmp(s->env.v[i], "PATH=", 5) == 0) path = s->env.v[i] + 5;
    } else {
        path = getenv("PATH");
    }
    while (path) {
        const char* end = strchr(path, ':');
        size_t len = end ? (size_t)(end - path) : strlen(path);
        /* An empty entry is the current directory. */
        if (!sv_push(&s->paths, len ? join3(path, len, '/', prog) : join3(".", 1, '/', prog)))
            return false;
        path = end ? end + 1 : NULL;
    }
    return true;
}

/* The OutputForm text of `e` as bytes: a String holds U+0000 as C0 80
 * (strings/utf8.h), which goes out as the 0 byte it stands for. */
static char* input_bytes(Expr* e, size_t* len) {
    char* s = expr_to_string_outputform(e);
    size_t w = 0;
    for (size_t r = 0; s && s[r]; r++) {
        if ((unsigned char)s[r] == 0xC0 && (unsigned char)s[r + 1] == 0x80) { s[w++] = '\0'; r++; }
        else s[w++] = s[r];
    }
    *len = w;
    return s;
}

/* Child-side failure, sent through the status pipe. */
typedef struct { int stage; int err; } ChildError;
enum { STAGE_DIR = 1, STAGE_EXEC, STAGE_SETUP };

typedef struct { char* buf; size_t len, cap; } Bytes;

/* Room for `more` further bytes and a terminator. */
static bool bytes_reserve(Bytes* b, size_t more) {
    if (b->cap - b->len > more) return true;
    size_t cap = b->cap ? b->cap : 4096;
    while (cap - b->len <= more) cap *= 2;
    if (!mth_alloc_ok((int64_t)cap, 1, NULL)) return false;
    char* n = realloc(b->buf, cap);
    if (!n) return false;
    b->buf = n;
    b->cap = cap;
    return true;
}

static void close_fd(int* fd) {
    if (*fd >= 0) close(*fd);
    *fd = -1;
}

/* A close-on-exec pipe whose ends are both above 2, so the child's dup2 onto
 * 0..2 can never hit one of them (Mathilda may run with a closed stdin). */
static bool make_pipe(int p[2]) {
    int raw[2];
    p[0] = p[1] = -1;
    if (pipe(raw) != 0) return false;
    p[0] = fcntl(raw[0], F_DUPFD_CLOEXEC, 3);
    p[1] = fcntl(raw[1], F_DUPFD_CLOEXEC, 3);
    close(raw[0]);
    close(raw[1]);
    return p[0] >= 0 && p[1] >= 0;
}

/* After fork, in the child: async-signal-safe calls only.  Never returns. */
static void child_exec(const Spec* s, int in, int out, int err, int status) {
    ChildError e = { STAGE_SETUP, 0 };
    if (dup2(in, 0) < 0 || dup2(out, 1) < 0 || dup2(err, 2) < 0) goto fail;
    if (s->dir && chdir(s->dir) != 0) { e.stage = STAGE_DIR; goto fail; }
    /* Handlers fall back to the default across exec; an ignored signal would
     * stay ignored. */
    signal(SIGPIPE, SIG_DFL);
    e.stage = STAGE_EXEC;
    errno = ENOENT;
    int keep = ENOENT;
    for (size_t i = 0; i < s->paths.n; i++) {
        execve(s->paths.v[i], s->argv.v, s->own_env ? s->env.v : environ);
        /* As execvp: a missing or unusable candidate does not end the search. */
        if (errno == EACCES) keep = EACCES;
        else if (errno != ENOENT && errno != ENOTDIR) { keep = errno; break; }
    }
    errno = keep;
fail:
    e.err = errno;
    while (write(status, &e, sizeof e) < 0 && errno == EINTR) { }
    _exit(127);
}

typedef enum { DONE_OK, DONE_ABORTED, DONE_NOMEM } Done;

/* Feed `in` and drain out / err until both reach end of file.  Closes the
 * descriptors it finishes with. */
static Done pump(const Spec* s, int* in, int* out, int* err, Bytes* obuf, Bytes* ebuf) {
    size_t sent = 0;
    if (s->input_len == 0) close_fd(in);
    else fcntl(*in, F_SETFL, fcntl(*in, F_GETFL) | O_NONBLOCK);
    while (*out >= 0 || *err >= 0) {
        if (wait_aborted()) return DONE_ABORTED;
        /* poll() skips a negative descriptor. */
        struct pollfd p[3] = { { *in, POLLOUT, 0 }, { *out, POLLIN, 0 }, { *err, POLLIN, 0 } };
        if (poll(p, 3, POLL_MS) <= 0) continue;
        if (*in >= 0 && p[0].revents) {
            ssize_t w = write(*in, s->input + sent, s->input_len - sent);
            if (w > 0) sent += (size_t)w;
            /* A child that does not read its input is not an error (EPIPE). */
            if (sent == s->input_len || (w < 0 && errno != EAGAIN && errno != EINTR)) close_fd(in);
        }
        int*   fds[2]  = { out, err };
        Bytes* bufs[2] = { obuf, ebuf };
        for (int k = 0; k < 2; k++) {
            if (*fds[k] < 0 || !p[k + 1].revents) continue;
            if (!bytes_reserve(bufs[k], 65536)) return DONE_NOMEM;
            ssize_t r = read(*fds[k], bufs[k]->buf + bufs[k]->len, 65536);
            if (r > 0) bufs[k]->len += (size_t)r;
            else if (r == 0 || errno != EINTR) close_fd(fds[k]);
        }
    }
    return DONE_OK;
}

/* Wait for the child, which may outlive its output streams. */
static Done reap(pid_t pid, int* status) {
    double nap = 0.0002;
    for (;;) {
        pid_t r = waitpid(pid, status, WNOHANG);
        if (r == pid) return DONE_OK;
        if (r < 0 && errno != EINTR) { *status = 0; return DONE_OK; }  /* SIGCHLD ignored */
        if (wait_aborted()) return DONE_ABORTED;
        mth_sleep_seconds(nap);
        if (nap < POLL_MS / 1000.0) nap *= 2;
    }
}

static void kill_child(pid_t pid) {
    kill(pid, SIGKILL);
    while (waitpid(pid, NULL, 0) < 0 && errno == EINTR) { }
}

/* The captured bytes as a String (the buffer is consumed). */
static Expr* bytes_string(Bytes* b) {
    if (!b->buf) return expr_new_string("");
    b->buf[b->len] = '\0';
    char* s = files_hold_nuls(b->buf, &b->len);
    b->buf = NULL;
    return expr_new_string_adopt(s);
}

static Expr* process_result(Prop prop, int code, Bytes* obuf, Bytes* ebuf) {
    if (prop == PROP_EXITCODE) return expr_new_integer(code);
    if (prop == PROP_STDOUT) return bytes_string(obuf);
    if (prop == PROP_STDERR) return bytes_string(ebuf);
    const char* names[3] = { "ExitCode", "StandardOutput", "StandardError" };
    Expr* vals[3] = { expr_new_integer(code), bytes_string(obuf), bytes_string(ebuf) };
    Expr* rules[3];
    for (int i = 0; i < 3; i++)
        rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                                     (Expr*[]){ expr_new_string(names[i]), vals[i] }, 2);
    Expr* a = assoc_from_rules(rules, 3);
    for (int i = 0; i < 3; i++) expr_free(rules[i]);
    return a;
}

/* Report why the child never became the program. */
static void start_failure(const Spec* s, const char* prog, bool as_list, ChildError e) {
    if (e.stage == STAGE_DIR)
        mth_message("RunProcess", "nodir", "Directory %s does not exist.", s->dir);
    else if (e.stage == STAGE_EXEC && (e.err == ENOENT || e.err == EACCES || e.err == ENOTDIR)) {
        if (!as_list && strpbrk(prog, " \t\n"))
            mth_message("RunProcess", "pnfds",
                        "Program %s not found. Put command-line arguments in a list.", prog);
        else
            mth_message("RunProcess", "pnfd",
                        "Program %s not found. Check Environment[\"PATH\"].", prog);
    } else
        mth_message("RunProcess", "start", "Program %s could not be started: %s.", prog,
                    strerror(e.err));
}

/* Start the process, wait for it, and build the value; NULL, with the reason in
 * *why, when it could not be started. */
static Expr* spec_run(const Spec* s, Prop prop, ChildError* why) {
    int in[2], out[2], err[2], st[2];
    bool ok = make_pipe(in);
    ok = make_pipe(out) && ok;
    ok = make_pipe(err) && ok;
    ok = make_pipe(st) && ok;
    pid_t pid = ok ? fork() : -1;
    if (pid == 0) child_exec(s, in[0], out[1], err[1], st[1]);
    ChildError ce = { STAGE_SETUP, errno };

    close_fd(&in[0]); close_fd(&out[1]); close_fd(&err[1]); close_fd(&st[1]);
    Expr* result = NULL;
    if (pid > 0) {
        /* End of file: execve succeeded and closed the pipe. */
        ssize_t r;
        do r = read(st[0], &ce, sizeof ce); while (r < 0 && errno == EINTR);
        if (r == 0) {
            /* A child that stops reading must cost an EPIPE, not our life. */
            struct sigaction ign, old;
            memset(&ign, 0, sizeof ign);
            ign.sa_handler = SIG_IGN;
            sigemptyset(&ign.sa_mask);
            sigaction(SIGPIPE, &ign, &old);
            Bytes obuf = { NULL, 0, 0 }, ebuf = { NULL, 0, 0 };
            int status = 0;
            Done d = pump(s, &in[1], &out[0], &err[0], &obuf, &ebuf);
            close_fd(&in[1]);
            if (d == DONE_OK) d = reap(pid, &status);
            if (d != DONE_OK) kill_child(pid);
            sigaction(SIGPIPE, &old, NULL);
            if (d == DONE_OK)
                /* A signal's death reads as the shell reports it: 128 + number. */
                result = process_result(prop, WIFSIGNALED(status) ? 128 + WTERMSIG(status)
                                                                  : WEXITSTATUS(status),
                                        &obuf, &ebuf);
            else
                result = d == DONE_NOMEM ? mth_nomem_abort() : expr_new_symbol(SYM_DollarAborted);
            free(obuf.buf);
            free(ebuf.buf);
        } else {
            while (waitpid(pid, NULL, 0) < 0 && errno == EINTR) { }
        }
    }
    close_fd(&in[1]); close_fd(&out[0]); close_fd(&err[0]); close_fd(&st[0]);
    *why = ce;
    return result;
}

ProcessOutcome process_run(const char* const* argv, int* code) {
    Spec s;
    ChildError why;
    ProcessOutcome how = PROCESS_NOT_STARTED;
    memset(&s, 0, sizeof s);
    bool ok = build_paths(&s, argv[0]);
    for (size_t i = 0; ok && argv[i]; i++) ok = sv_push(&s.argv, strdup(argv[i]));
    if (ok) {
        tc_async_defer_push();
        Expr* r = spec_run(&s, PROP_EXITCODE, &why);
        tc_async_defer_pop();
        if (r && r->type == EXPR_INTEGER) {
            *code = (int)r->data.integer;
            how = PROCESS_EXITED;
        } else if (r) how = PROCESS_ABORTED;
        expr_free(r);
    }
    spec_free(&s);
    return how;
}

/*
 * RunProcess[cmd], RunProcess[cmd, prop], RunProcess[cmd, prop, input], with the
 * options ProcessDirectory and ProcessEnvironment.
 */
Expr* builtin_runprocess(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    Expr** args = res->data.function.args;
    size_t npos = res->data.function.arg_count;
    while (npos > 1 && is_rule2(args[npos - 1])) npos--;      /* trailing options */
    if (npos < 1 || npos > 3) return NULL;

    /* The command: "prog" or {"prog", arg, ...}. */
    bool as_list = args[0]->type == EXPR_FUNCTION &&
                   args[0]->data.function.head->type == EXPR_SYMBOL &&
                   args[0]->data.function.head->data.symbol.name == SYM_List;
    const char* prog = as_list
        ? (args[0]->data.function.arg_count ? program_name(args[0]->data.function.args[0]) : NULL)
        : program_name(args[0]);
    if (!prog) {
        if (!as_list) return NULL;
        char* t = expr_to_string_outputform(args[0]);
        mth_message("RunProcess", "invsys1", "%s is not a valid command specification.",
                    t ? t : "The list");
        free(t);
        return failed();
    }

    Prop prop = npos >= 2 ? read_prop(args[1]) : PROP_ALL;
    if (prop == PROP_BAD)
        mth_message("RunProcess", "optvp",
                    "Invalid option value at position 2 in RunProcess. Allowed values are "
                    "\"ExitCode\", \"StandardOutput\", \"StandardError\", and All.");
    if (prop == PROP_BAD || prop == PROP_NONE) return NULL;

    Spec s;
    memset(&s, 0, sizeof s);
    Expr* result = NULL;
    bool oom = false;

    const Expr* dir = read_option(res, npos, SYM_ProcessDirectory);
    if (!is_inherited(dir)) {
        s.dir = file_arg_path(dir);
        if (!s.dir) {
            char* t = expr_to_string_outputform((Expr*)dir);
            mth_message("RunProcess", "nodir", "Directory %s does not exist.", t ? t : "");
            free(t);
            result = failed();
        }
    }
    const Expr* env = read_option(res, npos, SYM_ProcessEnvironment);
    if (!result && !is_inherited(env)) {
        s.own_env = true;
        s.env.v = calloc(1, sizeof *s.env.v);      /* an empty environment is a vector too */
        if (!s.env.v) oom = true;
        else if (!build_env(env, &s.env, &oom) && !oom) {
            char* t = expr_to_string_outputform((Expr*)env);
            mth_message("RunProcess", "invldenv", "Invalid process environment specification %s.",
                        t ? t : "");
            free(t);
            result = failed();
        }
    }
    if (!result && !oom) {
        oom = !sv_push(&s.argv, strdup(prog));
        for (size_t i = 1; as_list && !oom && i < args[0]->data.function.arg_count; i++)
            oom = !sv_push(&s.argv, expr_to_string_outputform(args[0]->data.function.args[i]));
        if (!oom) oom = !build_paths(&s, prog);
        if (!oom && npos == 3) oom = !(s.input = input_bytes(args[2], &s.input_len));
    }
    if (!result && oom) result = mth_nomem_abort();
    if (!result) {
        tc_async_defer_push();
        ChildError why;
        result = spec_run(&s, prop, &why);
        tc_async_defer_pop();
        if (!result) {
            start_failure(&s, prog, as_list, why);
            result = failed();
        }
    }
    spec_free(&s);
    return result;
}

#endif /* POSIX */

void process_init(void) {
    symtab_add_builtin("Run", builtin_run);
    symtab_get_def("Run")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin("RunProcess", builtin_runprocess);
    symtab_get_def("RunProcess")->attributes |= ATTR_PROTECTED;
    Expr* opts[2];
    const char* names[2] = { SYM_ProcessDirectory, SYM_ProcessEnvironment };
    for (int i = 0; i < 2; i++)
        opts[i] = expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_new_symbol(names[i]), expr_new_symbol(SYM_Inherited) }, 2);
    symtab_set_options("RunProcess", expr_new_function(expr_new_symbol(SYM_List), opts, 2));
}
