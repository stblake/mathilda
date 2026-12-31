/* urlfetch.c -- see urlfetch.h. */

/* mkdtemp, rmdir: POSIX.1-2008, hidden by glibc under -std=c99. */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1          /* mkdtemp under _POSIX_C_SOURCE */
#endif

#include "urlfetch.h"

#include "eval.h"
#include "files.h"
#include "message.h"
#include "process.h"
#include "sym_names.h"
#include "symtab.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <direct.h>
#include <process.h>
#else
#include <unistd.h>
#endif

/* ------------------------------------------------------- temporary files */

/* The files not released yet, newest first. */
typedef struct TempFile { char* path; struct TempFile* next; } TempFile;
static TempFile* g_temp = NULL;

static void temp_delete(char* path)
{
    char* slash;
    remove(path);
    slash = strrchr(path, '/');
    if (!slash) return;
    *slash = '\0';
#ifdef _WIN32
    _rmdir(path);
#else
    rmdir(path);
#endif
}

static void temp_delete_all(void)
{
    while (g_temp) {
        TempFile* t = g_temp;
        g_temp = t->next;
        temp_delete(t->path);
        free(t->path);
        free(t);
    }
}

char* temp_file_new(const char* name)
{
    static bool registered = false;
    char* base = files_tempdir_from_env();
    TempFile* t = malloc(sizeof *t);
    size_t cap = (base ? strlen(base) : 0) + strlen(name) + 64;
    char* path = malloc(cap);
    bool ok = false;

    if (base && t && path) {
#ifdef _WIN32
        static unsigned seq = 0;
        int tries;
        for (tries = 0; tries < 100 && !ok; tries++) {
            snprintf(path, cap, "%s/mathilda-%d-%u", base, (int)_getpid(), ++seq);
            ok = _mkdir(path) == 0;
        }
#else
        snprintf(path, cap, "%s/mathilda-XXXXXX", base);
        ok = mkdtemp(path) != NULL;
#endif
    }
    free(base);
    if (!ok) { free(t); free(path); return NULL; }
    strcat(path, "/");
    strcat(path, name);
    if (!registered) registered = atexit(temp_delete_all) == 0;
    t->path = path;
    t->next = g_temp;
    g_temp = t;
    return path;
}

void temp_file_release(char* path)
{
    TempFile** at = &g_temp;
    if (!path) return;
    while (*at && (*at)->path != path) at = &(*at)->next;
    if (*at) {
        TempFile* t = *at;
        *at = t->next;
        free(t);
    }
    temp_delete(path);
    free(path);
}

/* ------------------------------------------------------------------ URLs */

bool url_has_scheme(const char* s)
{
    static const char* const schemes[] = { "http://", "https://", "ftp://", "ftps://" };
    size_t k, i;
    for (k = 0; s && k < sizeof schemes / sizeof schemes[0]; k++) {
        for (i = 0; schemes[k][i]; i++) {
            char c = s[i];
            if (c >= 'A' && c <= 'Z') c = (char)(c + ('a' - 'A'));
            if (c != schemes[k][i]) break;
        }
        if (!schemes[k][i] && s[i]) return true;
    }
    return false;
}

bool url_is_url(const char* s)
{
    return url_has_scheme(s) && !strpbrk(s, " \t\r\n\f\v");
}

/* The URL with every character a URL may not hold percent-encoded; "%" itself
 * is kept, so an encoded URL is unchanged. No quote, backslash or white space
 * is left in it. Non-ASCII bytes of the host are kept (curl's IDN support). */
static char* url_encode(const char* url)
{
    static const char hex[] = "0123456789ABCDEF";
    const char* host = strstr(url, "://") + 3;
    const char* rest = host + strcspn(host, "/?#");
    char* out = malloc(3 * strlen(url) + 1);
    size_t w = 0;
    const char* p;
    if (!out) return NULL;
    for (p = url; *p; p++) {
        unsigned char c = (unsigned char)*p;
        if (c <= 0x20 || c == 0x7F || strchr("\"<>\\^`{|}", c) || (c >= 0x80 && p >= rest)) {
            out[w++] = '%';
            out[w++] = hex[c >> 4];
            out[w++] = hex[c & 15];
        } else out[w++] = (char)c;
    }
    out[w] = '\0';
    return out;
}

/* A safe file name for the last component of the URL's path: its last 80
 * characters, with anything but letters, digits, "." , "-" and "_" replaced. */
static void url_file_name(const char* url, char out[84])
{
    const char* p = strstr(url, "://") + 3;
    const char* end;
    const char* b;
    size_t w = 0;
    p += strcspn(p, "/?#");                       /* the host names no file */
    end = p + strcspn(p, "?#");
    for (b = end; b > p && b[-1] != '/'; b--) { }
    if (end - b > 80) b = end - 80;
    if (b == end || *b == '.' || *b == '-') out[w++] = '_';
    for (; b < end; b++)
        out[w++] = (*b >= '0' && *b <= '9') || (*b >= 'A' && *b <= 'Z') ||
                   (*b >= 'a' && *b <= 'z') || *b == '.' || *b == '-' ? *b : '_';
    out[w] = '\0';
}

/* The first line of a small text file, "" when there is none. */
static void first_line(const char* path, char* buf, size_t cap)
{
    FILE* f = fopen(path, "rb");
    buf[0] = '\0';
    if (!f) return;
    if (!fgets(buf, (int)cap, f)) buf[0] = '\0';
    fclose(f);
    buf[strcspn(buf, "\r\n")] = '\0';
}

/* The symbol's value is read at each use, not mirrored in a C flag, so that
 * Block[{$AllowInternet = False}, ...] and Clear count too. */
bool url_internet_allowed(void)
{
    Expr* sym = expr_new_symbol("$AllowInternet");
    Expr* v = evaluate(sym);
    bool on = v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    expr_free(sym);
    expr_free(v);
    return on;
}

void urlfetch_init(void)
{
    Expr* sym = expr_new_symbol("$AllowInternet");
    Expr* val = expr_new_symbol(SYM_True);
    symtab_add_own_value("$AllowInternet", sym, val);
    expr_free(sym);
    expr_free(val);
}

char* url_fetch(const char* url, Expr** value)
{
    char name[84], why[256] = "";
    char* enc;
    char* path;
    char* log;
    int code = 0;
    ProcessOutcome how;

    *value = NULL;
    if (!url_internet_allowed()) {
        mth_message("Import", "nfurl", "Unable to retrieve data from %s: $AllowInternet is not True.", url);
        *value = expr_new_symbol(SYM_DollarFailed);
        return NULL;
    }
    enc = url_encode(url);
    url_file_name(url, name);
    path = temp_file_new(name);
    log = temp_file_new("curl.log");
    if (!enc || !path || !log) {
        mth_message("Import", "nfurl", "Unable to retrieve data from %s: %s.", url,
                    "no temporary file could be created");
        how = PROCESS_NOT_STARTED;
    } else {
        const char* const argv[] = {
            "curl",
            "--disable",              /* first: no ~/.curlrc, which could redirect the output */
            "--silent", "--show-error", "--stderr", log,
            "--fail",                 /* an HTTP error is a failure, not a page to import */
            "--location", "--max-redirs", "20",
            "--proto", "=http,https,ftp,ftps", "--proto-redir", "=http,https,ftp,ftps",
            "--connect-timeout", "30",
            "--globoff",              /* [ ] { } in the URL are literal */
            "--output", path, "--url", enc, NULL };
        how = process_run(argv, &code);
        if (how == PROCESS_NOT_STARTED)
            mth_message("Import", "nocurl",
                        "The program curl, which retrieves URLs, was not found or could not be started.");
        else if (how == PROCESS_EXITED && code != 0) {
            const char* w;
            first_line(log, why, sizeof why);
            w = strncmp(why, "curl: ", 6) == 0 ? why + 6 : why;
            mth_message("Import", "nfurl", "Unable to retrieve data from %s%s%s.", url,
                        *w ? ": " : "", w);
        } else if (how == PROCESS_EXITED) {
            /* An empty document may leave no file behind. */
            FILE* f = fopen(path, "ab");
            if (f) fclose(f);
        }
    }
    free(enc);
    temp_file_release(log);
    if (how == PROCESS_EXITED && code == 0) return path;
    temp_file_release(path);
    *value = expr_new_symbol(how == PROCESS_ABORTED ? SYM_DollarAborted : SYM_DollarFailed);
    return NULL;
}
