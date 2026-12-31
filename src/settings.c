/* Mathilda — saved settings (see settings.h).
 *
 * settings.m holds one `$name = value;` per line. It is written whole, to a
 * temporary file that then replaces it, so a reader never sees half a file and
 * a failed write leaves the old one. A file with anything else in it is not
 * rewritten, since that would lose what someone put there by hand.
 */

#if !defined(_WIN32) && !defined(_XOPEN_SOURCE)
#define _XOPEN_SOURCE 700   /* realpath, getpid */
#endif

#include "settings.h"

#include "attr.h"
#include "dialog.h"
#include "eval.h"
#include "files.h"
#include "message.h"
#include "parse.h"
#include "print.h"
#include "sym_names.h"
#include "symtab.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <process.h>
#include <windows.h>
#define getpid _getpid
#else
#include <unistd.h>
#endif

typedef enum { VAL_BOOL, VAL_RECURSION, VAL_PRECISION } ValueKind;

typedef struct {
    const char* name;
    ValueKind kind;
    const char* env;   /* an environment variable that decides instead, for one run */
} Setting;

static const Setting SETTINGS[] = {
    { "$AllowInternet",     VAL_BOOL,      NULL },
    { "$AutoArrayPacking",  VAL_BOOL,      "MATHILDA_NO_PACK" },
    { "$AutoCompilation",   VAL_BOOL,      "MATHILDA_NO_AUTOCOMPILE" },
    { "$MaxExtraPrecision", VAL_PRECISION, NULL },
    { "$RecursionLimit",    VAL_RECURSION, NULL },
};
#define N_SETTINGS (sizeof SETTINGS / sizeof SETTINGS[0])

static int setting_index(const char* name) {
    for (size_t i = 0; i < N_SETTINGS; i++)
        if (strcmp(name, SETTINGS[i].name) == 0) return (int)i;
    return -1;
}

static const char* const KIND_TEXT[] = {
    "True or False", "an integer that is at least 20", "a non-negative integer or Infinity"
};

static bool value_ok(ValueKind kind, const Expr* v) {
    const char* s = v->type == EXPR_SYMBOL ? v->data.symbol.name : NULL;
    switch (kind) {
    case VAL_BOOL:      return s == SYM_True || s == SYM_False;
    case VAL_RECURSION: return v->type == EXPR_INTEGER && v->data.integer >= MIN_RECURSION_LIMIT;
    case VAL_PRECISION: return s == SYM_Infinity ||
                               (v->type == EXPR_INTEGER && v->data.integer >= 0);
    }
    return false;
}

/* ---- the file ------------------------------------------------------------ */

typedef struct { Expr* v[N_SETTINGS]; } Saved;   /* NULL: not saved */

static void saved_free(Saved* s) {
    for (size_t i = 0; i < N_SETTINGS; i++) {
        if (s->v[i]) expr_free(s->v[i]);
        s->v[i] = NULL;
    }
}

/* <$UserBaseDirectory>/Kernel/settings.m, or NULL without a home directory. */
static char* settings_path(void) {
    char* base = mathilda_user_base_directory();
    char* path = base ? mathilda_settings_file(base) : NULL;
    free(base);
    return path;
}

static char* read_all(FILE* f) {
    size_t cap = 4096, len = 0, n;
    char* buf = malloc(cap);
    while (buf && (n = fread(buf + len, 1, cap - len - 1, f)) > 0) {
        len += n;
        if (cap - len < 2) {
            char* nb = realloc(buf, cap *= 2);
            if (!nb) { free(buf); return NULL; }
            buf = nb;
        }
    }
    if (buf) buf[len] = '\0';
    return buf;
}

/* `$name = value`, with or without the final semicolon, taken apart without
 * evaluating it. Moves the value into `s`; false if e is anything else. */
static bool take_entry(Expr* e, Saved* s) {
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_CompoundExpression) {
        const Expr* last = e->data.function.args[1];
        if (last->type != EXPR_SYMBOL || last->data.symbol.name != SYM_Null) return false;
        e = e->data.function.args[0];
    }
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 2 ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Set ||
        e->data.function.args[0]->type != EXPR_SYMBOL)
        return false;
    int i = setting_index(e->data.function.args[0]->data.symbol.name);
    if (i < 0 || !value_ok(SETTINGS[i].kind, e->data.function.args[1])) return false;
    if (s->v[i]) expr_free(s->v[i]);
    s->v[i] = expr_copy(e->data.function.args[1]);
    return true;
}

/* Read the file into `s` (empty when there is no file). False, reported, when
 * it holds something that is not a setting; the entries that are, are in `s`.
 *
 * Statements are read one at a time, and a syntax error skips only to the next
 * line: one damaged statement must not drop the settings after it (a lost
 * `$AllowInternet = False;` would quietly turn the network back on).
 * `*internet_lost` (may be NULL) is set when the file is damaged, names
 * $AllowInternet, and no valid value of it could be read: the caller then
 * fails closed. */
static bool read_settings(const char* path, Saved* s, bool* internet_lost) {
    memset(s, 0, sizeof *s);
    if (internet_lost) *internet_lost = false;
    FILE* f = fopen(path, "rb");
    if (!f) return true;
    char* text = read_all(f);
    bool ok = text && !ferror(f);
    fclose(f);
    const char* p = text;
    int bad_line = 0;
    int was_quiet = parse_set_quiet(1);      /* reported below, through the funnel */
    while (ok && *(p = mth_skip_blanks_and_comments(p))) {
        const char* start = p;
        Expr* e = parse_next_expression(&p);
        if (!e || !take_entry(e, s)) {
            if (!bad_line) {
                bad_line = 1;
                for (const char* q = text; q < start; q++) bad_line += *q == '\n';
            }
        }
        if (e) {
            expr_free(e);
        } else {                   /* a syntax error: go on at the next line */
            const char* nl = strchr(start, '\n');
            p = nl ? nl + 1 : start + strlen(start);
        }
    }
    parse_set_quiet(was_quiet);
    if (ok && bad_line && internet_lost)
        *internet_lost = !s->v[setting_index("$AllowInternet")] &&
                         strstr(text, "$AllowInternet") != NULL;
    free(text);
    if (!ok)
        mth_message("InitializationValue", "noread", "Cannot read the settings file %s.", path);
    else if (bad_line)
        mth_message("InitializationValue", "badfile",
                    "Line %d of the settings file %s is not a setting with a valid value.",
                    bad_line, path);
    return ok && !bad_line;
}

static bool replace_file(const char* from, const char* to) {
#ifdef _WIN32
    return MoveFileExA(from, to, MOVEFILE_REPLACE_EXISTING) != 0;
#else
    return rename(from, to) == 0;
#endif
}

static bool write_settings(const char* path, const Saved* s) {
    /* A settings.m that is a link (a dotfiles folder) stays one. */
    char* real = NULL;
#ifndef _WIN32
    real = realpath(path, NULL);
#endif
    const char* to = real ? real : path;
    size_t n = strlen(to) + 32;
    char* tmp = malloc(n);
    bool ok = false;
    FILE* f = NULL;
    if (tmp) {
        snprintf(tmp, n, "%s.%ld.tmp", to, (long)getpid());
        f = fopen(tmp, "wb");
    }
    if (f) {
        fputs("(* Settings saved with InitializationValue[$name] = value. They are read at\n"
              "   every start, before init.m. This file is rewritten: put your own code in\n"
              "   init.m. *)\n", f);
        for (size_t i = 0; i < N_SETTINGS; i++) {
            if (!s->v[i]) continue;
            char* v = expr_to_string(s->v[i]);
            fprintf(f, "%s = %s;\n", SETTINGS[i].name, v ? v : "");
            free(v);
        }
        ok = !ferror(f);
        ok = fclose(f) == 0 && ok;
        ok = ok && replace_file(tmp, to);
        if (!ok) remove(tmp);
    }
    free(tmp);
    free(real);
    if (!ok)
        mth_message("InitializationValue", "nowrite", "Cannot write the settings file %s.", path);
    return ok;
}

/* ---- InitializationValue ------------------------------------------------- */

/* The setting named by InitializationValue[sym] or ["name"]; -1, reported, when
 * there is none. */
static int target_setting(const Expr* call) {
    if (call->data.function.arg_count != 1) {
        mth_message("InitializationValue", "argx",
                    "InitializationValue called with %zu arguments; 1 argument is expected.",
                    call->data.function.arg_count);
        return -1;
    }
    Expr* a = call->data.function.args[0];
    const char* name = a->type == EXPR_SYMBOL ? a->data.symbol.name
                     : a->type == EXPR_STRING ? a->data.string : NULL;
    if (name && strncmp(name, "System`", 7) == 0) name += 7;
    int i = name ? setting_index(name) : -1;
    if (i < 0) {
        char* s = expr_to_string(a);
        mth_message("InitializationValue", "nosave",
                    "%s is not a setting that can be saved. The settings are $AllowInternet, "
                    "$AutoArrayPacking, $AutoCompilation, $MaxExtraPrecision and $RecursionLimit.",
                    s ? s : "");
        free(s);
    }
    return i;
}

static char* path_or_message(void) {
    char* path = settings_path();
    if (!path)
        mth_message("InitializationValue", "nodir",
                    "There is no $UserBaseDirectory to keep settings in.");
    return path;
}

/* Replace the saved value of setting i by v (NULL: remove it). */
static bool store(int i, const Expr* v) {
    char* path = path_or_message();
    if (!path) return false;
    Saved s;
    bool ok = read_settings(path, &s, NULL);
    if (ok) {
        if (s.v[i]) expr_free(s.v[i]);
        s.v[i] = v ? expr_copy((Expr*)v) : NULL;
        char* base = mathilda_user_base_directory();
        (void)mathilda_create_base_tree(base);   /* write_settings reports a failure */
        free(base);
        ok = write_settings(path, &s);
    }
    saved_free(&s);
    free(path);
    return ok;
}

bool settings_assign(const Expr* lhs, const Expr* rhs) {
    int i = target_setting(lhs);
    if (i < 0) return false;
    if (!value_ok(SETTINGS[i].kind, rhs)) {
        char* s = expr_to_string((Expr*)rhs);
        mth_message("InitializationValue", "badval",
                    "Cannot save %s for %s; the value must be %s.",
                    s ? s : "", SETTINGS[i].name, KIND_TEXT[SETTINGS[i].kind]);
        free(s);
        return false;
    }
    return store(i, rhs);
}

/* The saved value of setting i as a new expression, NULL when there is none. */
static Expr* saved_value(int i) {
    char* path = settings_path();
    if (!path) return NULL;
    Saved s;
    (void)read_settings(path, &s, NULL);
    Expr* v = s.v[i];
    s.v[i] = NULL;
    saved_free(&s);
    free(path);
    return v;
}

Expr* settings_unset(const Expr* lhs) {
    int i = target_setting(lhs);
    if (i < 0) return expr_new_symbol(SYM_DollarFailed);
    Expr* old = saved_value(i);
    if (!old) {
        mth_message("InitializationValue", "nosaved", "There is no saved value of %s.",
                    SETTINGS[i].name);
        return expr_new_symbol(SYM_DollarFailed);
    }
    expr_free(old);
    return expr_new_symbol(store(i, NULL) ? SYM_Null : SYM_DollarFailed);
}

static Expr* builtin_initializationvalue(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;   /* reported by arity.c */
    int i = target_setting(res);
    if (i < 0) return expr_new_symbol(SYM_DollarFailed);
    Expr* v = saved_value(i);
    if (v) return v;
    return expr_new_function(expr_new_symbol(SYM_Missing),
        (Expr*[]){ expr_new_string("Nonexistent"), expr_new_string(SETTINGS[i].name) }, 2);
}

void settings_load(void) {
    char* path = settings_path();
    if (!path) return;
    Saved s;
    bool internet_lost = false;
    (void)read_settings(path, &s, &internet_lost);
    if (internet_lost) {
        /* A damaged file that names $AllowInternet may have been meant to turn
         * it off: fail closed rather than open. */
        s.v[setting_index("$AllowInternet")] = expr_new_symbol(SYM_False);
        mth_message("InitializationValue", "nointernet",
                    "The settings file %s names $AllowInternet, but no valid value of it could "
                    "be read; $AllowInternet is False for this session.", path);
    }
    for (size_t i = 0; i < N_SETTINGS; i++) {
        if (!s.v[i] || (SETTINGS[i].env && getenv(SETTINGS[i].env))) continue;
        /* An ordinary assignment, so the variable's C-side copy follows. */
        Expr* set = expr_new_function(expr_new_symbol(SYM_Set),
            (Expr*[]){ expr_new_symbol(SETTINGS[i].name), expr_copy(s.v[i]) }, 2);
        Expr* r = evaluate(set);
        expr_free(r);
        expr_free(set);
    }
    saved_free(&s);
    free(path);
}

void settings_init(void) {
    symtab_add_builtin("InitializationValue", builtin_initializationvalue);
    symtab_get_def("InitializationValue")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
}
