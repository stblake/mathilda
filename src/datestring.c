/* datestring.c -- DateString: a date formatted as a string.
 *
 *   DateString[]                   now, as "Mon 14 Dec 2026 00:58:50"
 *   DateString[date]               date ({y, m, d, h, mi, s}, an absolute
 *                                  time, or a date string) in that format
 *   DateString[elems]              now, formatted by elems
 *   DateString[date, elems]        date formatted by elems
 *
 * elems is one element name ("ISODate", "Time", "DayName", ...) or a list of
 * element names and literal strings.  The date is first normalised by
 * DateList, so every input form DateList accepts is accepted here and
 * out-of-range fields roll over identically (local time, no time zones). */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const char* DS_MONTHS[12] = { "January", "February", "March", "April", "May", "June",
    "July", "August", "September", "October", "November", "December" };
static const char* DS_DAYS[7] = { "Monday", "Tuesday", "Wednesday", "Thursday", "Friday",
    "Saturday", "Sunday" };

typedef struct { int64_t y; int mo, d, h, mi; double s; } DsDate;

/* Day of week, 0 = Monday, by the proleptic Gregorian day count (Sakamoto). */
static int ds_weekday(int64_t y, int m, int d) {
    static const int t[12] = { 0, 3, 2, 5, 0, 3, 5, 1, 4, 6, 2, 4 };
    if (m < 3) y -= 1;
    int64_t w = (y + y / 4 - y / 100 + y / 400 + t[m - 1] + d) % 7;   /* 0 = Sunday */
    if (w < 0) w += 7;
    return (int)((w + 6) % 7);
}

/* The known element names. */
static const char* DS_ELEMS[] = {
    "DateTime", "DateTimeShort", "Date", "DateShort", "Time", "ISODate", "ISODateTime",
    "Year", "YearShort", "Month", "MonthShort", "MonthName", "MonthNameShort",
    "MonthNameInitial", "Day", "DayShort", "DayName", "DayNameShort", "DayNameInitial",
    "Hour", "Hour12", "Hour24", "HourShort", "Hour12Short", "AMPM", "AMPMLowerCase",
    "Minute", "MinuteShort", "Second", "SecondShort", "Millisecond", "Quarter", NULL };

static bool ds_is_element(const char* s) {
    for (int i = 0; DS_ELEMS[i]; i++) if (strcmp(DS_ELEMS[i], s) == 0) return true;
    return false;
}

static void ds_append(char** buf, size_t* n, size_t* cap, const char* s) {
    size_t len = strlen(s);
    if (*n + len + 1 > *cap) { *cap = (*n + len + 1) * 2; *buf = realloc(*buf, *cap); }
    memcpy(*buf + *n, s, len + 1);
    *n += len;
}

/* Append element `el` of date `t` (an unknown name is copied literally). */
static void ds_element(const DsDate* t, const char* el, char** buf, size_t* n, size_t* cap) {
    char b[96];
    int wd = ds_weekday(t->y, t->mo, t->d);
    int sec = (int)floor(t->s);
    int h12 = t->h % 12 == 0 ? 12 : t->h % 12;
    if (!strcmp(el, "DateTime")) {
        snprintf(b, sizeof b, "%.3s %02d %.3s %lld %02d:%02d:%02d", DS_DAYS[wd], t->d,
                 DS_MONTHS[t->mo - 1], (long long)t->y, t->h, t->mi, sec);
    } else if (!strcmp(el, "DateTimeShort")) {
        snprintf(b, sizeof b, "%.3s %d %.3s %lld %02d:%02d:%02d", DS_DAYS[wd], t->d,
                 DS_MONTHS[t->mo - 1], (long long)t->y, t->h, t->mi, sec);
    } else if (!strcmp(el, "Date")) {
        snprintf(b, sizeof b, "%s %d %s %lld", DS_DAYS[wd], t->d, DS_MONTHS[t->mo - 1], (long long)t->y);
    } else if (!strcmp(el, "DateShort")) {
        snprintf(b, sizeof b, "%.3s %d %.3s %lld", DS_DAYS[wd], t->d, DS_MONTHS[t->mo - 1], (long long)t->y);
    } else if (!strcmp(el, "Time")) {
        snprintf(b, sizeof b, "%02d:%02d:%02d", t->h, t->mi, sec);
    } else if (!strcmp(el, "ISODate")) {
        snprintf(b, sizeof b, "%04lld-%02d-%02d", (long long)t->y, t->mo, t->d);
    } else if (!strcmp(el, "ISODateTime")) {
        snprintf(b, sizeof b, "%04lld-%02d-%02dT%02d:%02d:%02d", (long long)t->y, t->mo, t->d,
                 t->h, t->mi, sec);
    } else if (!strcmp(el, "Year")) {
        snprintf(b, sizeof b, "%lld", (long long)t->y);
    } else if (!strcmp(el, "YearShort")) {
        snprintf(b, sizeof b, "%02lld", (long long)(((t->y % 100) + 100) % 100));
    } else if (!strcmp(el, "Month")) {
        snprintf(b, sizeof b, "%02d", t->mo);
    } else if (!strcmp(el, "MonthShort")) {
        snprintf(b, sizeof b, "%d", t->mo);
    } else if (!strcmp(el, "MonthName")) {
        snprintf(b, sizeof b, "%s", DS_MONTHS[t->mo - 1]);
    } else if (!strcmp(el, "MonthNameShort")) {
        snprintf(b, sizeof b, "%.3s", DS_MONTHS[t->mo - 1]);
    } else if (!strcmp(el, "MonthNameInitial")) {
        snprintf(b, sizeof b, "%.1s", DS_MONTHS[t->mo - 1]);
    } else if (!strcmp(el, "Day")) {
        snprintf(b, sizeof b, "%02d", t->d);
    } else if (!strcmp(el, "DayShort")) {
        snprintf(b, sizeof b, "%d", t->d);
    } else if (!strcmp(el, "DayName")) {
        snprintf(b, sizeof b, "%s", DS_DAYS[wd]);
    } else if (!strcmp(el, "DayNameShort")) {
        snprintf(b, sizeof b, "%.3s", DS_DAYS[wd]);
    } else if (!strcmp(el, "DayNameInitial")) {
        snprintf(b, sizeof b, "%.1s", DS_DAYS[wd]);
    } else if (!strcmp(el, "Hour") || !strcmp(el, "Hour24")) {
        snprintf(b, sizeof b, "%02d", t->h);
    } else if (!strcmp(el, "HourShort")) {
        snprintf(b, sizeof b, "%d", t->h);
    } else if (!strcmp(el, "Hour12")) {
        snprintf(b, sizeof b, "%02d", h12);
    } else if (!strcmp(el, "Hour12Short")) {
        snprintf(b, sizeof b, "%d", h12);
    } else if (!strcmp(el, "AMPM")) {
        snprintf(b, sizeof b, "%s", t->h < 12 ? "AM" : "PM");
    } else if (!strcmp(el, "AMPMLowerCase")) {
        snprintf(b, sizeof b, "%s", t->h < 12 ? "am" : "pm");
    } else if (!strcmp(el, "Minute")) {
        snprintf(b, sizeof b, "%02d", t->mi);
    } else if (!strcmp(el, "MinuteShort")) {
        snprintf(b, sizeof b, "%d", t->mi);
    } else if (!strcmp(el, "Second")) {
        snprintf(b, sizeof b, "%02d", sec);
    } else if (!strcmp(el, "SecondShort")) {
        snprintf(b, sizeof b, "%d", sec);
    } else if (!strcmp(el, "Millisecond")) {
        /* Scale first: 9.29 - 9 is just under 0.29, but 9.29 * 1000 is 9290. */
        int ms = (int)(floor(t->s * 1000.0 + 1e-6) - sec * 1000.0);
        snprintf(b, sizeof b, "%03d", ms < 0 ? 0 : ms > 999 ? 999 : ms);
    } else if (!strcmp(el, "Quarter")) {
        snprintf(b, sizeof b, "%d", (t->mo - 1) / 3 + 1);
    } else {
        ds_append(buf, n, cap, el);
        return;
    }
    ds_append(buf, n, cap, b);
}

/* Normalise any DateList input (or now, for spec == NULL) to a DsDate. */
static bool ds_date(Expr* spec, DsDate* t) {
    Expr* call = expr_new_function(expr_new_symbol("DateList"),
                                   spec ? (Expr*[]){ expr_copy(spec) } : NULL, spec ? 1 : 0);
    Expr* r = evaluate(call);
    expr_free(call);
    bool ok = r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
              r->data.function.head->data.symbol.name == SYM_List &&
              r->data.function.arg_count == 6;
    double v[6] = { 0 };
    for (int i = 0; ok && i < 6; i++) {
        Expr* a = r->data.function.args[i];
        if (a->type == EXPR_INTEGER) v[i] = (double)a->data.integer;
        else if (a->type == EXPR_REAL) v[i] = a->data.real;
        else ok = false;
    }
    expr_free(r);
    if (!ok || v[1] < 1 || v[1] > 12 || v[2] < 1 || v[2] > 31) return false;
    t->y = (int64_t)v[0]; t->mo = (int)v[1]; t->d = (int)v[2];
    t->h = (int)v[3]; t->mi = (int)v[4]; t->s = v[5];
    return true;
}

/* Is e a format specification: an element name or a List of strings? */
static bool ds_is_format(const Expr* e) {
    if (e->type == EXPR_STRING) return ds_is_element(e->data.string);
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_List || e->data.function.arg_count == 0)
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (e->data.function.args[i]->type != EXPR_STRING) return false;
    return true;
}

Expr* builtin_datestring(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc > 2) {
        mth_message("DateString", "argt", "DateString called with %zu arguments; 0, 1 or 2 arguments are expected.",
                    argc);
        return NULL;
    }
    Expr* spec = NULL;
    Expr* fmt = NULL;
    if (argc == 1) {
        if (ds_is_format(res->data.function.args[0])) fmt = res->data.function.args[0];
        else spec = res->data.function.args[0];
    } else if (argc == 2) {
        spec = res->data.function.args[0];
        fmt = res->data.function.args[1];
        if (!ds_is_format(fmt) && fmt->type != EXPR_STRING) return NULL;
    }
    DsDate t;
    if (!ds_date(spec, &t)) return NULL;
    char* buf = NULL; size_t n = 0, cap = 0;
    ds_append(&buf, &n, &cap, "");
    if (!fmt) ds_element(&t, "DateTime", &buf, &n, &cap);
    else if (fmt->type == EXPR_STRING) ds_element(&t, fmt->data.string, &buf, &n, &cap);
    else
        for (size_t i = 0; i < fmt->data.function.arg_count; i++)
            ds_element(&t, fmt->data.function.args[i]->data.string, &buf, &n, &cap);
    Expr* r = expr_new_string(buf);
    free(buf);
    return r;
}

void datestring_init(void) {
    symtab_add_builtin("DateString", builtin_datestring);
    symtab_get_def("DateString")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DateString",
        "DateString[]\n\tgives the current local date and time as a string, \"Mon 14 Dec 2026 00:58:50\".\n"
        "DateString[date]\n\tformats date ({y, m, d, h, mi, s}, an absolute time or a date string).\n"
        "DateString[elems] / DateString[date, elems]\n\tuse the element name or list of element names and\n"
        "\tliteral strings elems: \"DateTime\", \"Date\", \"Time\", \"ISODate\", \"ISODateTime\",\n"
        "\t\"Year\", \"Month\", \"MonthName\", \"Day\", \"DayName\", \"Hour\", \"Minute\", \"Second\", ...");
}
