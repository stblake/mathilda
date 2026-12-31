/*
 * test_settings.c -- InitializationValue and the settings file (src/settings.c).
 *
 * MATHILDA_USERBASE points into a scratch directory, so the real
 * $UserBaseDirectory is never touched. That a start reads the file is checked by
 * tools/check_base_directories.py, which runs the program itself.
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1          /* mkdtemp under _POSIX_C_SOURCE */
#endif

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "settings.h"
#include "symtab.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef _WIN32
#include <sys/stat.h>
#include <unistd.h>

static char g_base[256];
static char g_file[300];

static void write_file(const char* text) {
    FILE* f = fopen(g_file, "wb");
    ASSERT(f != NULL);
    fputs(text, f);
    fclose(f);
}

static bool file_is(const char* text) {
    char buf[4096];
    FILE* f = fopen(g_file, "rb");
    if (!f) return false;
    size_t n = fread(buf, 1, sizeof buf - 1, f);
    buf[n] = '\0';
    fclose(f);
    return strcmp(buf, text) == 0;
}

static bool file_has(const char* text) {
    char buf[4096];
    FILE* f = fopen(g_file, "rb");
    if (!f) return false;
    size_t n = fread(buf, 1, sizeof buf - 1, f);
    buf[n] = '\0';
    fclose(f);
    return strstr(buf, text) != NULL;
}

static void test_save_read_remove(void) {
    assert_eval_eq("Attributes[InitializationValue]", "{HoldFirst, Protected}", 0);
    assert_eval_eq("InitializationValue[$AllowInternet] === Missing[\"Nonexistent\", \"$AllowInternet\"]",
                   "True", 0);
    ASSERT(access(g_file, F_OK) != 0);       /* asking creates nothing */
    /* Saving creates the folder, and leaves this session's value alone. */
    assert_eval_eq("InitializationValue[$AllowInternet] = False", "False", 0);
    assert_eval_eq("{InitializationValue[$AllowInternet], InitializationValue[\"$AllowInternet\"], "
                   "InitializationValue[\"System`$AllowInternet\"], $AllowInternet}",
                   "{False, False, False, True}", 0);
    ASSERT(file_has("$AllowInternet = False;\n"));
    /* A plain assignment is never saved. */
    assert_eval_eq("$AutoCompilation = False; InitializationValue[$AutoCompilation][[1]] === \"Nonexistent\"",
                   "True", 0);
    assert_eval_eq("$AutoCompilation = True", "True", 0);
    /* Several settings, the value evaluated, a List of targets. */
    assert_eval_eq("InitializationValue[$RecursionLimit] = 2000 + 48", "2048", 0);
    assert_eval_eq("{InitializationValue[$MaxExtraPrecision], InitializationValue[$AutoCompilation]} = "
                   "{Infinity, True}", "{Infinity, True}", 0);
    assert_eval_eq("InitializationValue /@ {\"$AllowInternet\", \"$RecursionLimit\", \"$MaxExtraPrecision\", "
                   "\"$AutoCompilation\"}", "{False, 2048, Infinity, True}", 0);
    /* Removing one keeps the others. */
    assert_eval_eq("InitializationValue[$AllowInternet] =.", "Null", 0);
    assert_eval_eq("{Head[InitializationValue[$AllowInternet]], InitializationValue[$RecursionLimit]}",
                   "{Missing, 2048}", 0);
    assert_eval_eq("Check[InitializationValue[$AllowInternet] =., \"msg\", InitializationValue::nosaved]",
                   "\"msg\"", 0);
    assert_eval_eq("Quiet[InitializationValue[$AllowInternet] =.]", "$Failed", 0);
}

static void test_refusals(void) {
    remove(g_file);
    assert_eval_eq("Check[InitializationValue[$AllowInternet] = 5, \"msg\", InitializationValue::badval]",
                   "\"msg\"", 0);
    assert_eval_eq("Check[InitializationValue[$RecursionLimit] = 19, \"msg\", InitializationValue::badval]",
                   "\"msg\"", 0);
    assert_eval_eq("Check[InitializationValue[$MaxExtraPrecision] = -1, \"msg\", InitializationValue::badval]",
                   "\"msg\"", 0);
    assert_eval_eq("Check[InitializationValue[x] = 5, \"msg\", InitializationValue::nosave]", "\"msg\"", 0);
    assert_eval_eq("Check[InitializationValue[5], \"msg\", InitializationValue::nosave]", "\"msg\"", 0);
    assert_eval_eq("Quiet[InitializationValue[x]]", "$Failed", 0);
    assert_eval_eq("Quiet[InitializationValue[$AllowInternet] := False]", "$Failed", 0);
    ASSERT(access(g_file, F_OK) != 0);       /* none of these wrote anything */
}

static void test_foreign_file(void) {
    /* Anything but settings: the good entries are read, nothing is evaluated,
     * and the file is not rewritten. */
    const char* text = "$RecursionLimit = 3000;\nhacked = 1;\n$AllowInternet = (hacked = 2; False);\n";
    write_file(text);
    assert_eval_eq("Quiet[InitializationValue[$RecursionLimit]]", "3000", 0);
    assert_eval_eq("Check[InitializationValue[$AllowInternet] = False, \"msg\", InitializationValue::badfile]",
                   "\"msg\"", 0);
    assert_eval_eq("Quiet[InitializationValue[$RecursionLimit] =.]", "$Failed", 0);
    ASSERT(file_is(text));
    /* The $AllowInternet entry is not valid, so loading fails closed. */
    settings_load();
    assert_eval_eq("{hacked, $AllowInternet, $RecursionLimit}", "{hacked, False, 3000}", 0);
    assert_eval_eq("$RecursionLimit = 1024; $AllowInternet = True", "True", 0);
    /* A syntax error skips only its own line: what comes after it is still read. */
    write_file("$RecursionLimit = 3000;\nf[1, ;\n$AllowInternet = False;\n");
    assert_eval_eq("Quiet[{InitializationValue[$RecursionLimit], InitializationValue[$AllowInternet]}]",
                   "{3000, False}", 0);
    settings_load();
    assert_eval_eq("{$AllowInternet, $RecursionLimit}", "{False, 3000}", 0);
    assert_eval_eq("$RecursionLimit = 1024; $AllowInternet = True", "True", 0);
    /* An unterminated comment before the entry does not hide it either. */
    write_file("(* note\n$AllowInternet = False;\n");
    settings_load();
    assert_eval_eq("$AllowInternet", "False", 0);
    assert_eval_eq("$AllowInternet = True", "True", 0);
    /* A damaged file that names $AllowInternet with no valid value fails closed. */
    write_file("$AllowInternet = Flase;\n$RecursionLimit = 3000;\n");
    settings_load();
    assert_eval_eq("{$AllowInternet, $RecursionLimit}", "{False, 3000}", 0);
    assert_eval_eq("$RecursionLimit = 1024; $AllowInternet = True", "True", 0);
    /* A damaged file that does not name it leaves it alone. */
    write_file("junk[;\n$RecursionLimit = 3000;\n");
    settings_load();
    assert_eval_eq("{$AllowInternet, $RecursionLimit}", "{True, 3000}", 0);
    assert_eval_eq("$RecursionLimit = 1024", "1024", 0);
}

static void test_load(void) {
    write_file("(* by hand *) $AllowInternet = False\n$AutoArrayPacking = False;\n$MaxExtraPrecision = 100;\n");
    setenv("MATHILDA_NO_PACK", "1", 1);      /* decides for its run */
    settings_load();
    unsetenv("MATHILDA_NO_PACK");
    assert_eval_eq("{$AllowInternet, $AutoArrayPacking, $MaxExtraPrecision}", "{False, True, 100}", 0);
    settings_load();
    assert_eval_eq("$AutoArrayPacking", "False", 0);
    assert_eval_eq("$AllowInternet = True; $AutoArrayPacking = True; $MaxExtraPrecision = 50.", "50.0", 0);
}

static void test_link_and_failure(void) {
    /* A settings.m that is a link stays one. */
    char target[300];
    struct stat st;
    snprintf(target, sizeof target, "%s/real.m", g_base);
    remove(g_file);
    FILE* f = fopen(target, "wb");
    ASSERT(f != NULL);
    fclose(f);
    ASSERT(symlink(target, g_file) == 0);
    assert_eval_eq("InitializationValue[$AllowInternet] = False", "False", 0);
    ASSERT(lstat(g_file, &st) == 0 && S_ISLNK(st.st_mode));
    ASSERT(file_has("$AllowInternet = False;"));
    remove(g_file);
    remove(target);
    /* A base directory that cannot be made. */
    char bad[300];
    snprintf(bad, sizeof bad, "%s/afile", g_base);
    f = fopen(bad, "wb");
    ASSERT(f != NULL);
    fclose(f);
    setenv("MATHILDA_USERBASE", bad, 1);
    assert_eval_eq("Check[InitializationValue[$AllowInternet] = False, \"msg\", InitializationValue::nowrite]",
                   "\"msg\"", 0);
    setenv("MATHILDA_USERBASE", g_base, 1);
    remove(bad);
}

int main(void) {
    const char* t = getenv("TMPDIR");
    snprintf(g_base, sizeof g_base, "%s/mth_settings_XXXXXX", t && *t ? t : "/tmp");
    if (!mkdtemp(g_base)) { perror("mkdtemp"); return 1; }
    snprintf(g_file, sizeof g_file, "%s/Kernel/settings.m", g_base);
    setenv("MATHILDA_USERBASE", g_base, 1);
    unsetenv("MATHILDA_NO_PACK");
    unsetenv("MATHILDA_NO_AUTOCOMPILE");

    symtab_init();
    core_init();
    TEST(test_save_read_remove);
    TEST(test_refusals);
    TEST(test_foreign_file);
    TEST(test_load);
    TEST(test_link_and_failure);

    static const char* const made[] = { "Kernel/settings.m", "Kernel/init.m", "Kernel", "Applications", "Autoload" };
    char p[300];
    for (size_t i = 0; i < sizeof made / sizeof made[0]; i++) {
        snprintf(p, sizeof p, "%s/%s", g_base, made[i]);
        remove(p);
    }
    ASSERT(rmdir(g_base) == 0);              /* no temporary file left behind */
    printf("All settings tests passed!\n");
    return 0;
}
#else
int main(void) { printf("settings tests: skipped on Windows\n"); return 0; }
#endif
