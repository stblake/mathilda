/* mx_builtins.c -- the MX format at user level: the Import, Export and Get
 * hooks, BinarySerialize and BinaryDeserialize. DumpSave is in mx_defs.c, the
 * codec in mx_write.c / mx_read.c; docs/design/mx_format.md has the whole.
 */

#include "mx_format.h"
#include "sciio_internal.h"

#include <stdlib.h>
#include <string.h>

#include "arity.h"
#include "attr.h"
#include "checked_alloc.h"
#include "eval.h"
#include "io/atomicfile.h"
#include "message.h"
#include "ndarray.h"
#include "pack.h"
#include "sym_names.h"
#include "symtab.h"

static bool has_head(const Expr* e, const char* name)
{
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == name;
}

static bool is_rule(const Expr* e)
{
    return (has_head(e, SYM_Rule) || has_head(e, SYM_RuleDelayed)) && e->data.function.arg_count == 2;
}

static bool same_nocase(const char* a, const char* b)
{
    for (; *a && *b; a++, b++) {
        int x = *a, y = *b;
        if (x >= 'A' && x <= 'Z') x += 'a' - 'A';
        if (y >= 'A' && y <= 'Z') y += 'a' - 'A';
        if (x != y) return false;
    }
    return *a == *b;
}

static const char* file_arg(const Expr* a)
{
    if (a->type == EXPR_STRING) return a->data.string;
    if (has_head(a, SYM_File) && a->data.function.arg_count == 1 &&
        a->data.function.args[0]->type == EXPR_STRING)
        return a->data.function.args[0]->data.string;
    return NULL;
}

static bool has_mx_ext(const char* path)
{
    size_t n = strlen(path);
    return n > 3 && same_nocase(path + n - 3, ".mx");
}

/* ---- diagnostics ---------------------------------------------------------- */

/* One message for a failed read of `what` (a file name, or NULL for a
 * ByteArray), and the value to return. */
static Expr* read_failed(const char* head, const char* file, const MxError* err)
{
    const char* kind = file ? "File " : "The data";
    if (!file) file = "";
    switch (err->st) {
    case MX_E_FORMAT:
        mth_message(head, "mxfmt", "%s%s is not in the MX format of this system.", kind, file);
        break;
    case MX_E_VERSION:
        mth_message(head, "mxver", "%s%s was written by a newer version, in a form this one cannot read.",
                    kind, file);
        break;
    case MX_E_CODEC:
        mth_message(head, "mxcodec", "%s%s is compressed with %s, which this build does not include.",
                    kind, file, err->what ? err->what : "a method");
        break;
    case MX_E_TYPE:
        mth_message(head, "mxtype", "%s%s contains %s, which this build does not support.",
                    kind, file, err->what ? err->what : "a value");
        break;
    case MX_E_IO:
        mth_message(head, "mxio", "%s%s could not be read.", kind, file);
        break;
    case MX_E_NOMEM: return mth_nomem_abort();
    case MX_E_STOP:  break;          /* the evaluator reports the interrupt */
    case MX_OK:
    case MX_E_CORRUPT:
        mth_message(head, "mxcor", "%s%s is damaged: %s.", kind, file,
                    err->what ? err->what : "it cannot be read");
        break;
    }
    return sio_failed();
}

/* ---- options -------------------------------------------------------------- */

static bool codec_opt(const Expr* rule, const char* head, int* codec, int* level)
{
    const Expr* k = rule->data.function.args[0];
    const char* name = k->type == EXPR_STRING ? k->data.string
                     : k->type == EXPR_SYMBOL ? k->data.symbol.name : "";
    Expr* v = evaluate(rule->data.function.args[1]);      /* DumpSave holds its options */
    const char* s = v->type == EXPR_STRING ? v->data.string
                  : v->type == EXPR_SYMBOL ? v->data.symbol.name : "";
    bool ok = true;
    if (strcmp(name, "CompressionMethod") == 0) {
        if (same_nocase(s, "None") || same_nocase(s, "Automatic")) *codec = MX_CODEC_NONE;
        else if (same_nocase(s, "ZLIB") || same_nocase(s, "GZIP")) *codec = MX_CODEC_ZLIB;
        else if (same_nocase(s, "ZSTD")) *codec = MX_CODEC_ZSTD;
        else {
            mth_message(head, "optx", "CompressionMethod should be None, \"ZLIB\" or \"ZSTD\".");
            ok = false;
        }
    } else if (strcmp(name, "CompressionLevel") == 0) {
        if (v->type == EXPR_INTEGER && v->data.integer >= 0 && v->data.integer <= 22) *level = (int)v->data.integer;
        else if (strcmp(s, "Automatic") != 0) {
            mth_message(head, "optx", "CompressionLevel should be Automatic or an integer from 0 to 22.");
            ok = false;
        }
    } else {
        mth_message(head, "optx", "Unknown option %s in call.", name);
        ok = false;
    }
    expr_free(v);
    return ok;
}

bool mx_codec_opts(const Expr* call, size_t first, const char* head, int* codec, int* level)
{
    size_t i, j;
    *codec = MX_CODEC_NONE;
    *level = -1;
    for (i = first; i < call->data.function.arg_count; i++) {
        const Expr* a = call->data.function.args[i];
        if (is_rule(a)) {
            if (!codec_opt(a, head, codec, level)) return false;
        } else if (has_head(a, SYM_List)) {
            for (j = 0; j < a->data.function.arg_count; j++)
                if (!is_rule(a->data.function.args[j]) ||
                    !codec_opt(a->data.function.args[j], head, codec, level)) return false;
        } else {
            return false;
        }
    }
    return true;
}

/* ---- files ---------------------------------------------------------------- */

bool mx_write_file(const Expr* e, int kind, int codec, int level, const char* path, const char* head)
{
    AtomicFile af;
    MxSink out;
    MxError err = { MX_E_IO, NULL };
    bool ok = false, opened;
    switch (atomic_file_begin(&af, path)) {
    case ATOMIC_OK: break;
    case ATOMIC_NOMEM:
        expr_free(mth_nomem_abort());
        return false;
    case ATOMIC_DENIED:
        mth_message(head, "noopen", "Cannot open %s.", path);
        return false;
    }
    sio_lib_enter();
    out.mem = NULL;
    out.f = fopen(af.tmp, "wb");
    opened = out.f != NULL;
    if (opened) {
        ok = mx_encode(e, kind, codec, level, &out, &err);
        if (fclose(out.f) != 0 && ok) { ok = false; err.st = MX_E_IO; }
    }
    if (!atomic_file_end(&af, ok) && ok) { ok = false; err.st = MX_E_IO; }
    sio_lib_leave();
    if (ok) return true;
    if (!opened) mth_message(head, "noopen", "Cannot open %s.", path);
    else if (err.st == MX_E_CODEC)
        mth_message(head, "mxcodec", "This build does not include %s compression.", err.what);
    else if (err.st == MX_E_TYPE)
        mth_message(head, "mxtype", "The expression contains %s, which cannot be written.", err.what);
    else if (err.st == MX_E_NOMEM) expr_free(mth_nomem_abort());
    else if (err.st != MX_E_STOP) mth_message(head, "mxio", "Cannot write %s.", path);
    return false;
}

/* The contents of `in`; NULL with *failure set to the value to return. */
static Expr* decode(MxSource* in, const char* head, const char* file, int* kind, Expr** failure)
{
    MxError err;
    Expr* e;
    sio_lib_enter();
    e = mx_decode(in, kind, &err);
    if (e && sio_should_stop()) {
        expr_free(e);
        e = NULL;
        err.st = MX_E_STOP;
    }
    if (in->f) fclose(in->f);
    sio_lib_leave();
    if (!e) *failure = read_failed(head, file, &err);
    return e;
}

static Expr* read_file(const char* path, const char* shown, const char* head, int* kind, Expr** failure)
{
    MxSource in;
    int64_t n = sio_file_size(path);
    memset(&in, 0, sizeof in);
    in.f = n < 0 ? NULL : fopen(path, "rb");
    if (!in.f) {
        mth_message(head, "noopen", "Cannot open %s.", shown);
        *failure = sio_failed();
        return NULL;
    }
    in.size = (uint64_t)n;
    return decode(&in, head, shown, kind, failure);
}

Expr* mx_get(const char* path, const char* shown)
{
    int kind;
    Expr* failure = NULL;
    Expr* e = read_file(path, shown, "Get", &kind, &failure);
    bool ok;
    if (!e) return failure;
    if (kind == MX_KIND_EXPR) return e;
    ok = mx_defs_install(e, "Get");
    expr_free(e);
    if (ok) return expr_new_symbol(SYM_Null);
    mth_message("Get", "mxcor", "File %s is damaged: a definition is malformed.", shown);
    return sio_failed();
}

/* ---- Import and Export ---------------------------------------------------- */

static const char* const elements[] = { "Expression", "HeldExpression" };

Expr* mx_import(const Expr* call)
{
    size_t argc = call->data.function.arg_count, npos = argc;
    const char* path;
    const char* elem = "Expression";
    bool named = false, held;
    int kind;
    Expr* failure = NULL;
    Expr* e;
    if (argc < 1 || !(path = file_arg(call->data.function.args[0]))) return NULL;
    while (npos > 1 && is_rule(call->data.function.args[npos - 1])) npos--;
    if (npos > 2) return NULL;
    if (npos == 2) {
        const Expr* spec = call->data.function.args[1];
        Expr* const* a = &call->data.function.args[1];
        size_t n = 1, k = 0;
        if (has_head(spec, SYM_List)) { a = spec->data.function.args; n = spec->data.function.arg_count; }
        if (n < 1 || n > 2 || a[0]->type != EXPR_STRING) return NULL;
        if (same_nocase(a[0]->data.string, "MX")) { named = true; k = 1; }
        if (k < n) {
            if (n - k > 1 || a[k]->type != EXPR_STRING) return NULL;
            elem = a[k]->data.string;
        }
    }
    if (!named && !has_mx_ext(path)) return NULL;
    held = strcmp(elem, "HeldExpression") == 0;
    if (strcmp(elem, "Elements") == 0) {
        Expr* els[2];
        els[0] = sio_str(elements[0]);
        els[1] = sio_str(elements[1]);
        return sio_list(els, 2);
    }
    if (!held && strcmp(elem, "Expression") != 0) {
        if (!named) return NULL;            /* "Text" and the like: other importers */
        mth_message("Import", "noelem", "The Import element \"%s\" is not present when importing as MX.", elem);
        return sio_failed();
    }
    if (npos < argc) {
        mth_message("Import", "optx", "Import of the MX format takes no options.");
        return sio_failed();
    }
    if (!sio_check_readable(path)) return sio_failed();
    e = read_file(path, path, "Import", &kind, &failure);
    if (!e) return failure;
    if (kind == MX_KIND_DEFS) {
        expr_free(e);
        mth_message("Import", "mxdefs", "File %s holds definitions, not an expression; load it with Get.", path);
        return sio_failed();
    }
    return held ? expr_new_function(expr_new_symbol(SYM_HoldComplete), &e, 1) : e;
}

Expr* mx_export(const Expr* call)
{
    size_t argc = call->data.function.arg_count, npos = argc;
    const char* path;
    int codec, level;
    if (argc < 2 || !(path = file_arg(call->data.function.args[0]))) return NULL;
    while (npos > 2 && is_rule(call->data.function.args[npos - 1])) npos--;
    if (npos > 3) return NULL;
    if (npos == 3) {
        const Expr* f = call->data.function.args[2];
        if (f->type != EXPR_STRING || !same_nocase(f->data.string, "MX")) return NULL;
    } else if (!has_mx_ext(path)) {
        return NULL;
    }
    if (!mx_codec_opts(call, npos, "Export", &codec, &level)) return sio_failed();
    if (!mx_write_file(call->data.function.args[1], MX_KIND_EXPR, codec, level, path, "Export"))
        return sio_failed();
    return expr_copy(call->data.function.args[0]);
}

/* ---- BinarySerialize and BinaryDeserialize -------------------------------- */

static Expr* builtin_binary_serialize(Expr* res)
{
    int codec, level;
    MxBuf b;
    MxSink out;
    MxError err;
    Expr** items;
    Expr* list;
    size_t i;
    bool ok;
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    if (!mx_codec_opts(res, 1, "BinarySerialize", &codec, &level)) return NULL;
    memset(&b, 0, sizeof b);
    out.f = NULL;
    out.mem = &b;
    sio_lib_enter();
    ok = mx_encode(res->data.function.args[0], MX_KIND_EXPR, codec, level, &out, &err);
    sio_lib_leave();
    if (!ok) {
        mx_buf_free(&b);
        if (err.st == MX_E_NOMEM) return mth_nomem_abort();
        if (err.st == MX_E_CODEC)
            mth_message("BinarySerialize", "mxcodec", "This build does not include %s compression.", err.what);
        else if (err.st == MX_E_TYPE)
            mth_message("BinarySerialize", "mxtype", "The expression contains %s, which cannot be written.", err.what);
        return sio_failed();
    }
    items = mth_alloc_ok((int64_t)b.n, (int64_t)sizeof(Expr*), NULL) ? malloc(b.n * sizeof(Expr*)) : NULL;
    if (!items) { mx_buf_free(&b); return mth_nomem_abort(); }
    for (i = 0; i < b.n; i++) items[i] = expr_new_integer(b.p[i]);
    list = expr_new_function(expr_new_symbol(SYM_List), items, b.n);
    free(items);
    mx_buf_free(&b);
    return expr_new_function(expr_new_symbol(SYM_ByteArray), &list, 1);
}

/* The bytes of ByteArray[{b1, ...}] in a malloc'd buffer, or NULL. */
static uint8_t* byte_array(const Expr* e, size_t* n)
{
    Expr* l;
    uint8_t* b;
    size_t i;
    if (!has_head(e, SYM_ByteArray) || e->data.function.arg_count != 1) return NULL;
    l = e->data.function.args[0];
    l = l->type == EXPR_NDARRAY ? pack_unpack(l) : expr_ref(l);
    if (!has_head(l, SYM_List)) { expr_free(l); return NULL; }
    *n = l->data.function.arg_count;
    b = (uint8_t*)malloc(*n ? *n : 1);
    for (i = 0; b && i < *n; i++) {
        const Expr* v = l->data.function.args[i];
        if (v->type != EXPR_INTEGER || v->data.integer < 0 || v->data.integer > 255) { free(b); b = NULL; break; }
        b[i] = (uint8_t)v->data.integer;
    }
    expr_free(l);
    return b;
}

static Expr* builtin_binary_deserialize(Expr* res)
{
    MxSource in;
    size_t n = 0;
    uint8_t* b;
    Expr* e;
    Expr* failure = NULL;
    int kind;
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 || res->data.function.arg_count > 2)
        return NULL;
    b = byte_array(res->data.function.args[0], &n);
    if (!b) {
        mth_message("BinaryDeserialize", "bytearr", "A ByteArray is expected at position 1.");
        return NULL;
    }
    memset(&in, 0, sizeof in);
    in.p = b;
    in.size = n;
    e = decode(&in, "BinaryDeserialize", NULL, &kind, &failure);
    free(b);
    if (!e) return failure;
    if (kind == MX_KIND_DEFS) {
        expr_free(e);
        mth_message("BinaryDeserialize", "mxdefs", "The data holds definitions, not an expression.");
        return sio_failed();
    }
    if (res->data.function.arg_count == 2)
        return expr_new_function(expr_copy(res->data.function.args[1]), &e, 1);
    return e;
}

/* ---- registration --------------------------------------------------------- */

static Expr* codec_default_options(void)
{
    Expr* r[2];
    r[0] = sio_rule(expr_new_symbol(SYM_CompressionMethod), expr_new_symbol(SYM_None));
    r[1] = sio_rule(expr_new_symbol(SYM_CompressionLevel), expr_new_symbol(SYM_Automatic));
    return sio_list(r, 2);
}

void mx_init(void)
{
    symtab_add_builtin("BinarySerialize", builtin_binary_serialize);
    symtab_get_def("BinarySerialize")->attributes |= ATTR_PROTECTED;
    symtab_set_options("BinarySerialize", codec_default_options());
    symtab_set_arity_opts("BinarySerialize", 1, 1, 1);
    symtab_set_docstring("BinarySerialize",
        "BinarySerialize[expr]\n"
        "\tgives a ByteArray that holds expr exactly, in the binary MX format that\n"
        "\tExport[\"file.mx\", expr] writes. BinaryDeserialize gives expr back.\n"
        "\tOptions: CompressionMethod -> None | \"ZLIB\" | \"ZSTD\", CompressionLevel.");

    symtab_add_builtin("BinaryDeserialize", builtin_binary_deserialize);
    symtab_get_def("BinaryDeserialize")->attributes |= ATTR_PROTECTED;
    symtab_set_arity("BinaryDeserialize", 1, 2);
    symtab_set_docstring("BinaryDeserialize",
        "BinaryDeserialize[bytes]\n"
        "\tgives the expression stored in a ByteArray made by BinarySerialize.\n"
        "BinaryDeserialize[bytes, h]\n"
        "\twraps h around the expression before it is evaluated.");

    mx_defs_init();
    symtab_set_options("DumpSave", codec_default_options());
}
