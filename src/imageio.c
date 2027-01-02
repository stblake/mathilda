/* imageio.c -- Import and Export for raster image files.
 *
 * Until this landed, every image in the system had to be typed out as an array of numbers, which
 * makes the whole subsystem a demonstration rather than a tool: a filter is judged on photographs,
 * and a synthetic checkerboard cannot show what a bilateral filter does that a Gaussian does not.
 *
 * WHY A VENDORED DECODER. JPEG decoding is a baseline-Huffman-plus-IDCT project of its own and PNG
 * needs an inflate, so the choice is between vendoring or making libpng and libjpeg hard build
 * requirements. Two dependency-free public-domain headers cost less than either, and -- unlike a
 * system library -- they cannot be missing at a user's site, which for an `Import` is the whole
 * point. The headers are included HERE AND NOWHERE ELSE so that this is the only object file
 * carrying third-party code.
 *
 * WHAT A SAMPLE MEANS. A decoded 8-bit sample is scaled by 1/255 into the unit interval, because
 * that is what the rest of the subsystem means by a brightness (see `image_load`) and the type a
 * filter answers with is always "Real". So `Import` produces a "Real" image, not a "Byte" one:
 * an image whose stored range depended on the file's bit depth would make every downstream
 * kernel's scale depend on it too.
 */

#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "image.h"
#include "imageio.h"
#include "random.h"
#include "options.h"
#include "sym_names.h"
#include "files.h"      /* files_import_text, files_export_text */
#include "message.h"
#include "eval.h"       /* evaluate: ImageResize for ImageSize */
#include "checked_alloc.h"  /* user-sized RandomImage buffers */
#include "eval.h"           /* eval_and_free: RandomImage[dist, size] */
#include "graphics/graphics_export.h"
#include "io/texttable.h"
#include "io/urlfetch.h"
#include "print.h"
#include "readwrite.h"      /* readwrite_get: Import of a package */
#include "sciio/mx_format.h"
#include "sciio/sciio.h"    /* HDF5, netCDF, GRIB, Parquet, Matrix Market */
#include "pack.h"           /* Export is packed-aware: materialise for the text/image writers */
#include "ndarray.h"
#include "graphics/render.h"       /* graphics_raster_dims: aspect-aware export sizing */

/* The vendored decoders. Their diagnostics are suppressed rather than fixed: the files are
 * upstream text, byte-identical to the release, so they can be re-fetched without a merge -- see
 * src/external/stb/README.md. Suppression is scoped to this include and popped immediately. */
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wmissing-field-initializers"
#pragma GCC diagnostic ignored "-Wcast-qual"
/* With internal linkage (below) any stb entry point imageio.c never calls is an "unused static
 * function"; harmless for a vendored header we deliberately include whole. */
#pragma GCC diagnostic ignored "-Wunused-function"
/* Because we define STBI_FAILURE_USERMSG (below), stb's stbi__err(x,y) expands to stbi__err(y) and
 * discards x. One PNG error site builds an x it then never reads (invalid_chunk), which GCC flags
 * as set-but-not-used. Upstream, unfixable without editing the vendored header. */
#pragma GCC diagnostic ignored "-Wunused-but-set-variable"
#endif

/* STB_IMAGE_STATIC / STB_IMAGE_WRITE_STATIC give every stb function internal linkage, so its code
 * lives in imageio.o alone and exports no `stbi_*` symbols. raylib's libraylib.a bakes its OWN copy
 * of stb_image into rtextures.c.o with external linkage; without this scoping the two copies collide
 * at link time when USE_GRAPHICS is on -- "multiple definition of stbi_load ..." (issue #65). Making
 * ours file-local removes the clash at the root, with no need for the `-z muldefs` linker hack, which
 * would merely paper over an ODR violation by silently keeping whichever copy the linker saw first.
 * This is sound precisely because -- as the file header notes -- imageio.c is the ONLY translation
 * unit that both defines and calls these functions. */
#define STB_IMAGE_STATIC
#define STB_IMAGE_IMPLEMENTATION
#define STBI_FAILURE_USERMSG      /* readable reasons, e.g. "unknown image type" */
#include "external/stb/stb_image.h"

#define STB_IMAGE_WRITE_STATIC
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "external/stb/stb_image_write.h"

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

/* JPEG is lossy, so the quality is a documented constant rather than a silent one. 90 is the usual
 * "visually indistinguishable" setting; a caller who cares should Export to PNG. */
#define JPEG_QUALITY 90

/* ------------------------------------------------------------------ helpers */

/* Case-insensitive extension test. `path` may have no extension at all. */
static bool has_ext(const char* path, const char* ext)
{
    const char* dot = strrchr(path, '.');
    size_t i;
    if (!dot) return false;
    dot++;
    for (i = 0; ext[i] && dot[i]; i++) {
        int a = dot[i], b = ext[i];
        if (a >= 'A' && a <= 'Z') a += 'a' - 'A';
        if (b >= 'A' && b <= 'Z') b += 'a' - 'A';
        if (a != b) return false;
    }
    return ext[i] == '\0' && dot[i] == '\0';
}

/* The file-name component of `path` (everything after the last separator). */
static const char* path_base_name(const char* path)
{
    const char* slash = strrchr(path, '/');
#ifdef _WIN32
    const char* bs = strrchr(path, '\\');
    if (bs && (!slash || bs > slash)) slash = bs;
#endif
    return slash ? slash + 1 : path;
}

/* The file name has an extension: a '.' that is neither its first nor its last character, the
 * same notion FileExtension uses (".bashrc" has none). */
static bool path_has_extension(const char* path)
{
    const char* base = path_base_name(path);
    const char* dot = strrchr(base, '.');
    return dot && dot != base && dot[1] != '\0';
}

/* The formats stb can decode. Listed so that a file we cannot read is distinguishable from a file
 * we can read and failed to: the first leaves Import unevaluated (a future format handler may
 * claim it), the second is $Failed. */
static bool is_decodable(const char* path)
{
    static const char* exts[] = {"png", "jpg", "jpeg", "bmp", "gif", "tga", "psd",
                                 "hdr", "pic", "ppm", "pgm", "pnm", NULL};
    size_t i;
    for (i = 0; exts[i]; i++)
        if (has_ext(path, exts[i])) return true;
    return false;
}

static Expr* failed(void) { return expr_new_symbol(SYM_DollarFailed); }

/* Format names are case-insensitive ("png" is "PNG", "text" is "Text"): the
 * canonical spelling of a known name, else the name as given. */
static const char* canon_format(const char* fmt)
{
    static const char* known[] = {"Image", "PNG", "JPEG", "JPG", "BMP", "GIF", "TGA", "PNM",
                                  "PDF", "Text", "String", "Lines", "CSV", "TSV", "Package",
                                  "WL", "Table", "Words", "Plaintext", NULL};
    size_t k, i;
    if (!fmt) return fmt;
    for (k = 0; known[k]; k++) {
        for (i = 0; fmt[i] && known[k][i]; i++) {
            int a = fmt[i], b = known[k][i];
            if (a >= 'A' && a <= 'Z') a += 'a' - 'A';
            if (b >= 'A' && b <= 'Z') b += 'a' - 'A';
            if (a != b) break;
        }
        if (fmt[i] == '\0' && known[k][i] == '\0') return known[k];
    }
    return fmt;
}

#ifdef USE_GRAPHICS
/* Pixel dimensions for a rasterised Graphics export: honour ImageSize
 * (a number w -> {w, 3w/4}, or an explicit {w, h}), else a readable default.
 * Only needed for the PNG/JPEG (Raylib) path, hence the USE_GRAPHICS guard. */
static void graphics_raster_size(const Expr* g, int* w, int* h)
{
    *w = 720; *h = 540;                 /* default 4:3 */
    if (!g || g->type != EXPR_FUNCTION) return;
    for (size_t i = 1; i < g->data.function.arg_count; i++) {
        const Expr* a = g->data.function.args[i];
        if (!a || a->type != EXPR_FUNCTION || !a->data.function.head
            || a->data.function.head->type != EXPR_SYMBOL
            || a->data.function.head->data.symbol.name != SYM_Rule
            || a->data.function.arg_count != 2) continue;
        const Expr* lhs = a->data.function.args[0];
        const Expr* rhs = a->data.function.args[1];
        if (!lhs || lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_ImageSize)
            continue;
        if (rhs->type == EXPR_INTEGER) {
            *w = (int)rhs->data.integer; *h = (int)(rhs->data.integer * 3 / 4);
        } else if (rhs->type == EXPR_REAL) {
            *w = (int)rhs->data.real; *h = (int)(rhs->data.real * 0.75);
        } else if (rhs->type == EXPR_FUNCTION && rhs->data.function.head
                   && rhs->data.function.head->type == EXPR_SYMBOL
                   && rhs->data.function.head->data.symbol.name == SYM_List
                   && rhs->data.function.arg_count == 2) {
            const Expr* ew = rhs->data.function.args[0];
            const Expr* eh = rhs->data.function.args[1];
            if (ew->type == EXPR_INTEGER)   *w = (int)ew->data.integer;
            else if (ew->type == EXPR_REAL) *w = (int)ew->data.real;
            if (eh->type == EXPR_INTEGER)   *h = (int)eh->data.integer;
            else if (eh->type == EXPR_REAL) *h = (int)eh->data.real;
        }
    }
    if (*w < 16)   *w = 16;
    if (*h < 16)   *h = 16;
    if (*w > 8000) *w = 8000;
    if (*h > 8000) *h = 8000;
}
#endif /* USE_GRAPHICS */

/* A borrowed string argument, or NULL when the argument is not a string. */
static const char* str_arg(const Expr* e, size_t i)
{
    const Expr* a;
    if (e->type != EXPR_FUNCTION || i >= e->data.function.arg_count) return NULL;
    a = e->data.function.args[i];
    return (a && a->type == EXPR_STRING) ? a->data.string : NULL;
}

/* The file argument at position i: a string, or the s of File["s"]. */
static const char* path_arg(const Expr* e, size_t i)
{
    const Expr* a;
    if (e->type != EXPR_FUNCTION || i >= e->data.function.arg_count) return NULL;
    a = e->data.function.args[i];
    if (a && a->type == EXPR_STRING) return a->data.string;
    if (a && a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_File && a->data.function.arg_count == 1 &&
        a->data.function.args[0]->type == EXPR_STRING)
        return a->data.function.args[0]->data.string;
    return NULL;
}

/* Is a a Rule / RuleDelayed (an option)? */
static int is_rule_arg(const Expr* a)
{
    return a && a->type == EXPR_FUNCTION && a->data.function.arg_count == 2 &&
           a->data.function.head->type == EXPR_SYMBOL &&
           (a->data.function.head->data.symbol.name == SYM_Rule ||
            a->data.function.head->data.symbol.name == SYM_RuleDelayed);
}

/* ------------------------------------------------------------------- Import */

static bool is_list(const Expr* e)
{
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* Evaluate the file as Get does and give its last value. */
static Expr* import_package(const char* path)
{
    FILE* f = fopen(path, "rb");
    if (!f) {
        mth_message("Import", "nffil", "File %s not found during Import.", path);
        return failed();
    }
    fclose(f);
    return readwrite_get(path);
}

/* The text formats and "Package", for a format argument that is a name, {name},
 * {"Text", name}, or either list form followed by a position in the result
 * ({"Lines", 2}). NULL when it is none of these. */
static Expr* import_text_spec(const char* path, const Expr* spec)
{
    const Expr* pos = NULL;
    const char* fmt;
    Expr* v;
    int64_t i, n;
    if (is_list(spec)) {
        Expr* const* a = spec->data.function.args;
        size_t k = 0, c = spec->data.function.arg_count;
        if (c > 1 && a[c - 1]->type == EXPR_INTEGER) pos = a[--c];
        if (c == 2 && a[0]->type == EXPR_STRING) {
            const char* outer = canon_format(a[0]->data.string);
            if (strcmp(outer, "Text") == 0 || strcmp(outer, "Plaintext") == 0) k = 1;
        }
        if (c != k + 1) return NULL;
        spec = a[k];
    }
    if (spec->type != EXPR_STRING) return NULL;
    fmt = canon_format(spec->data.string);
    if (strcmp(fmt, "Package") == 0 || strcmp(fmt, "WL") == 0)
        return pos ? NULL : import_package(path);
    if (pos && strcmp(fmt, "Lines") != 0 && strcmp(fmt, "Words") != 0) return NULL;
    v = files_import_text(path, fmt);
    if (!v || !pos || !is_list(v)) return v;
    n = (int64_t)v->data.function.arg_count;
    i = pos->data.integer;
    if (i < 0) i += n + 1;
    if (i >= 1 && i <= n) {
        Expr* item = expr_copy(v->data.function.args[i - 1]);
        expr_free(v);
        return item;
    }
    expr_free(v);
    mth_message("Import", "noelem", "The Import element \"%lld\" is not present when importing as %s.",
                (long long)pos->data.integer, fmt);
    return failed();
}

/* Import[file] / Import[file, "Image"] -- decode a raster file into an Image.
 *
 * Returns $Failed when the file is missing or malformed, and NULL (unevaluated) when the path is
 * not a format this handles at all, which keeps the door open for Import of non-image formats
 * without this function having to claim them.
 */
static Expr* import_file(const Expr* res)
{
    const char* path;
    const char* fmt = NULL;
    unsigned char* px;
    double* buf;
    Expr* out;
    int w = 0, h = 0, n = 0;
    size_t count, i;

    if (res->type != EXPR_FUNCTION) return NULL;

    /* The scientific array formats (by format name or extension) come first;
     * NULL means the call names none of them. */
    {
        Expr* sci = mx_import(res);             /* whole expressions, *.mx */
        if (!sci) sci = sciio_import(res);
        if (sci) return sci;
    }
    if (res->data.function.arg_count < 1 || res->data.function.arg_count > 2) return NULL;

    path = path_arg(res, 0);                /* a string or File["s"] */
    if (!path) return NULL;

    /* The text formats and packages; a bare ".txt" file imports as "Text", a
     * ".m" or ".wl" file is evaluated. */
    if (res->data.function.arg_count == 2) {
        Expr* t = import_text_spec(path, res->data.function.args[1]);
        if (t) return t;
    } else if (has_ext(path, "txt")) {
        return files_import_text(path, "Text");
    } else if (has_ext(path, "m") || has_ext(path, "wl")) {
        return import_package(path);
    }

    /* A second argument is an element or format request. Only the ones that mean "the image
     * itself" are handled; "Data" or a channel request would be a different return type and is
     * better absent than wrong. */
    if (res->data.function.arg_count == 2) {
        fmt = canon_format(str_arg(res, 1));
        if (!fmt) return NULL;
        if (strcmp(fmt, "Image") != 0 && strcmp(fmt, "PNG") != 0 && strcmp(fmt, "JPEG") != 0 &&
            strcmp(fmt, "JPG") != 0 && strcmp(fmt, "BMP") != 0 && strcmp(fmt, "GIF") != 0 &&
            strcmp(fmt, "TGA") != 0 && strcmp(fmt, "PNM") != 0)
            return NULL;
    } else if (!is_decodable(path)) {
        return NULL;
    }

    /* 0 channels means "however many the file has", so a grey file stays grey and an RGBA file
     * keeps its alpha -- forcing RGB would invent two channels for the first and discard
     * transparency for the second. */
    px = stbi_load(path, &w, &h, &n, 0);
    if (!px) {
        /* Import::nffil for a missing file, Import::fmterr for one that does not
         * decode (audit Import#2). */
        FILE* probe = fopen(path, "rb");
        if (!probe)
            mth_message("Import", "nffil", "File %s not found during Import.", path);
        else {
            fclose(probe);
            mth_message("Import", "fmterr", "Cannot import data as %s format.",
                        fmt ? fmt : "an image");
        }
        return failed();
    }
    if (w <= 0 || h <= 0 || n <= 0) { stbi_image_free(px); return failed(); }

    count = (size_t)w * (size_t)h * (size_t)n;
    buf = (double*)malloc(count * sizeof(double));
    if (!buf) { stbi_image_free(px); return failed(); }
    for (i = 0; i < count; i++) buf[i] = (double)px[i] / 255.0;
    stbi_image_free(px);

    /* image_build_real hands back a canonical, PACKED image -- the same representation every
     * filter produces, so an imported photograph is not a second-class citizen. */
    out = image_build_real(buf, (size_t)w, (size_t)h, (size_t)n);
    free(buf);
    return out ? out : failed();
}

/* The format of the bytes b[0, n), told from how they begin; NULL for none. The
 * image signatures are short ("BM"), so the decoder must agree. */
static const char* sniff_binary(const unsigned char* b, size_t n)
{
    static const struct { const char* sig; size_t len; const char* fmt; } sigs[] = {
        {"\x89HDF\r\n\x1a\n", 8, "HDF5"}, {"PAR1", 4, "Parquet"}, {"CDF\x01", 4, "NetCDF"},
        {"CDF\x02", 4, "NetCDF"}, {"CDF\x05", 4, "NetCDF"},
        {"\x89PNG\r\n\x1a\n", 8, "Image"}, {"\xFF\xD8\xFF", 3, "Image"}, {"GIF8", 4, "Image"},
        {"BM", 2, "Image"}, {"8BPS", 4, "Image"}, {"#?RADIANCE", 10, "Image"},
        {"#?RGBE", 6, "Image"}, {"P5", 2, "Image"}, {"P6", 2, "Image"}
    };
    size_t i;
    int w, h, c;
    /* "GRIB", then the edition number as the eighth byte. */
    if (n >= 8 && memcmp(b, "GRIB", 4) == 0 && (b[7] == 1 || b[7] == 2)) return "GRIB";
    for (i = 0; i < sizeof sigs / sizeof sigs[0]; i++) {
        if (n < sigs[i].len || memcmp(b, sigs[i].sig, sigs[i].len) != 0) continue;
        if (strcmp(sigs[i].fmt, "Image") != 0) return sigs[i].fmt;
        return n <= INT_MAX && stbi_info_from_memory(b, (int)n, &w, &h, &c) ? "Image" : NULL;
    }
    return NULL;
}

/* The format to import data of no stated format as; NULL for unknown binary
 * data. `tables`: text in even columns is a "Table". */
static const char* sniff_format(const char* path, bool tables)
{
    size_t n = 0;
    char* b = files_slurp_raw(path, &n);
    const char* fmt;
    if (!b) return NULL;
    fmt = sniff_binary((const unsigned char*)b, n);
    if (!fmt && n >= 14 && memcmp(b, "%%MatrixMarket", 14) == 0) fmt = "MTX";
    if (!fmt && !memchr(b, '\0', n)) {
        fmt = "Text";
        if (tables) {
            n = files_crlf_normalize(b, n);
            if (text_is_tabular(b, n)) fmt = "Table";
        }
    }
    free(b);
    return fmt;
}

/* A call's arguments after the first: at most one format (a string or a list)
 * and then options. */
static bool import_args_ok(const Expr* call)
{
    size_t i, n = call->data.function.arg_count;
    for (i = 1; i < n; i++) {
        const Expr* a = call->data.function.args[i];
        if (is_rule_arg(a)) continue;
        if (i > 1 || (a->type != EXPR_STRING && !is_list(a))) return false;
    }
    return n >= 1;
}

/* A new call Import[path, fmt, rest...], where rest is the arguments of `call`
 * after its first; no fmt when fmt is NULL. The call is built afresh, never
 * edited in place: expr_copy only shares the node, so writing into a "copy"
 * would rewrite the caller's own expression. NULL when out of memory. */
static Expr* import_call(const char* path, const char* fmt, const Expr* call)
{
    size_t n = call->data.function.arg_count, k = 0, i;
    Expr** a = malloc((n + 1) * sizeof *a);
    Expr* d;
    if (!a) return NULL;
    a[k++] = expr_new_string(path);
    if (fmt) a[k++] = expr_new_string(fmt);
    for (i = 1; i < n; i++) a[k++] = expr_copy(call->data.function.args[i]);
    d = expr_new_function(expr_new_symbol("Import"), a, k);
    free(a);
    return d;
}

/* Import `path`, a temporary file (released here), with the arguments of `call`
 * after its first; `tables` as for sniff_format. Where Import leaves an unknown
 * format unevaluated, the format is told from the contents, or, when it was
 * named, reported and $Failed: the data must not be fetched again each time the
 * result is evaluated. */
static Expr* import_temp(const Expr* call, char* path, bool tables)
{
    size_t n = call->data.function.arg_count;
    const Expr* spec = n > 1 && !is_rule_arg(call->data.function.args[1])
                       ? call->data.function.args[1] : NULL;
    Expr* c = import_call(path, NULL, call);
    Expr* out = c ? import_file(c) : NULL;
    const char* fmt;

    expr_free(c);
    if (!out && !spec && (fmt = sniff_format(path, tables)) != NULL) {
        Expr* d = import_call(path, fmt, call);
        if (d) {
            out = import_file(d);
            expr_free(d);
        }
    }
    if (!out) {
        if (n > (spec ? 2u : 1u)) {
            mth_message("Import", "optx", "An option in the call is not supported for this format.");
        } else if (spec) {
            char* t = expr_to_string_outputform((Expr*)spec);
            mth_message("Import", "fmtnosup", "%s is not a supported Import format.", t ? t : "");
            free(t);
        } else {
            mth_message("Import", "infer", "Cannot infer the format of the data.");
        }
        out = failed();
    }
    temp_file_release(path);
    return out;
}

/* The s of URL["s"], or NULL. */
static const char* url_head_arg(const Expr* a)
{
    return a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
           a->data.function.head->data.symbol.name == SYM_URL && a->data.function.arg_count == 1 &&
           a->data.function.args[0]->type == EXPR_STRING
           ? a->data.function.args[0]->data.string : NULL;
}

static Expr* import_url(const Expr* call, const char* url)
{
    Expr* value;
    char* path = url_fetch(url, &value);
    return path ? import_temp(call, path, false) : value;
}

/* Import[file, ...] and Import["https://...", ...] (also URL["..."]): a URL is
 * downloaded and then imported as the file of that name would be. */
static Expr* builtin_import(Expr* res)
{
    const char* url;
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    url = url_head_arg(res->data.function.args[0]);
    if (!url) url = str_arg(res, 0);
    if (!url_has_scheme(url)) return import_file(res);
    return import_args_ok(res) ? import_url(res, url) : NULL;
}

/* The bytes a String stands for (malloc'd): its UTF-8, with U+0000, held as
 * C0 80, as a 0 byte. A string of characters below 256 that are the bytes of a
 * binary format (FromCharacterCode of a file's bytes) gives those bytes. */
static char* string_bytes(const char* s, size_t* len)
{
    size_t n = strlen(s), i, w = 0;
    unsigned char* b = calloc(n + 1, 1);    /* zeroed: no read of unset bytes (and no gcc -Wmaybe-uninitialized) */
    if (!b) return NULL;
    for (i = 0; i < n; i++) {
        unsigned char c = (unsigned char)s[i], d = (unsigned char)s[i + 1];
        if (c < 0x80) b[w++] = c;
        else if ((c == 0xC0 || c == 0xC2 || c == 0xC3) && (d & 0xC0) == 0x80) {
            b[w++] = (unsigned char)((c << 6) | (d & 0x3F));
            i++;
        } else break;
    }
    if (i < n || !sniff_binary(b, w)) {
        for (i = w = 0; i < n; i++) {
            if ((unsigned char)s[i] == 0xC0 && (unsigned char)s[i + 1] == 0x80) { b[w++] = 0; i++; }
            else b[w++] = (unsigned char)s[i];
        }
    }
    b[w] = '\0';
    *len = w;
    return (char*)b;
}

/* ImportString["data"], ImportString["data", fmt] -- the string as the contents
 * of a file, imported from one. The string is always the data: one that looks
 * like a URL is not fetched (ImportString["https://..."] is that text), and
 * nothing in it is executed unless the format "Package" is asked for. */
static Expr* builtin_importstring(Expr* res)
{
    const char* s;
    char* path;
    char* b;
    size_t n = 0;
    FILE* f;
    bool ok = false;

    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    s = str_arg(res, 0);
    if (!s) {
        char* t = expr_to_string_outputform(res->data.function.args[0]);
        mth_message("ImportString", "string", "First argument %s is not a string.", t ? t : "");
        free(t);
        return NULL;
    }
    if (!import_args_ok(res)) return NULL;

    b = string_bytes(s, &n);
    path = b ? temp_file_new("ImportString") : NULL;
    f = path ? fopen(path, "wb") : NULL;
    if (f) {
        ok = fwrite(b, 1, n, f) == n;
        ok = fclose(f) == 0 && ok;
    }
    free(b);
    if (!ok) {
        mth_message("ImportString", "tmpfile", "A temporary file could not be written.");
        temp_file_release(path);
        return failed();
    }
    return import_temp(res, path, true);
}

/* ------------------------------------------------------------------- Export */

/* Export[file, image] / Export[file, image, "PNG"] -- write an Image to a raster file.
 *
 * Returns the file name, which is what makes `Import[Export[f, img]]` a round trip that can be
 * written as one expression, and is Mathematica's return value too.
 */
static Expr* builtin_export(Expr* res)
{
    const char* path;
    const char* fmt = NULL;
    const Expr* img;
    double* pix = NULL;
    unsigned char* bytes;
    size_t w = 0, h = 0, ch = 0, count, i;
    int ok = 0;
    Expr* out;

    if (res->type != EXPR_FUNCTION) return NULL;

    /* The scientific array formats first. Export is packed-aware (pack.c), so
     * they receive packed lists and NDArrays as buffers and write straight
     * from them. */
    {
        Expr* sci = mx_export(res);
        if (!sci) sci = sciio_export(res);
        if (sci) return sci;
    }
    /* Every other writer below walks its data as an ordinary expression, so a
     * packed list (top level, or nested in Lists / Rules / Associations) is
     * materialised for them here -- what the evaluator's gate did before
     * Export opted in. A visible NDArray is left as it is, as before. */
    if (res->data.function.arg_count >= 2) {
        Expr* d0 = res->data.function.args[1];
        Expr* plain = NULL;
        if (is_packed_list(d0)) plain = pack_unpack(d0);
        else if (d0->type == EXPR_FUNCTION && expr_has_packed_below(d0)) plain = pack_materialize_nested(d0);
        if (plain) {
            Expr* ev = evaluate(plain);
            expr_free(plain);
            expr_free(d0);
            res->data.function.args[1] = ev;
            expr_invalidate_hash(res);
        }
    }
    /* Trailing options: ImageSize -> w (or {w, h}) resizes a raster image before
     * it is written (audit Export#5); the others are accepted and ignored. */
    size_t argc = res->data.function.arg_count;
    const Expr* image_size = NULL;
    while (argc > 2 && is_rule_arg(res->data.function.args[argc - 1])) {
        const Expr* o = res->data.function.args[argc - 1];
        const Expr* k = o->data.function.args[0];
        if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_ImageSize && !image_size)
            image_size = o->data.function.args[1];
        argc--;
    }
    if (argc < 2 || argc > 3) return NULL;

    path = path_arg(res, 0);                /* a string or File["s"] */
    if (!path) return NULL;
    if (argc == 3) {
        fmt = canon_format(str_arg(res, 2));
        if (!fmt) return NULL;
    }

    /* The text formats ("Text", "String", "Lines"; a .txt file is "Text") are written by
     * files.c, next to the importer they round-trip with. A name with no extension and no
     * format gives no way to choose a writer, which is an error rather than an unclaimed
     * format. Any other combination falls through to the image and graphics writers. */
    if (fmt) {
        Expr* t = files_export_text(path, res->data.function.args[1], fmt);
        if (t) return t;
    } else if (has_ext(path, "txt")) {
        return files_export_text(path, res->data.function.args[1], "Text");
    } else if (has_ext(path, "csv")) {
        return files_export_text(path, res->data.function.args[1], "CSV");
    } else if (has_ext(path, "tsv") || has_ext(path, "tab")) {
        return files_export_text(path, res->data.function.args[1], "TSV");
    } else if (has_ext(path, "m") || has_ext(path, "wl")) {
        return files_export_text(path, res->data.function.args[1], "Package");
    } else if (!path_has_extension(path)) {
        mth_message("Export", "infer", "Cannot infer format of file %s.", path_base_name(path));
        return failed();
    }

    /* Graphics[...] (Plot/ListPlot/Graphics output) -> PDF/PNG/JPEG. Handled
     * before image_load, which only understands Image[]. PDF is a
     * dependency-free vector writer; PNG/JPEG reuse the Raylib renderer. */
    {
        const Expr* gobj = res->data.function.args[1];
        if (gobj && gobj->type == EXPR_FUNCTION && gobj->data.function.head
            && gobj->data.function.head->type == EXPR_SYMBOL
            && (gobj->data.function.head->data.symbol.name == SYM_Graphics
                || gobj->data.function.head->data.symbol.name == SYM_Graphics3D)) {
            int is3d   = (gobj->data.function.head->data.symbol.name == SYM_Graphics3D);
            int is_pdf = (fmt && strcmp(fmt, "PDF") == 0) || (!fmt && has_ext(path, "pdf"));
            int is_png = (fmt && strcmp(fmt, "PNG") == 0) || (!fmt && has_ext(path, "png"));
            int is_jpg = (fmt && (strcmp(fmt, "JPEG") == 0 || strcmp(fmt, "JPG") == 0))
                         || (!fmt && (has_ext(path, "jpg") || has_ext(path, "jpeg")));
            if (!is_pdf && !is_png && !is_jpg) return NULL;  /* unclaimed format */

            int gok = 0;
            if (is_pdf) {
                /* PDF is a 2D vector format; 3D has no vector projection here. */
                gok = is3d ? 0 : graphics_export_pdf(gobj, path);
            } else {
#ifdef USE_GRAPHICS
                /* Raylib renders the plot to RGBA pixels (the 3D renderer for a
                 * Graphics3D); stb encodes them, so JPEG works regardless of
                 * what this Raylib build supports. */
                int gw, gh, ow = 0, oh = 0;
                unsigned char* rgba;
                if (is3d) {
                    /* 3D keeps the simple ImageSize-or-4:3 canvas: its renderer
                     * fits the scene to whatever region it is given. */
                    graphics_raster_size(gobj, &gw, &gh);
                    rgba = graphics3d_render_rgba(gobj, gw, gh, &ow, &oh);
                } else {
                    /* 2D sizes the canvas to the plot's AspectRatio so an
                     * ArrayPlot/DensityPlot/ContourPlot fills its frame instead
                     * of letterboxing horizontally inside a fixed 4:3 shape. */
                    graphics_raster_dims(gobj, &gw, &gh);
                    rgba = graphics_render_rgba(gobj, gw, gh, &ow, &oh);
                }
                if (rgba) {
                    if (is_jpg) gok = stbi_write_jpg(path, ow, oh, 4, rgba, JPEG_QUALITY);
                    else        gok = stbi_write_png(path, ow, oh, 4, rgba, ow * 4);
                    free(rgba);
                }
#else
                gok = 0;        /* PNG/JPEG of graphics needs the Raylib renderer */
#endif
            }
            if (!gok) {
                if (!is_pdf)
                    mth_message("Export", "nogl",
                                "Cannot render graphics to %s: no usable OpenGL window or context "
                                "in this session.", path_base_name(path));
                return failed();
            }
            out = expr_new_string(path);
            return out ? out : failed();
        }
    }

    img = res->data.function.args[1];
    Expr* resized = NULL;
    if (image_size) {
        Expr* ra[2] = { expr_copy((Expr*)img), expr_copy((Expr*)image_size) };
        Expr* call = expr_new_function(expr_new_symbol("ImageResize"), ra, 2);
        resized = evaluate(call);
        expr_free(call);
        img = resized;
    }
    int loaded = image_load(img, &w, &h, &ch, &pix);
    if (resized) expr_free(resized);
    if (!loaded) {
        /* A volume has no single raster to write, and silently writing its middle slice would be
         * a lie about what was exported. */
        return NULL;
    }

    count = w * h * ch;
    bytes = (unsigned char*)malloc(count ? count : 1);
    if (!bytes) { free(pix); return failed(); }
    for (i = 0; i < count; i++) {
        /* Clamp rather than wrap. A filter can legitimately overshoot the unit interval (an
         * unsharp mask does), and 8-bit output has nowhere to put that; wrapping would turn a
         * bright highlight black, which looks like a bug in the filter. The !(v > 0) form also
         * catches NaN. */
        double v = pix[i];
        if (!(v > 0.0)) bytes[i] = 0;
        else if (v >= 1.0) bytes[i] = 255;
        else bytes[i] = (unsigned char)(v * 255.0 + 0.5);
    }
    free(pix);

    if ((fmt && (strcmp(fmt, "PNG") == 0)) || (!fmt && has_ext(path, "png")))
        ok = stbi_write_png(path, (int)w, (int)h, (int)ch, bytes, (int)(w * ch));
    else if ((fmt && (strcmp(fmt, "JPEG") == 0 || strcmp(fmt, "JPG") == 0)) ||
             (!fmt && (has_ext(path, "jpg") || has_ext(path, "jpeg"))))
        ok = stbi_write_jpg(path, (int)w, (int)h, (int)ch, bytes, JPEG_QUALITY);
    else if ((fmt && strcmp(fmt, "BMP") == 0) || (!fmt && has_ext(path, "bmp")))
        ok = stbi_write_bmp(path, (int)w, (int)h, (int)ch, bytes);
    else if ((fmt && strcmp(fmt, "TGA") == 0) || (!fmt && has_ext(path, "tga")))
        ok = stbi_write_tga(path, (int)w, (int)h, (int)ch, bytes);
    else {
        free(bytes);
        return NULL;              /* an unclaimed format, not a failed write */
    }
    free(bytes);
    if (!ok) {
        mth_message("Export", "noopen", "Cannot open %s.", path);   /* audit Export#4 */
        return failed();
    }

    out = expr_new_string(path);
    return out ? out : failed();
}


/* -------------------------------------------------------------- RandomImage */

/* The default size, matching Mathematica's. Large enough that a filter's effect is visible and
 * small enough to print, resize and Export without thinking about it. */
#define RANDIMG_DEFAULT 150

/* A dimension pair {w, h}, a triple {w, h, d} (a volume: *d set, audit RandomImage#5), or a single
 * n meaning {n, n}. Returns false when the argument is none of these -- a symbolic size has to stay
 * unevaluated rather than become a guess. *d stays 0 for a plane. */
static bool read_size(const Expr* e, size_t* w, size_t* h, size_t* d)
{
    if (!e) return false;
    if (e->type == EXPR_INTEGER && e->data.integer > 0) {
        *w = *h = (size_t)e->data.integer;
        return true;
    }
    if (e->type == EXPR_FUNCTION && (e->data.function.arg_count == 2 || e->data.function.arg_count == 3) &&
        e->data.function.head && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_List) {
        size_t v[3] = { 0, 0, 0 };
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            const Expr* a = e->data.function.args[i];
            if (!a || a->type != EXPR_INTEGER || a->data.integer <= 0) return false;
            v[i] = (size_t)a->data.integer;
        }
        *w = v[0]; *h = v[1]; *d = v[2];
        return true;
    }
    return false;
}

/* RandomImage[dist, size]: pixels drawn from a distribution by RandomVariate (audit RandomImage#4),
 * so the same seed and the same sampler as everywhere else. The draws are stored as a "Real" image
 * unclipped, as RandomImage[max] stores values above 1. NULL when the distribution does not sample to
 * a real array. */
static Expr* random_image_dist(const Expr* dist, size_t w, size_t h, size_t d, size_t ch)
{
    int64_t whc;
    if (!mth_count_mul((int64_t)w, (int64_t)h, &whc) ||
        !mth_count_mul(whc, (int64_t)(d ? d : 1), &whc) ||
        !mth_count_mul(whc, (int64_t)ch, &whc) ||
        !mth_alloc_ok(whc, sizeof(double), NULL))
        return mth_nomem_abort();
    Expr* dims[4];
    size_t nd = 0;
    if (d) dims[nd++] = expr_new_integer((int64_t)d);
    dims[nd++] = expr_new_integer((int64_t)h);
    dims[nd++] = expr_new_integer((int64_t)w);
    if (ch > 1) dims[nd++] = expr_new_integer((int64_t)ch);
    Expr* shape = expr_new_function(expr_new_symbol(SYM_List), dims, nd);
    Expr* draws = eval_and_free(expr_new_function(expr_new_symbol("RandomVariate"),
                                                  (Expr*[]){ expr_copy((Expr*)dist), shape }, 2));
    Expr* img = eval_and_free(expr_new_function(expr_new_symbol(d ? SYM_Image3D : SYM_Image),
                                                (Expr*[]){ draws, expr_new_string("Real") }, 2));
    bool ok = d ? image3d_info(img, NULL, NULL, NULL, NULL, NULL)
                : image_info(img, NULL, NULL, NULL, NULL);
    if (!ok) { expr_free(img); return NULL; }
    return img;
}

/* RandomImage[] / RandomImage[max] / RandomImage[max, {w, h}] / ColorSpace -> "RGB"
 *
 * Noise is the input a filter is most often judged on -- a smoothing radius means nothing on a
 * checkerboard and everything on a noise field -- and until this existed the only way to get one
 * was to write a deterministic Mod expression and call it random.
 *
 * Samples come from `random_uniform_01`, the SAME stream RandomReal draws on, so SeedRandom makes
 * a random image reproducible. A private generator would have been simpler and would have quietly
 * made this the one random builtin that ignores the seed.
 */
static Expr* builtin_random_image(Expr* res)
{
    const Expr* colorspace = NULL;
    bool cs_given = false;
    OptEntry opts[] = { { "ColorSpace", &colorspace, &cs_given } };
    size_t argc = 0;
    size_t w = RANDIMG_DEFAULT, h = RANDIMG_DEFAULT, d = 0, ch = 1, n, i;
    const Expr* dist = NULL;
    double max = 1.0, min = 0.0;
    double* buf;
    Expr* out;

    if (res->type != EXPR_FUNCTION) return NULL;
    if (!options_extract(res, "RandomImage", opts, 1, &argc)) return NULL;
    if (argc > 2) return NULL;

    if (argc >= 1) {
        const Expr* a = res->data.function.args[0];
        if (!a) return NULL;
        /* max of any exactness: 1/2 and Pi as well as 2 and 0.5 (audit RandomImage#3) */
        if (image_real_value(a, &max)) { /* the range [0, max] */ }
        else if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
                 && a->data.function.head->data.symbol.name == SYM_List
                 && a->data.function.arg_count == 2) {
            /* RandomImage[{min, max}, size]: uniform on [min, max] (audit RandomImage#2) */
            if (!image_real_value(a->data.function.args[0], &min)
                || !image_real_value(a->data.function.args[1], &max)) return NULL;
            if (!(max > min)) return NULL;
        }
        else if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
                 && strstr(a->data.function.head->data.symbol.name, "Distribution") != NULL)
            dist = a;
        else return NULL;
        if (!dist && !(max > 0.0) && !(max > min)) return NULL;
    }
    if (argc == 2 && !read_size(res->data.function.args[1], &w, &h, &d)) return NULL;

    if (cs_given && colorspace && colorspace->type == EXPR_STRING) {
        const char* cs = colorspace->data.string;
        if (strcmp(cs, "RGB") == 0)            ch = 3;
        else if (strcmp(cs, "Grayscale") == 0) ch = 1;
        else return NULL;   /* an unsupported space is not silently grey */
    }

    if (dist) return random_image_dist(dist, w, h, d, ch);

    /* {w, h} are the user's: w*h*ch used to wrap (2^40 x 2^40 is 2^80 samples,
     * 0 mod 2^64), so an impossible image either overran a tiny buffer or ran
     * for minutes.  Checked, it aborts at once with General::nomem (audit
     * RandomImage#1).  w, h came from positive int64s, so the casts are exact. */
    {
        int64_t whc;
        if (!mth_count_mul((int64_t)w, (int64_t)h, &whc) ||
            !mth_count_mul(whc, (int64_t)(d ? d : 1), &whc) ||
            !mth_count_mul(whc, (int64_t)ch, &whc) ||
            !mth_alloc_ok(whc, sizeof(double), NULL))
            return mth_nomem_abort();
        n = (size_t)whc;
    }
    buf = (double*)malloc(n * sizeof(double));
    if (!buf) return mth_nomem_abort();
    /* Scaled by `max` and NOT clamped: the caller asked for that range, and a "Real" image is
     * free to hold values above 1 -- Export is where clamping belongs. */
    for (i = 0; i < n; i++) buf[i] = min + random_uniform_01() * (max - min);

    /* A {w, h, d} size is a volume, d slices of h x w (audit RandomImage#5). */
    out = d ? image3d_build_real(buf, w, h, d, ch) : image_build_real(buf, w, h, ch);
    free(buf);
    return out;
}

void imageio_init(void)
{
    sciio_init();
    mx_init();
    urlfetch_init();            /* $AllowInternet */
    symtab_add_builtin("Import", builtin_import);
    symtab_get_def("Import")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Import",
        "Import[\"file\"] reads a raster image file (PNG, JPEG, BMP, GIF, TGA, PSD, HDR, PNM) and "
        "returns an Image. Import[\"file\", \"Image\"] is the same. Samples are scaled by 1/255 "
        "into the unit interval, so the result is a \"Real\" image whatever the file's bit depth, "
        "and the file's channel count is preserved -- grey stays 1 channel, RGBA keeps its alpha. "
        "Gives $Failed for a missing or malformed file.\n"
        "Import[\"file\", \"Text\"] gives the file's contents as a string, less one trailing line "
        "break; \"String\" gives them exactly; \"Lines\" gives a list of lines. Line ends are "
        "normalised to \\n. A \".txt\" file imports as \"Text\" by default. \"Words\" gives the list "
        "of words and \"Table\" the rows of white-space separated fields, numbers as numbers; "
        "{\"Lines\", n} and {\"Words\", n} give one item.\n"
        "Import[\"file.m\"], also .wl or the format \"Package\", evaluates the file as Get does and "
        "gives the last value.\n"
        "Import[\"file.mx\"], or the format \"MX\", gives the expression Export wrote there; "
        "{\"MX\", \"HeldExpression\"} gives it unevaluated in HoldComplete.\n"
        "Import[\"https://...\"] and Import[URL[\"...\"]] download the file (http, https or ftp, with "
        "the curl program) and import it like a file of that name, so a .m URL is executed: use only "
        "sources you trust, or give \"Text\" to see the code. A name without a known extension is "
        "imported by its contents. Import::nfurl and $Failed when it cannot be retrieved: an HTTP "
        "error, a redirect from https to an insecure protocol, a file over 1 GiB, a connection not "
        "made within 30 seconds, or a transfer slower than 1 byte per second for 60 seconds.\n"
        "Scientific array formats, chosen by extension or by name (Import[\"f\", \"HDF5\"], "
        "Import[\"f\", {\"HDF5\", elem, ...}]): HDF5 (.h5 .hdf5 .he5), NetCDF (.nc .nc4 .cdf), GRIB "
        "editions 1 and 2 (.grib .grb .grib2 .grb2), Parquet (.parquet) and MTX / MatrixMarket "
        "(.mtx .mm). Numeric data is read in bulk straight into a packed array, keeping its type: "
        "every integer type widens exactly to Integers (unsigned 64-bit past 2^63 gives exact big "
        "Integers), Real32 stays single precision, complex and Boolean data are kept; strings come "
        "back as Strings.\n"
        "Tables: Import[\"f.csv\"] and Import[\"f.tsv\"] give the rows of a comma- or tab-separated "
        "file. Every column has one type (integers, reals, Booleans, ISO dates and times, else "
        "strings); a row of names above typed columns is recognised and kept as the first row; an "
        "empty cell or a word such as NA is Missing[\"NotAvailable\"]. Elements \"Data\" "
        "({\"Data\", rows, columns}, columns also by name), \"RawData\", \"ColumnLabels\", "
        "\"ColumnTypes\", \"ColumnCount\", \"RowCount\", \"Dimensions\"; options \"HeaderLines\", "
        "\"SkipLines\", \"FieldSeparators\", \"TextDelimiters\", \"EmptyField\", \"FillRows\", "
        "\"Numeric\", CharacterEncoding. Import[\"f.xlsx\"] gives a list of the sheets of a workbook, "
        "each a list of rows: numbers are Reals, cells formatted as dates DateObject, empty cells "
        "\"\"; {\"Data\", sheet, rows, columns} takes a sheet by name or position. Also \"Sheets\" "
        "(the names), \"SheetCount\", \"Dimensions\", \"Formulas\".\n"
        "HDF5: Import[f] and \"Datasets\" list the dataset paths (\"/grp/x\"); {\"Datasets\", name} "
        "reads one, {\"Datasets\", name, s1, s2, ...} reads a hyperslab, where each si is a Part spec "
        "for one axis (i, -i, All, i;;j, i;;j;;k, {i, j, ...}); \"Data\" gives <|path -> array|>, "
        "{\"Data\", k} the k-th; also \"Attributes\" ({\"Attributes\", path}), \"Groups\", "
        "\"Dimensions\", \"DataFormat\", \"DataEncoding\", \"ChunkDimensions\", \"Summary\".\n"
        "NetCDF: the HDF5 elements for variables, plus \"DimensionNames\", \"NamedDimensions\", "
        "\"Version\", \"Metadata\"; the CF missing-value attributes (_FillValue, missing_value, "
        "valid range) are applied; \"ScaleOffset\" -> True applies scale_factor and add_offset.\n"
        "GRIB: Import[f] and \"Datasets\" list the messages' parameter names; \"Data\" gives one "
        "field per message (an Nj x Ni matrix on a grid with Ni, Nj; a vector otherwise), "
        "{\"Data\", k} selects messages without decoding the others; \"GeoPosition\" gives "
        "{latitudes, longitudes}; \"Metadata\" ({\"Metadata\", k, \"key\"} reads any ecCodes key); "
        "\"Dimensions\", \"DataFormat\", \"MessageCount\", \"Summary\".\n"
        "Parquet: Import[f] gives <|column -> values|>; \"Data\" the rows; {\"Data\", rows} a row "
        "subset; \"Columns\", {\"Columns\", c, rows}; \"ColumnLabels\", \"ColumnTypes\", "
        "\"Dimensions\", \"RowGroupCount\", \"Metadata\", \"Schema\", \"Summary\".\n"
        "MTX: Import[f] and \"Data\" give the SparseArray of a coordinate file (symmetric, "
        "skew-symmetric and Hermitian storage expanded; pattern entries are 1; the first of "
        "duplicate entries wins, \"DuplicateEntries\" -> \"Sum\" adds them) or the packed matrix of "
        "an array file; also \"Comments\", \"MatrixStructure\", \"DataFormat\", \"Dimensions\", "
        "\"NonzeroCount\", \"Header\", \"Summary\".\n"
        "Options for these formats: \"ArrayType\" -> \"Packed\" (default) | \"NDArray\" | \"List\"; "
        "\"MissingValues\" -> Automatic (missing elements -- netCDF fill values, GRIB bitmap points, "
        "Parquet nulls -- are Missing[], in an ordinary List) | None (stored values) | v (v there; a "
        "machine number of the array's kind keeps it packed). NaN and infinities in a file come "
        "back as Indeterminate and Infinity. Import[f, \"Elements\"] lists a format's elements. "
        "Gives $Failed with Import::nffil (missing file), Import::fmterr (not valid in the format), "
        "Import::noelem (no such element or dataset), Import::nolib (the format's library was not "
        "compiled in), or a format-specific message.");

    symtab_add_builtin("ImportString", builtin_importstring);
    symtab_get_def("ImportString")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ImportString",
        "ImportString[\"data\", \"format\"] imports data in the given format from a string, as Import "
        "does from a file: \"Text\", \"String\", \"Lines\", \"Words\", \"Table\", \"Package\" "
        "(evaluates the string), \"Image\", \"MTX\", \"HDF5\" and the other formats and elements of "
        "Import.\n"
        "ImportString[\"data\"] finds the format from the contents: images, HDF5, NetCDF, GRIB, Parquet "
        "and Matrix Market data by their signatures, two or more lines with the same number of fields "
        "as \"Table\", anything else as \"Text\".\n"
        "The string is always the data itself: ImportString never retrieves a URL "
        "(ImportString[\"https://...\"] is that text; use Import for a URL), and evaluates "
        "nothing unless the format \"Package\" is given.");

    symtab_add_builtin("Export", builtin_export);
    symtab_get_def("Export")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Export",
        "Export[\"file\", obj] writes obj to a file, choosing the format from the file extension; "
        "Export[\"file\", obj, \"FMT\"] states it explicitly. An Image writes to a raster file "
        "(PNG, JPEG, BMP, TGA); its samples outside the unit interval are clamped, since 8-bit "
        "output has no room for them. A Graphics object (the result of Plot, ListPlot, Graphics, "
        "...) writes to PDF, PNG, or JPEG: PDF is a resolution-independent vector file produced "
        "without any external library and works headless, while PNG and JPEG render through the "
        "graphics backend and so need graphics support compiled in and a display. A Graphics3D "
        "object (Plot3D, ParametricPlot3D, ...) exports to PNG or JPEG the same way; it has no "
        "vector-PDF form. The text formats \"Text\" (the default for .txt: a string as its "
        "characters, a list one element per line, anything else in input form), \"Lines\" (one "
        "element per line) and \"String\" (the bytes exactly) write what Import reads back in the "
        "same format.\n"
        "Export[\"file.mx\", expr], or the format \"MX\", stores any expression exactly in a binary "
        "form; options CompressionMethod -> None | \"ZLIB\" | \"ZSTD\", CompressionLevel.\n"
        "Scientific array formats (by extension or name: HDF5, NetCDF, GRIB, Parquet, MTX) are "
        "written straight from the buffer of a packed array or NDArray; a plain List is packed "
        "first. Data must be rectangular machine numbers, Booleans or Strings: ragged data is "
        "Export::ragged, symbolic or exact non-integer data Export::nonnum.\n"
        "HDF5 and NetCDF: Export[f, array] writes \"/Dataset1\"; Export[f, {\"/a\" -> a, ...}] (or an "
        "Association, or with the element \"Datasets\") writes named datasets, creating groups; "
        "Export[f, {\"Datasets\" -> {...}, \"Attributes\" -> {path -> {key -> value}}, \"DataFormat\" -> "
        "{path -> type}, \"DataEncoding\" -> {...}, \"DimensionNames\" -> {path -> {names}}}, "
        "\"Rules\"] is the full form. Options: \"DataFormat\" -> \"Integer8\" ... \"Integer64\", "
        "\"UnsignedInteger8\" ... \"UnsignedInteger64\", \"Real32\", \"Real64\", \"ComplexReal32\", "
        "\"ComplexReal64\" (integer narrowing is range-checked, Export::range); CompressionLevel -> "
        "0..9 (deflate); \"DataEncoding\" -> \"GZIP\" | \"Shuffle\" | \"Fletcher32\" | a list; "
        "\"ChunkDimensions\" -> dims; OverwriteTarget -> \"Append\" adds to an existing file. "
        "Missing[] is written as the NetCDF fill value.\n"
        "GRIB: Export[f, field] writes one regular latitude/longitude message, Export[f, {f1, f2, "
        "...}] several; options \"Metadata\" -> <|key -> value|> (any ecCodes key, or one "
        "Association per message), \"GeoPosition\" -> {{lat1, lon1}, {lat2, lon2}} (first and last "
        "grid points), \"Edition\" -> 1 | 2, \"PackingType\" -> \"grid_ieee\" (default, exact) | "
        "\"grid_simple\" with \"BitsPerValue\" -> n. Missing[] points go in the bitmap.\n"
        "Parquet: an Association or list of name -> column, a matrix (columns \"C1\", ...) or a "
        "vector; options CompressionMethod -> \"None\" | \"Snappy\" | \"ZSTD\" | \"GZIP\", "
        "CompressionLevel, \"RowGroupSize\" -> n, \"DataFormat\"; Missing[] is written as null.\n"
        "MTX: a SparseArray writes coordinate format (integer, real or complex from its values; the "
        "background must be 0), a dense matrix writes array format (\"MatrixFormat\" -> "
        "\"Coordinate\" for coordinate); \"MatrixStructure\" -> Automatic (default: symmetric, "
        "skew-symmetric or Hermitian storage when the matrix has that symmetry) | \"General\" | "
        "...; \"Comments\" -> {lines}. Reals are written in the shortest form that reads back "
        "exactly.\n"
        "Returns the file name, so Import[Export[f, x], ...] round-trips; $Failed with "
        "Export::nodir or OpenWrite::noopen (Export::noopen for the array formats) when the file "
        "cannot be written, Export::infer for a name with no extension and no format, and "
        "Export::nolib when an array format's library was not compiled in.");
    symtab_add_builtin("RandomImage", builtin_random_image);
    symtab_get_def("RandomImage")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("RandomImage",
        "RandomImage[] gives a 150x150 grey image of uniform noise on [0, 1]. RandomImage[max] "
        "scales the range to [0, max]; RandomImage[max, {w, h}] sets the size, and a single n "
        "means {n, n}, and {w, h, d} gives an Image3D; RandomImage[{min, max}, size] draws on [min, max]; "
        "RandomImage[dist, size] draws each pixel from the distribution dist by RandomVariate. ColorSpace -> \"RGB\" gives three independent channels. Samples are drawn "
        "from the same stream as RandomReal, so SeedRandom makes the result reproducible.");
}
