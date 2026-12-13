/* image.c -- Image, ImageQ, ImageDimensions, ImageChannels, ImageType, ImageData.
 *
 * The image subsystem starts here, and starts small on purpose: a validated representation with
 * accessors, and nothing that filters. ImageConvolve, GaussianFilter, Binarize and the rest all
 * need to ask an image its size, its channel count and its pixel type before they can do
 * anything, so those questions get answered first and answered once.
 *
 * THE CANONICAL FORM IS Image[data, type], WHICH IS ALSO REAL WOLFRAM SYNTAX. Image[data]
 * normalises to it by inferring the type. That normalisation is what makes validity decidable:
 * a builtin that returns NULL leaves its expression alone, so a valid Image[data] and a
 * nonsensical Image["hello"] would be indistinguishable -- both unevaluated. Normalising means
 * a canonical two-argument form is exactly what passed validation, and ImageQ tests for it.
 *
 * ROW-MAJOR, AND THE TRANSPOSITION IS THE WHOLE TRAP. ImageData is a HEIGHT x WIDTH array --
 * data[y][x], rows down the image -- while ImageDimensions reports {WIDTH, HEIGHT}. The two are
 * transposed relative to each other, which is Wolfram's convention and the single most common
 * source of silently-wrong image code. A test pins a non-square image precisely because a
 * square one cannot tell the two apart.
 *
 * WHY THE TYPE MATTERS RATHER THAN BEING DECORATION. It fixes the RANGE of a stored value, and
 * ImageData returns reals in the unit interval by scaling out that range: a "Byte" 255 becomes
 * exactly 1.0 and a "Bit" 1 becomes exactly 1.0. Storing the original integers and scaling on
 * read (rather than scaling on construction) keeps Image[...] round-trippable -- what went in
 * is what FullForm shows -- and makes the scaling an assertion about one function instead of a
 * property spread across two.
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "linalg/numarray.h"
#include "ndarray.h"
#include "pack.h"
#include "image.h"
#include "eval.h"
#include "numeric.h"
#include "message.h"
#include "print.h"

/* ---- shape and type inspection of a nested List ---- */

static bool img_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Defined below; img_shape needs it for the packed case. */
static bool img_shape_fast(const Expr* d, size_t* h, size_t* w, size_t* c);
/* Defined with the volumetric code below; the shared constructor needs it. */
static bool img3_shape(const Expr* d, size_t* dp, size_t* h, size_t* w, size_t* c,
                       bool* all_int, double* lo, double* hi);

/* Walk a rank-2 or rank-3 numeric array, checking it is RECTANGULAR and collecting its shape.
 *
 * Raggedness is rejected rather than padded or truncated. A ragged array is not an image, and
 * every downstream filter indexes it as if it were rectangular -- so accepting one would turn a
 * clear refusal here into an out-of-bounds read somewhere far away. */
static bool img_shape(const Expr* d, size_t* h, size_t* w, size_t* c,
                      bool* all_int, double* lo, double* hi) {
    /* A packed buffer is machine reals or machine integers by construction, so there is nothing
     * per-element to validate: every element is already numeric and non-complex. Read the range
     * straight from the buffer, which is what makes constructing an Image from a filter's output
     * O(pixels) of arithmetic rather than O(pixels) of Expr inspection. */
    if (is_ndarray(d)) {
        const NDArrayData* a = &d->data.ndarray;
        if (!img_shape_fast(d, h, w, c)) return false;
        if (a->dtype == NDT_COMPLEX64 || a->dtype == NDT_COMPLEX32) return false;
        size_t n = (*h) * (*w) * (*c);
        *all_int = (a->dtype == NDT_INT64 || a->dtype == NDT_BOOL);
        *lo = *hi = 0.0;
        for (size_t i = 0; i < n; i++) {
            double re = 0.0, imv = 0.0;
            ndt_get(a->data, i, a->dtype, &re, &imv);
            if (imv != 0.0) return false;
            if (i == 0) { *lo = *hi = re; }
            else { if (re < *lo) *lo = re; if (re > *hi) *hi = re; }
        }
        return true;
    }
    if (!img_is_list(d) || d->data.function.arg_count == 0) return false;
    size_t rows = d->data.function.arg_count;
    size_t cols = 0, chan = 0;
    bool rank3 = false;
    *all_int = true;
    *lo = 0.0; *hi = 0.0;
    bool first = true;

    for (size_t y = 0; y < rows; y++) {
        const Expr* row = d->data.function.args[y];
        if (!img_is_list(row) || row->data.function.arg_count == 0) return false;
        if (y == 0) cols = row->data.function.arg_count;
        else if (row->data.function.arg_count != cols) return false;   /* ragged */

        for (size_t x = 0; x < cols; x++) {
            const Expr* px = row->data.function.args[x];
            if (img_is_list(px)) {
                /* A list-valued pixel: this is a multichannel image. Every pixel must then be
                 * a list of the SAME length, or the channel count is not a property of the
                 * image at all. */
                if (y == 0 && x == 0) { rank3 = true; chan = px->data.function.arg_count; }
                if (!rank3 || px->data.function.arg_count != chan || chan == 0) return false;
                for (size_t k = 0; k < chan; k++) {
                    double re = 0.0, im = 0.0;
                    const Expr* v = px->data.function.args[k];
                    if (!na_read_scalar(v, &re, &im) || im != 0.0) return false;
                    if (v->type != EXPR_INTEGER) *all_int = false;
                    if (first) { *lo = *hi = re; first = false; }
                    else { if (re < *lo) *lo = re; if (re > *hi) *hi = re; }
                }
            } else {
                if (rank3) return false;         /* mixed rank-2 and rank-3 rows */
                double re = 0.0, im = 0.0;
                if (!na_read_scalar(px, &re, &im) || im != 0.0) return false;
                if (px->type != EXPR_INTEGER) *all_int = false;
                if (first) { *lo = *hi = re; first = false; }
                else { if (re < *lo) *lo = re; if (re > *hi) *hi = re; }
            }
        }
    }
    *h = rows; *w = cols; *c = rank3 ? chan : 1;
    return true;
}

static const char* img_type_name(ImgType t) {
    switch (t) {
        case IMG_BIT:   return "Bit";
        case IMG_BYTE:  return "Byte";
        case IMG_BIT16: return "Bit16";
        default:        return "Real";
    }
}

/* The CANONICAL type names -- the only ones a canonical Image[data, type] carries, so the only ones
 * image_info accepts. */
static bool img_type_from_name(const char* s, ImgType* out) {
    if (strcmp(s, "Bit") == 0)   { *out = IMG_BIT;   return true; }
    if (strcmp(s, "Byte") == 0)  { *out = IMG_BYTE;  return true; }
    if (strcmp(s, "Bit16") == 0) { *out = IMG_BIT16; return true; }
    if (strcmp(s, "Real") == 0)  { *out = IMG_REAL;  return true; }
    return false;
}

/* A type as a CALLER may state it: the canonical names plus Mathematica's "Real32" and "Real64", which
 * both mean Mathilda's one real type (stored in double precision either way) and normalise to "Real". */
static bool img_type_parse(const Expr* ty, ImgType* out) {
    if (!ty || ty->type != EXPR_STRING || !ty->data.string) return false;
    if (img_type_from_name(ty->data.string, out)) return true;
    if (strcmp(ty->data.string, "Real32") == 0 || strcmp(ty->data.string, "Real64") == 0) {
        *out = IMG_REAL;
        return true;
    }
    return false;
}

/* Largest stored value of an integer type; 0 for "Real", which has no range. */
static double img_type_max(ImgType t) {
    switch (t) {
        case IMG_BIT:   return 1.0;
        case IMG_BYTE:  return 255.0;
        case IMG_BIT16: return 65535.0;
        default:        return 0.0;
    }
}

/* Coerce one value, given in the type's OWN range, to a storable value of that type.
 *
 * Mathematica: "values in data are coerced to the specified type by rounding or clipping". An integer
 * type rounds to the nearest integer (halves round up) and clips to [0, max], so Image[{{0, 300}},
 * "Byte"] stores {0, 255} and Image[{{0.5, 2}}, "Bit"] stores {1, 1}. NaN has no nearest integer and
 * reads as 0, Mathematica's default "IndeterminateValue". "Real" stores any real unchanged, because
 * Mathematica's real images allow any value and only DISPLAY the unit interval. */
static double img_coerce(double v, ImgType t) {
    if (t == IMG_REAL) return v;
    if (v != v) return 0.0;
    double mx = img_type_max(t);
    if (!(v > 0.0)) return 0.0;
    if (v >= mx) return mx;
    return floor(v + 0.5);
}

/* Shape of a canonical image WITHOUT walking every pixel.
 *
 * Added because a benchmark caught the obvious implementation being far too slow: routing
 * image_info through the full validator made ImageDimensions cost 0.59 ms on a 512x512 image,
 * because asking how wide an image is touched all 262144 pixels. A filter pipeline queries
 * dimensions constantly, so that compounds.
 *
 * The canonical two-argument form can only be produced by Image[], which validates every pixel,
 * so re-validating them here is redundant for any image the system built. What is still checked
 * is RECTANGULARITY -- O(height) row-length comparisons, ~500x cheaper than O(pixels) -- because
 * a hand-typed Image[{{1,2},{3}}, "Bit"] must not pass as an image when every filter downstream
 * will index it as rectangular. Per-pixel numeric checking is the part that stays in
 * construction, where it is paid once. */
static bool img_shape_fast(const Expr* d, size_t* h, size_t* w, size_t* c) {
    /* A PACKED image answers in O(1) from its dims, with no walking at all -- the point of
     * storing one. rank 2 is grey, rank 3 is height x width x channels. */
    if (is_ndarray(d)) {
        const NDArrayData* a = &d->data.ndarray;
        if (a->rank == 2) { *h = (size_t)a->dims[0]; *w = (size_t)a->dims[1]; *c = 1; return true; }
        if (a->rank == 3) {
            *h = (size_t)a->dims[0]; *w = (size_t)a->dims[1]; *c = (size_t)a->dims[2];
            return *c > 0;
        }
        return false;
    }
    if (!img_is_list(d) || d->data.function.arg_count == 0) return false;
    size_t rows = d->data.function.arg_count;
    const Expr* r0 = d->data.function.args[0];
    if (!img_is_list(r0) || r0->data.function.arg_count == 0) return false;
    size_t cols = r0->data.function.arg_count;
    for (size_t y = 1; y < rows; y++) {
        const Expr* row = d->data.function.args[y];
        if (!img_is_list(row) || row->data.function.arg_count != cols) return false;
    }
    const Expr* p0 = r0->data.function.args[0];
    size_t chan = 1;
    if (img_is_list(p0)) {
        chan = p0->data.function.arg_count;
        if (chan == 0) return false;
    }
    *h = rows; *w = cols; *c = chan;
    return true;
}

/* Can this data sit in a canonical image of type t?
 *
 * A BUFFER answers in O(1): only complex storage is refused. Buffers come from the constructor or a
 * filter, both of which coerce, so re-scanning every pixel here would repeat work already done -- the
 * reason img_shape_fast exists at all.
 *
 * NESTED data gets the full per-leaf check, and that check is the fix for a real bug. The constructor
 * declines by returning NULL, which leaves Image[data, type] unevaluated -- and an unevaluated
 * Image[{{0, 300}}, "Byte"] has exactly the canonical SHAPE. With only a shape check, ImageQ said True
 * for it and ImageData divided 300 by 255. Nested storage is the slow path anyway (packing disabled,
 * or data the constructor could not coerce), so O(pixels) here costs nothing the path was not already
 * paying. */
static bool img_leaves_storable(const Expr* e, ImgType t) {
    if (img_is_list(e)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!img_leaves_storable(e->data.function.args[i], t)) return false;
        return true;
    }
    double re = 0.0, im = 0.0;
    if (!na_read_scalar(e, &re, &im) || im != 0.0) return false;
    if (t == IMG_REAL) return true;
    return e->type == EXPR_INTEGER && re >= 0.0 && re <= img_type_max(t);
}

static bool img_data_storable(const Expr* d, ImgType t) {
    if (is_ndarray(d))
        return d->data.ndarray.dtype != NDT_COMPLEX64 && d->data.ndarray.dtype != NDT_COMPLEX32;
    return img_leaves_storable(d, t);
}

/* Is this data ALREADY the canonical storage for type t -- a visible NDArray of the right dtype whose
 * every value is storable? That is the constructor's fixed point, and it must check the VALUES of an
 * integer buffer: a literal Image[{{0, 300, ...}}, "Byte"] large enough to auto-pack arrives here as an
 * int64 buffer, and a dtype-only check waved it through uncoerced. A "Real" buffer has no range, so it
 * is O(1); only integer types pay the (vectorisable) scan. */
static bool img_buffer_canonical(const Expr* d, ImgType t) {
    if (!is_ndarray(d)) return false;
    const NDArrayData* a = &d->data.ndarray;
    if (a->present_as != NDA_HEAD_NDARRAY) return false;
    if (t == IMG_REAL) return a->dtype == NDT_FLOAT64;
    if (a->dtype != NDT_INT64) return false;
    size_t n = 1;
    for (int i = 0; i < a->rank; i++) n *= (size_t)a->dims[i];
    const int64_t* p = (const int64_t*)a->data;
    int64_t mx = (int64_t)img_type_max(t);
    for (size_t i = 0; i < n; i++)
        if (p[i] < 0 || p[i] > mx) return false;
    return true;
}

bool image_info(const Expr* e, size_t* width, size_t* height,
                size_t* channels, ImgType* type) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* hd = e->data.function.head;
    if (!hd || hd->type != EXPR_SYMBOL || hd->data.symbol.name != SYM_Image)
        return false;
    const Expr* ty = e->data.function.args[1];
    if (!ty || ty->type != EXPR_STRING) return false;
    ImgType t;
    if (!img_type_from_name(ty->data.string, &t)) return false;

    size_t h = 0, w = 0, c = 0;
    if (!img_shape_fast(e->data.function.args[0], &h, &w, &c)) return false;
    if (!img_data_storable(e->data.function.args[0], t)) return false;
    if (width) *width = w;
    if (height) *height = h;
    if (channels) *channels = c;
    if (type) *type = t;
    return true;
}

/* Image[data] -- validate and normalise to Image[data, type].
 * Image[data, "type"] -- validate against the stated type.
 *
 * TYPE INFERENCE, and where it deliberately stops. All-integer data whose values are only 0 and
 * 1 is "Bit"; all-integer within 0..255 is "Byte"; anything else is "Real". Inference looks at
 * the values and nothing else, so it is predictable from the data alone -- and it is why
 * Image[{{0, 1}, {1, 0}}] is a bit image while Image[{{0., 1.}, {1., 0.}}] is a real one, which
 * is a distinction a caller can rely on rather than having to guess. */
/* Canonicalise pixel/voxel data onto the VISIBLE NDArray surface, preserving stored values exactly and
 * without scaling. Rank-generic, so Image and Image3D share it.
 *
 * Exists because the two ways an image can come into being disagreed about representation, which made
 * `===` useless on images. image_build_real -- what every filter returns -- always builds an NDArray,
 * while the constructor only promoted data that arrived ALREADY packed. A rank-2 Table is nested, not
 * packed, so `Image[Table[...], "Real"]` stayed a tree and was never SameQ to any computed image with
 * identical pixels. Both had the right numbers, so nothing caught it: the round-trip tests that would
 * have compared a constructed image against a computed one were the ones just being written.
 *
 * The dtype follows the pixel type rather than being FLOAT64 throughout: "Bit" and "Byte" hold integers
 * and ImageData reports stored values, so storing them as reals would turn a byte 200 into `200.` where
 * Mathematica prints `200`.
 *
 * The fill is a recursive row-major walk rather than indexed loops, which is what lets one function
 * serve both ranks -- the alternative was a 2-D version and a 3-D copy of it, and a dropped detail
 * between the two is this subsystem's most repeated bug. */
static bool img_fill_nested(const Expr* e, double* out, size_t total, size_t* at) {
    if (!e) return false;
    if (img_is_list(e)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!img_fill_nested(e->data.function.args[i], out, total, at)) return false;
        return true;
    }
    double re = 0.0, im = 0.0;
    if (*at >= total) return false;
    if (!na_read_scalar(e, &re, &im) || im != 0.0) return false;
    out[(*at)++] = re;
    return true;
}

/* The stated values of `data` (nested or a buffer) as a flat row-major double array. Caller frees.
 * A short count means the data was ragged in a way the shape check accepted; refusing is the only safe
 * answer, since the tail would otherwise be uninitialised memory read as pixels. */
static double* img_values(const Expr* data, size_t total) {
    double* v = malloc(sizeof(double) * (total ? total : 1));
    if (!v) return NULL;
    if (is_ndarray(data)) {
        const NDArrayData* a = &data->data.ndarray;
        size_t n = 1;
        for (int i = 0; i < a->rank; i++) n *= (size_t)a->dims[i];
        if (n != total) { free(v); return NULL; }
        for (size_t i = 0; i < n; i++) {
            double re = 0.0, imv = 0.0;
            ndt_get(a->data, i, a->dtype, &re, &imv);
            if (imv != 0.0) { free(v); return NULL; }
            v[i] = re;
        }
        return v;
    }
    size_t at = 0;
    if (!img_fill_nested(data, v, total, &at) || at != total) { free(v); return NULL; }
    return v;
}

/* Nested Lists of a flat buffer, reals or (for the integer types) integers. */
static Expr* img_nest_typed(const double* buf, const int64_t* dims, int rank, size_t offset,
                            bool ints) {
    size_t n = (size_t)dims[0];
    Expr** kids = malloc(sizeof(Expr*) * n);
    if (!kids) return NULL;
    bool ok = true;
    for (size_t i = 0; i < n; i++) kids[i] = NULL;
    size_t stride = 1;
    for (int r = 1; r < rank; r++) stride *= (size_t)dims[r];
    for (size_t i = 0; i < n && ok; i++) {
        if (rank == 1)
            kids[i] = ints ? expr_new_integer((int64_t)buf[offset + i])
                           : expr_new_real(buf[offset + i]);
        else
            kids[i] = img_nest_typed(buf, dims + 1, rank - 1, offset + i * stride, ints);
        if (!kids[i]) ok = false;
    }
    if (!ok) {
        for (size_t i = 0; i < n; i++) expr_free(kids[i]);
        free(kids);
        return NULL;
    }
    Expr* o = expr_new_function(expr_new_symbol(SYM_List), kids, n);
    free(kids);
    return o;
}

/* Canonical storage for type t from a flat buffer of values, COERCED on the way in.
 *
 * `unit` says what the values are: false means they are in the type's own range (the data of
 * Image[data, type]), true means they are unit-interval brightnesses (an existing image being
 * converted by Image[image, type]), which are scaled by the type's maximum before coercion.
 *
 * The result is a VISIBLE NDArray -- the surface the evaluator's post-gate leaves alone, for the
 * reason image_build_real documents -- whose dtype follows the type: "Bit", "Byte" and "Bit16" hold
 * integers, since ImageData reports stored values and a byte 200 must print as `200`, not `200.`.
 * When a buffer cannot be built (packing disabled) it is the equivalent nested List; a nested image is
 * still a valid one, merely slower. */
static Expr* img_typed_storage(double* vals, const int64_t* dims, int rank, ImgType t, bool unit) {
    size_t total = 1;
    for (int i = 0; i < rank; i++) total *= (size_t)dims[i];
    double mx = img_type_max(t);
    for (size_t i = 0; i < total; i++)
        vals[i] = img_coerce((unit && t != IMG_REAL) ? vals[i] * mx : vals[i], t);

    NDType dt = (t == IMG_REAL) ? NDT_FLOAT64 : NDT_INT64;
    void* raw = NULL;
    Expr* nd = ndbuild_open(rank, dims, dt, &raw);
    if (nd && raw) {
        if (dt == NDT_INT64) {
            int64_t* p = (int64_t*)raw;
            for (size_t i = 0; i < total; i++) p[i] = (int64_t)vals[i];
        } else {
            memcpy(raw, vals, sizeof(double) * total);
        }
        nd->data.ndarray.present_as = NDA_HEAD_NDARRAY;
        return nd;
    }
    if (nd) expr_free(nd);
    return img_nest_typed(vals, dims, rank, 0, t != IMG_REAL);
}

/* The shared constructor body for Image (planar) and Image3D (volumetric).
 *
 * Image[data] infers the type; Image[data, type] states it and COERCES the data to it -- rounding and
 * clipping for the integer types, as Mathematica does -- rather than declining, so the only data left
 * unevaluated is data that is not a rectangular array of real numbers at all. Image[image, type]
 * converts an existing image, and Image[image] is the image itself. */
/* The presentation options an Image may carry -- ColorSpace, Interleaving, ImageSize, ... -- do not
 * change the pixels the canonical Image[data, type] stores, so they are accepted and dropped: the
 * image is valid and every accessor reads it (audit Image#1, ImageDimensions#1). An unknown
 * option still leaves the call unevaluated. */
static bool img_droppable_option(const Expr* a) {
    if (!a || a->type != EXPR_FUNCTION || a->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = a->data.function.head->data.symbol.name;
    if ((h != SYM_Rule && h != SYM_RuleDelayed) || a->data.function.arg_count != 2) return false;
    const Expr* k = a->data.function.args[0];
    if (k->type != EXPR_SYMBOL) return false;
    static const char* const names[] = { "ColorSpace", "Interleaving", "ImageSize", "Magnification",
        "ImageResolution", "MetaInformation", "ImageMargins", "Background", "BaseStyle" };
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
        if (strcmp(k->data.symbol.name, names[i]) == 0) return true;
    return false;
}

/* Every leaf a real number or an exact numeric quantity (Pi, Sqrt[2]); *need set when one is the
 * latter, i.e. when numericizing would change something. */
static bool img_leaves_numericizable(const Expr* e, bool* need) {
    if (img_is_list(e)) {
        if (e->data.function.arg_count == 0) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!img_leaves_numericizable(e->data.function.args[i], need)) return false;
        return true;
    }
    double re = 0.0, im = 0.0;
    if (na_read_scalar(e, &re, &im)) return im == 0.0;
    if (!expr_is_numeric_quantity(e)) return false;
    *need = true;
    return true;
}

static Expr* img_construct(Expr* res, const char* head, bool vol) {
    size_t argc = res->data.function.arg_count;
    if (argc >= 2 && img_droppable_option(res->data.function.args[argc - 1])) {
        size_t keep = argc;
        while (keep > 1 && img_droppable_option(res->data.function.args[keep - 1])) keep--;
        if (keep > 2) return NULL;
        Expr* a[2];
        for (size_t i = 0; i < keep; i++) a[i] = expr_copy(res->data.function.args[i]);
        return expr_new_function(expr_new_symbol(head), a, keep);
    }
    if (argc != 1 && argc != 2) return NULL;
    Expr* data = res->data.function.args[0];

    ImgType t = IMG_REAL;
    bool stated = false;
    if (argc == 2) {
        if (!img_type_parse(res->data.function.args[1], &t)) return NULL;
        stated = true;
    }
    const Expr* ty = (argc == 2) ? res->data.function.args[1] : NULL;
    bool canonical_name = ty && strcmp(ty->data.string, img_type_name(t)) == 0;

    /* Already canonical AND already on the NDArray surface with storable values: leave it alone, or the
     * evaluator would never reach a fixed point. */
    if (stated && canonical_name && img_buffer_canonical(data, t)) return NULL;

    /* Image[image] / Image[image, type]: a CONVERSION between types. Brightness is what is preserved:
     * the source is read in unit scale and re-quantised to the target type. */
    size_t w = 0, h = 0, dp = 1, c = 0; ImgType t0;
    bool is_img = vol ? image3d_info(data, &w, &h, &dp, &c, &t0)
                      : image_info(data, &w, &h, &c, &t0);
    if (is_img) {
        if (!stated || t == t0) return expr_copy(data);
        double* buf = NULL;
        bool ok = vol ? image3d_load(data, &w, &h, &dp, &c, &buf)
                      : image_load(data, &w, &h, &c, &buf);
        if (!ok) return NULL;
        int64_t dims[4]; int rank = 0;
        if (vol) dims[rank++] = (int64_t)dp;
        dims[rank++] = (int64_t)h; dims[rank++] = (int64_t)w;
        if (c > 1) dims[rank++] = (int64_t)c;
        Expr* two[2];
        two[0] = img_typed_storage(buf, dims, rank, t, true);
        free(buf);
        two[1] = expr_new_string(img_type_name(t));
        if (!two[0] || !two[1]) { expr_free(two[0]); expr_free(two[1]); return NULL; }
        return expr_new_function(expr_new_symbol(head), two, 2);
    }

    bool all_int = false; double lo = 0.0, hi = 0.0;
    bool shaped = vol ? img3_shape(data, &dp, &h, &w, &c, &all_int, &lo, &hi)
                      : img_shape(data, &h, &w, &c, &all_int, &lo, &hi);
    if (!shaped) {
        /* Exact numeric constants (Pi, E, Sqrt[2]/2) are numbers too: numericize and construct from
         * that, as a rational already is (audit Image#2). Only when every leaf that is not already a
         * real is a numeric quantity, so symbolic data keeps its own form. */
        bool need = false;
        if (!is_ndarray(data) && img_leaves_numericizable(data, &need) && need) {
            Expr* nd = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                                                       (Expr*[]){ expr_copy(data) }, 1));
            Expr* args2[2] = { nd, argc == 2 ? expr_copy(res->data.function.args[1]) : NULL };
            Expr* again = expr_new_function(expr_new_symbol(head), args2, argc);
            Expr* out = img_construct(again, head, vol);
            expr_free(again);
            if (out) return out;
        }
        /* Not an array of real numbers: say so (audit Image3D#3), and stay unevaluated. */
        if (vol)
            image_message("Image3D", "imgarray", "The specified argument %s should be an array of "
                          "rank 3 or 4 with machine-sized numbers.", data);
        else
            image_message("Image", "imgarray", "The specified argument %s should be an array of "
                          "rank 2 or 3 with machine-sized numbers.", data);
        return NULL;
    }
    if (!stated) {
        if (all_int && lo >= 0.0 && hi <= 1.0)        t = IMG_BIT;
        else if (all_int && lo >= 0.0 && hi <= 255.0) t = IMG_BYTE;
        else                                          t = IMG_REAL;
    }

    int64_t dims[4]; int rank = 0;
    if (vol) dims[rank++] = (int64_t)dp;
    dims[rank++] = (int64_t)h; dims[rank++] = (int64_t)w;
    if (c > 1) dims[rank++] = (int64_t)c;
    size_t total = dp * h * w * c;
    double* vals = img_values(data, total);
    if (!vals) return NULL;
    Expr* two[2];
    two[0] = img_typed_storage(vals, dims, rank, t, false);
    free(vals);
    if (!two[0]) return NULL;
    /* Nested fallback that changed nothing: this IS the canonical form, so decline to keep the
     * fixed point. */
    if (stated && canonical_name && !is_ndarray(two[0]) && expr_eq(two[0], data)) {
        expr_free(two[0]);
        return NULL;
    }
    two[1] = expr_new_string(img_type_name(t));
    if (!two[1]) { expr_free(two[0]); return NULL; }
    return expr_new_function(expr_new_symbol(head), two, 2);
}

static Expr* builtin_image(Expr* res) { return img_construct(res, "Image", false); }

/* Build a canonical image of type t from a UNIT-SCALE buffer (see image.h). Shared by both ranks:
 * `depth` is 0 for a plane. */
static Expr* img_build_typed(const double* buf, size_t width, size_t height, size_t depth,
                             size_t channels, ImgType t) {
    if (!buf || width == 0 || height == 0 || channels == 0) return NULL;
    int64_t dims[4]; int rank = 0;
    if (depth) dims[rank++] = (int64_t)depth;
    dims[rank++] = (int64_t)height; dims[rank++] = (int64_t)width;
    if (channels > 1) dims[rank++] = (int64_t)channels;
    size_t n = (depth ? depth : 1) * height * width * channels;
    double* v = malloc(sizeof(double) * n);
    if (!v) return NULL;
    memcpy(v, buf, sizeof(double) * n);
    Expr* two[2];
    two[0] = img_typed_storage(v, dims, rank, t, true);
    free(v);
    two[1] = expr_new_string(img_type_name(t));
    if (!two[0] || !two[1]) { expr_free(two[0]); expr_free(two[1]); return NULL; }
    return expr_new_function(expr_new_symbol(depth ? "Image3D" : "Image"), two, 2);
}

Expr* image_build_typed(const double* buf, size_t width, size_t height, size_t channels,
                        ImgType t) {
    return img_build_typed(buf, width, height, 0, channels, t);
}

Expr* image3d_build_typed(const double* buf, size_t width, size_t height, size_t depth,
                          size_t channels, ImgType t) {
    if (depth == 0) return NULL;
    return img_build_typed(buf, width, height, depth, channels, t);
}

static Expr* builtin_imageq(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    bool q = image_info(res->data.function.args[0], NULL, NULL, NULL, NULL);
    return expr_new_symbol(q ? SYM_True : SYM_False);
}

/* ImageDimensions -- {WIDTH, HEIGHT}, transposed relative to ImageData's height x width. */
static Expr* builtin_imagedimensions(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    size_t w = 0, h = 0, dp = 0;
    /* A 3-D image reports {width, height, depth} -- three elements, and REVERSED from the
     * depth x height x width storage order. Six orderings are possible with three axes and a cubic
     * volume validates none of them, so every test uses distinct extents. */
    if (image3d_info(res->data.function.args[0], &w, &h, &dp, NULL, NULL)) {
        Expr* three[3];
        three[0] = expr_new_integer((int64_t)w);
        three[1] = expr_new_integer((int64_t)h);
        three[2] = expr_new_integer((int64_t)dp);
        if (!three[0] || !three[1] || !three[2]) {
            expr_free(three[0]); expr_free(three[1]); expr_free(three[2]); return NULL;
        }
        return expr_new_function(expr_new_symbol(SYM_List), three, 3);
    }
    const Expr* a = res->data.function.args[0];
    if (!image_info(a, &w, &h, NULL, NULL)) {
        /* A Graphics object has the dimensions of its raster, which an explicit ImageSize -> {w, h}
         * states (audit ImageDimensions#2). Without one the size is the renderer's choice, so the
         * call stays unevaluated rather than guess it. */
        if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Graphics
                || a->data.function.head->data.symbol.name == SYM_Graphics3D)) {
            for (size_t i = 1; i < a->data.function.arg_count; i++) {
                const Expr* o = a->data.function.args[i];
                if (o->type != EXPR_FUNCTION || o->data.function.arg_count != 2
                    || o->data.function.head->type != EXPR_SYMBOL
                    || (o->data.function.head->data.symbol.name != SYM_Rule
                        && o->data.function.head->data.symbol.name != SYM_RuleDelayed)
                    || o->data.function.args[0]->type != EXPR_SYMBOL
                    || o->data.function.args[0]->data.symbol.name != SYM_ImageSize) continue;
                const Expr* v = o->data.function.args[1];
                if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
                    && v->data.function.head->data.symbol.name == SYM_List
                    && v->data.function.arg_count == 2
                    && v->data.function.args[0]->type == EXPR_INTEGER
                    && v->data.function.args[1]->type == EXPR_INTEGER
                    && v->data.function.args[0]->data.integer > 0
                    && v->data.function.args[1]->data.integer > 0)
                    return expr_copy((Expr*)v);
                break;
            }
            return NULL;
        }
        /* Anything else is not an image (audit ImageDimensions#3). */
        image_message("ImageDimensions", "imginv", "Expecting an image or graphics instead of %s.", a);
        return NULL;
    }
    Expr* two[2];
    two[0] = expr_new_integer((int64_t)w);
    two[1] = expr_new_integer((int64_t)h);
    if (!two[0] || !two[1]) { expr_free(two[0]); expr_free(two[1]); return NULL; }
    return expr_new_function(expr_new_symbol(SYM_List), two, 2);
}

static Expr* builtin_imagechannels(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    size_t c = 0;
    if (image3d_info(res->data.function.args[0], NULL, NULL, NULL, &c, NULL))
        return expr_new_integer((int64_t)c);
    if (!image_info(res->data.function.args[0], NULL, NULL, &c, NULL)) return NULL;
    return expr_new_integer((int64_t)c);
}

static Expr* builtin_imagetype(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    ImgType t;
    if (image3d_info(res->data.function.args[0], NULL, NULL, NULL, NULL, &t))
        return expr_new_string(img_type_name(t));
    if (!image_info(res->data.function.args[0], NULL, NULL, NULL, &t)) return NULL;
    return expr_new_string(img_type_name(t));
}

/* Scale one stored value into the unit interval according to the image's type. */
static double img_to_unit(double v, ImgType t) {
    if (t == IMG_BYTE)  return v / 255.0;
    if (t == IMG_BIT16) return v / 65535.0;
    return v;                       /* Bit is already 0 or 1; Real is already unit-scaled */
}

/* Recursively rebuild the pixel array, scaling leaves. The structure is copied rather than
 * flattened because ImageData must give back the SAME shape it was handed -- height x width for
 * grey, height x width x channels for colour, interleaved. */
/* Rebuild nested Lists from a flat row-major buffer of ANY rank, scaling leaves.
 *
 * The 2-D and 3-D cases are unrolled below for directness, but a colour VOLUME is rank 4 and
 * unrolling a fourth level would be the point at which the pattern should have been a recursion
 * from the start. One axis per call, with the stride being the product of the remaining dims. */
static Expr* nd_nest(const void* data, NDType dt, const int64_t* dims, int rank,
                     size_t offset, ImgType t, bool raw) {
    size_t n = (size_t)dims[0];
    Expr** kids = malloc(sizeof(Expr*) * n);
    if (!kids) return NULL;
    bool ok = true;
    for (size_t i = 0; i < n; i++) kids[i] = NULL;

    if (rank == 1) {
        for (size_t i = 0; i < n && ok; i++) {
            if (raw) {
                kids[i] = ndarray_buffer_element_to_expr(data, offset + i, dt);
            } else {
                double re = 0.0, imv = 0.0;
                ndt_get(data, offset + i, dt, &re, &imv);
                kids[i] = expr_new_real(img_to_unit(re, t));
            }
            if (!kids[i]) ok = false;
        }
    } else {
        size_t stride = 1;
        for (int r = 1; r < rank; r++) stride *= (size_t)dims[r];
        for (size_t i = 0; i < n && ok; i++) {
            kids[i] = nd_nest(data, dt, dims + 1, rank - 1, offset + i * stride, t, raw);
            if (!kids[i]) ok = false;
        }
    }
    if (!ok) {
        for (size_t i = 0; i < n; i++) expr_free(kids[i]);
        free(kids);
        return NULL;
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), kids, n);
    free(kids);
    return out;
}

static Expr* img_scale_tree(const Expr* e, ImgType t, bool raw) {
    /* A buffer-backed image: rebuild the nested List from the buffer, scaling as we go.
     *
     * ImageData must always answer with a List whatever the storage is -- a caller writing
     * Part[ImageData[img], y, x] cannot be asked to care whether the image happened to exceed the
     * packing threshold. This branch is what makes the storage an implementation detail rather
     * than a visible fork in the API, and its absence is what the first version got wrong: every
     * test used a small image, stayed on the nested path, and so never touched it. */
    if (is_ndarray(e)) {
        /* Rank 4 is a colour VOLUME. Rebuilding it as nested Lists needs a general recursion over
         * dims rather than the two-and-a-bit levels the 2-D case hard-codes, so ranks above 3
         * recurse one axis at a time. */
        const NDArrayData* a = &e->data.ndarray;
        if (a->rank > 3) {
            return nd_nest(a->data, a->dtype, a->dims, a->rank, 0, t, raw);
        }
        size_t h = (size_t)a->dims[0];
        size_t w = (a->rank >= 2) ? (size_t)a->dims[1] : 1;
        size_t c = (a->rank >= 3) ? (size_t)a->dims[2] : 1;
        Expr** rows = malloc(sizeof(Expr*) * h);
        if (!rows) return NULL;
        bool ok = true;
        for (size_t y = 0; y < h; y++) rows[y] = NULL;
        for (size_t y = 0; y < h && ok; y++) {
            Expr** cols = malloc(sizeof(Expr*) * w);
            if (!cols) { ok = false; break; }
            for (size_t x = 0; x < w; x++) cols[x] = NULL;
            for (size_t x = 0; x < w && ok; x++) {
                if (c == 1) {
                    double re = 0.0, imv = 0.0;
                    ndt_get(a->data, y * w + x, a->dtype, &re, &imv);
                    cols[x] = raw ? ndarray_buffer_element_to_expr(a->data, y * w + x, a->dtype)
                                  : expr_new_real(img_to_unit(re, t));
                } else {
                    Expr** ch = malloc(sizeof(Expr*) * c);
                    if (!ch) { ok = false; break; }
                    bool okc = true;
                    for (size_t k = 0; k < c; k++) {
                        size_t idx = (y * w + x) * c + k;
                        double re = 0.0, imv = 0.0;
                        ndt_get(a->data, idx, a->dtype, &re, &imv);
                        ch[k] = raw ? ndarray_buffer_element_to_expr(a->data, idx, a->dtype)
                                    : expr_new_real(img_to_unit(re, t));
                        if (!ch[k]) okc = false;
                    }
                    if (okc) cols[x] = expr_new_function(expr_new_symbol(SYM_List), ch, c);
                    else for (size_t k = 0; k < c; k++) expr_free(ch[k]);
                    free(ch);
                }
                if (!cols[x]) ok = false;
            }
            if (ok) rows[y] = expr_new_function(expr_new_symbol(SYM_List), cols, w);
            else for (size_t x = 0; x < w; x++) expr_free(cols[x]);
            free(cols);
            if (!rows[y]) ok = false;
        }
        if (!ok) {
            for (size_t y = 0; y < h; y++) expr_free(rows[y]);
            free(rows);
            return NULL;
        }
        Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, h);
        free(rows);
        return out;
    }
    if (img_is_list(e)) {
        size_t n = e->data.function.arg_count;
        Expr** kids = malloc(sizeof(Expr*) * n);
        if (!kids) return NULL;
        bool ok = true;
        for (size_t i = 0; i < n; i++) {
            kids[i] = img_scale_tree(e->data.function.args[i], t, raw);
            if (!kids[i]) ok = false;
        }
        if (!ok) {
            for (size_t i = 0; i < n; i++) expr_free(kids[i]);
            free(kids);
            return NULL;
        }
        Expr* out = expr_new_function(expr_new_symbol(SYM_List), kids, n);
        free(kids);
        return out;
    }
    double re = 0.0, im = 0.0;
    if (!na_read_scalar(e, &re, &im) || im != 0.0) return NULL;
    /* expr_copy takes a mutable pointer; the cast is safe because it only reads. */
    if (raw) return expr_copy((Expr*)e);
    return expr_new_real(img_to_unit(re, t));
}

/* ImageData[img] -- pixels as reals in [0, 1].
 * ImageData[img, "Byte"] / [img, "Bit"] / [img, "Real"] -- the stored values, unscaled.
 *
 * The default SCALES, which is Wolfram's behaviour and the reason the type is stored at all: a
 * "Byte" 255 comes back as exactly 1.0 and a 0 as exactly 0.0. Requesting a type returns the
 * raw stored values instead, which is the round-trip a caller needs to get back what it put in.
 */
static Expr* builtin_imagedata(Expr* res) {
    size_t argc = res->data.function.arg_count;
    /* Interleaving -> False gives the channels OUTERMOST, c x h x w (c x d x h x w for a volume);
     * True is the default interleaved order (audit ImageData#1). */
    if (argc == 2 || argc == 3) {
        const Expr* o = res->data.function.args[argc - 1];
        if (o->type == EXPR_FUNCTION && o->data.function.arg_count == 2
            && o->data.function.head->type == EXPR_SYMBOL
            && (o->data.function.head->data.symbol.name == SYM_Rule
                || o->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && o->data.function.args[0]->type == EXPR_SYMBOL
            && strcmp(o->data.function.args[0]->data.symbol.name, "Interleaving") == 0) {
            const Expr* v = o->data.function.args[1];
            if (v->type != EXPR_SYMBOL || (v->data.symbol.name != SYM_True && v->data.symbol.name != SYM_False))
                return NULL;
            size_t c = 0, dp = 0;
            bool vol = image3d_info(res->data.function.args[0], NULL, NULL, &dp, &c, NULL);
            if (!vol && !image_info(res->data.function.args[0], NULL, NULL, &c, NULL)) return NULL;
            Expr* a[2];
            for (size_t i = 0; i + 1 < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* inner = expr_new_function(expr_new_symbol("ImageData"), a, argc - 1);
            if (v->data.symbol.name == SYM_True || c == 1) return inner;
            Expr* perm = vol
                ? expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_new_integer(2),
                      expr_new_integer(3), expr_new_integer(4), expr_new_integer(1) }, 4)
                : expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_new_integer(2),
                      expr_new_integer(3), expr_new_integer(1) }, 3);
            return expr_new_function(expr_new_symbol(SYM_Transpose), (Expr*[]){ inner, perm }, 2);
        }
    }
    if (argc != 1 && argc != 2) return NULL;
    Expr* img = res->data.function.args[0];
    ImgType t;
    /* Works for both ranks: the scaling walk is shape-agnostic, so a volume needs only the type. */
    if (!image3d_info(img, NULL, NULL, NULL, NULL, &t)
        && !image_info(img, NULL, NULL, NULL, &t)) return NULL;

    bool raw = false;
    if (argc == 2) {
        Expr* ty = res->data.function.args[1];
        ImgType want;
        if (!img_type_parse(ty, &want)) return NULL;
        /* Only the image's OWN type may be requested. Converting between types is a separate
         * operation with its own rounding decisions, and quietly doing it here would hide them. */
        if (want != t) return NULL;
        raw = true;
    }
    return img_scale_tree(img->data.function.args[0], t, raw);
}

bool image_load(const Expr* img, size_t* width, size_t* height, size_t* channels,
                double** buf) {
    size_t w = 0, h = 0, c = 0; ImgType t;
    if (!image_info(img, &w, &h, &c, &t)) return false;
    double* out = malloc(sizeof(double) * w * h * c);
    if (!out) return false;

    const Expr* d = img->data.function.args[0];

    /* THE fast path this whole change exists for: a packed image is already a flat row-major
     * buffer in exactly the order needed, so loading it is a scale over contiguous memory rather
     * than a walk over height*width*channels Expr nodes. Measurements put the walk at ~4.6 ms per
     * 262144 pixels, which dominated every filter at small kernel radii. */
    if (is_ndarray(d)) {
        const NDArrayData* a = &d->data.ndarray;
        size_t n = h * w * c;
        /* A "Real" float64 image needs no conversion AT ALL -- img_to_unit is the identity for it --
         * so the load is one memcpy rather than n calls through ndt_get's dtype switch. This is not a
         * micro-optimisation: every filter in the subsystem begins with image_load and ends with
         * image_build_real, and build_real already memcpy'd, so the per-element load was the entire
         * remaining marshalling cost. It showed up as ImagePad taking 0.57 ms where the pad itself is
         * ~0.05 -- the pad was never the expense. Byte and Bit still scale per element, since there
         * the conversion is real work. */
        if (a->dtype == NDT_FLOAT64 && t == IMG_REAL) {
            memcpy(out, a->data, sizeof(double) * n);
        } else {
        for (size_t i = 0; i < n; i++) {
            double re = 0.0, imv = 0.0;
            ndt_get(a->data, i, a->dtype, &re, &imv);
            if (imv != 0.0) { free(out); return false; }
            out[i] = img_to_unit(re, t);
        }
        }
        if (width) *width = w;
        if (height) *height = h;
        if (channels) *channels = c;
        *buf = out;
        return true;
    }

    for (size_t y = 0; y < h; y++) {
        const Expr* row = d->data.function.args[y];
        for (size_t x = 0; x < w; x++) {
            const Expr* px = row->data.function.args[x];
            for (size_t k = 0; k < c; k++) {
                const Expr* v = (c == 1) ? px : px->data.function.args[k];
                double re = 0.0, im = 0.0;
                if (!na_read_scalar(v, &re, &im) || im != 0.0) { free(out); return false; }
                out[(y * w + x) * c + k] = img_to_unit(re, t);
            }
        }
    }
    if (width) *width = w;
    if (height) *height = h;
    if (channels) *channels = c;
    *buf = out;
    return true;
}

Expr* image_build_real(const double* buf, size_t width, size_t height, size_t channels) {
    if (!buf || width == 0 || height == 0 || channels == 0) return NULL;

    /* Build a PACKED array when packing is available: one memcpy-shaped loop into a machine
     * buffer instead of height*width*channels expr_new_real calls. ndbuild_open returns NULL when
     * packing is disabled or the array is under the size threshold, and the nested-Expr path below
     * then runs exactly as before -- so small images keep their old representation and every
     * existing test keeps its exact answer. */
    {
        int64_t dims[3];
        int rank;
        if (channels == 1) { rank = 2; dims[0] = (int64_t)height; dims[1] = (int64_t)width; }
        else { rank = 3; dims[0] = (int64_t)height; dims[1] = (int64_t)width;
               dims[2] = (int64_t)channels; }
        void* raw = NULL;
        Expr* nd = ndbuild_open(rank, dims, NDT_FLOAT64, &raw);
        if (nd && raw) {
            memcpy(raw, buf, sizeof(double) * width * height * channels);
            /* Present as a VISIBLE NDArray, not a packed List, and this is the crux.
             *
             * eval.c's POST-GATE materialises any packed LIST still sitting inside a node that
             * has come to rest -- unconditionally, with no aware check, because for an ordinary
             * head a resting buffer means "a fast path declined it" and an inert Mod[buffer]
             * would then behave differently from Mod[plain list]. That reasoning is right, and it
             * is fatal here: Image[...] is a CONTAINER, so coming to rest holding its pixels is
             * exactly what it is for. A packed-List image was materialised on every single
             * evaluation, which is why marking the image heads AWARE changed nothing.
             *
             * The gate never touches a visible NDArray -- the asymmetry SPEC.md documents -- so
             * that is the surface an image's storage has to use. */
            nd->data.ndarray.present_as = NDA_HEAD_NDARRAY;
            Expr* two[2];
            two[0] = nd;
            two[1] = expr_new_string("Real");
            if (!two[1]) { expr_free(nd); return NULL; }
            return expr_new_function(expr_new_symbol(SYM_Image), two, 2);
        }
        if (nd) expr_free(nd);
    }

    Expr** rows = malloc(sizeof(Expr*) * height);
    if (!rows) return NULL;
    bool ok = true;
    for (size_t y = 0; y < height; y++) rows[y] = NULL;
    for (size_t y = 0; y < height && ok; y++) {
        Expr** cols = malloc(sizeof(Expr*) * width);
        if (!cols) { ok = false; break; }
        for (size_t x = 0; x < width; x++) cols[x] = NULL;
        for (size_t x = 0; x < width && ok; x++) {
            if (channels == 1) {
                cols[x] = expr_new_real(buf[(y * width + x)]);
            } else {
                Expr** ch = malloc(sizeof(Expr*) * channels);
                if (!ch) { ok = false; break; }
                bool okc = true;
                for (size_t k = 0; k < channels; k++) {
                    ch[k] = expr_new_real(buf[(y * width + x) * channels + k]);
                    if (!ch[k]) okc = false;
                }
                if (okc) cols[x] = expr_new_function(expr_new_symbol(SYM_List), ch, channels);
                else for (size_t k = 0; k < channels; k++) expr_free(ch[k]);
                free(ch);
            }
            if (!cols[x]) ok = false;
        }
        if (ok) rows[y] = expr_new_function(expr_new_symbol(SYM_List), cols, width);
        else for (size_t x = 0; x < width; x++) expr_free(cols[x]);
        free(cols);
        if (!rows[y]) ok = false;
    }
    if (!ok) {
        for (size_t y = 0; y < height; y++) expr_free(rows[y]);
        free(rows);
        return NULL;
    }
    Expr* data = expr_new_function(expr_new_symbol(SYM_List), rows, height);
    free(rows);
    if (!data) return NULL;
    Expr* two[2];
    two[0] = data;
    two[1] = expr_new_string("Real");
    if (!two[1]) { expr_free(data); return NULL; }
    return expr_new_function(expr_new_symbol(SYM_Image), two, 2);
}

/* ---- Image3D: volumetric images ------------------------------------------
 *
 * A volume is depth x height x width (slices outermost, indexed data[[z, y, x]]) for grey, or
 * depth x height x width x channels for colour. ImageDimensions reports {width, height, depth} --
 * FULLY REVERSED from the storage order. That is Mathematica's convention and it is the 3-D version
 * of the trap the 2-D accessors already carry, only worse: with three axes there are six possible
 * orderings and a cubic test volume validates none of them. Every test here therefore uses
 * DISTINCT depth, height and width.
 *
 * The validation and storage follow the 2-D path exactly: a buffer answers its shape in O(1) from
 * its dims, a nested List is walked once at construction, and computed volumes are stored on the
 * visible NDArray surface so the post-gate cannot flatten them.
 */

/* Shape of a canonical 3-D image without walking the voxels. */
static bool img3_shape_fast(const Expr* d, size_t* dp, size_t* h, size_t* w, size_t* c) {
    if (is_ndarray(d)) {
        const NDArrayData* a = &d->data.ndarray;
        if (a->rank == 3) {
            *dp = (size_t)a->dims[0]; *h = (size_t)a->dims[1]; *w = (size_t)a->dims[2]; *c = 1;
            return true;
        }
        if (a->rank == 4) {
            *dp = (size_t)a->dims[0]; *h = (size_t)a->dims[1]; *w = (size_t)a->dims[2];
            *c = (size_t)a->dims[3];
            return *c > 0;
        }
        return false;
    }
    /* Nested: check every slice is rectangular and of the same shape. O(depth * height), not
     * O(voxels) -- the same trade the 2-D accessor makes, and for the same reason. */
    if (!img_is_list(d) || d->data.function.arg_count == 0) return false;
    size_t nd = d->data.function.arg_count;
    size_t nh = 0, nw = 0, nc = 1;
    for (size_t z = 0; z < nd; z++) {
        const Expr* sl = d->data.function.args[z];
        if (!img_is_list(sl) || sl->data.function.arg_count == 0) return false;
        if (z == 0) nh = sl->data.function.arg_count;
        else if (sl->data.function.arg_count != nh) return false;
        for (size_t y = 0; y < nh; y++) {
            const Expr* row = sl->data.function.args[y];
            if (!img_is_list(row) || row->data.function.arg_count == 0) return false;
            if (z == 0 && y == 0) {
                nw = row->data.function.arg_count;
                const Expr* p0 = row->data.function.args[0];
                if (img_is_list(p0)) {
                    nc = p0->data.function.arg_count;
                    if (nc == 0) return false;
                }
            } else if (row->data.function.arg_count != nw) return false;
        }
    }
    *dp = nd; *h = nh; *w = nw; *c = nc;
    return true;
}

/* Full validation: every voxel numeric and real, plus the range and integer-ness for type
 * inference. */
static bool img3_shape(const Expr* d, size_t* dp, size_t* h, size_t* w, size_t* c,
                       bool* all_int, double* lo, double* hi) {
    if (!img3_shape_fast(d, dp, h, w, c)) return false;
    *all_int = true; *lo = 0.0; *hi = 0.0;
    bool first = true;

    if (is_ndarray(d)) {
        const NDArrayData* a = &d->data.ndarray;
        if (a->dtype == NDT_COMPLEX64 || a->dtype == NDT_COMPLEX32) return false;
        size_t n = (*dp) * (*h) * (*w) * (*c);
        *all_int = (a->dtype == NDT_INT64 || a->dtype == NDT_BOOL);
        for (size_t i = 0; i < n; i++) {
            double re = 0.0, imv = 0.0;
            ndt_get(a->data, i, a->dtype, &re, &imv);
            if (imv != 0.0) return false;
            if (first) { *lo = *hi = re; first = false; }
            else { if (re < *lo) *lo = re; if (re > *hi) *hi = re; }
        }
        return true;
    }

    /* A list-valued voxel makes a channel axis, even of length 1: {{{{v}, ...}}} is a one-channel
     * volume, as the packed d x h x w x 1 buffer and the planar h x w x 1 case are (audit
     * Image3D#2). */
    bool listvox = img_is_list(d->data.function.args[0]->data.function.args[0]->data.function.args[0]);
    for (size_t z = 0; z < *dp; z++) {
        const Expr* sl = d->data.function.args[z];
        for (size_t y = 0; y < *h; y++) {
            const Expr* row = sl->data.function.args[y];
            for (size_t x = 0; x < *w; x++) {
                const Expr* px = row->data.function.args[x];
                if (*c > 1 || listvox) {
                    if (!img_is_list(px) || px->data.function.arg_count != *c) return false;
                    for (size_t k = 0; k < *c; k++) {
                        const Expr* v = px->data.function.args[k];
                        double re = 0.0, imv = 0.0;
                        if (!na_read_scalar(v, &re, &imv) || imv != 0.0) return false;
                        if (v->type != EXPR_INTEGER) *all_int = false;
                        if (first) { *lo = *hi = re; first = false; }
                        else { if (re < *lo) *lo = re; if (re > *hi) *hi = re; }
                    }
                } else {
                    if (img_is_list(px)) return false;   /* mixed rank */
                    double re = 0.0, imv = 0.0;
                    if (!na_read_scalar(px, &re, &imv) || imv != 0.0) return false;
                    if (px->type != EXPR_INTEGER) *all_int = false;
                    if (first) { *lo = *hi = re; first = false; }
                    else { if (re < *lo) *lo = re; if (re > *hi) *hi = re; }
                }
            }
        }
    }
    return true;
}

bool image3d_info(const Expr* e, size_t* width, size_t* height, size_t* depth,
                  size_t* channels, ImgType* type) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* hd = e->data.function.head;
    if (!hd || hd->type != EXPR_SYMBOL || hd->data.symbol.name != SYM_Image3D)
        return false;
    const Expr* ty = e->data.function.args[1];
    if (!ty || ty->type != EXPR_STRING) return false;
    ImgType t;
    if (!img_type_from_name(ty->data.string, &t)) return false;
    size_t dp = 0, h = 0, w = 0, c = 0;
    if (!img3_shape_fast(e->data.function.args[0], &dp, &h, &w, &c)) return false;
    if (!img_data_storable(e->data.function.args[0], t)) return false;
    if (width) *width = w;
    if (height) *height = h;
    if (depth) *depth = dp;
    if (channels) *channels = c;
    if (type) *type = t;
    return true;
}

bool image3d_load(const Expr* img, size_t* width, size_t* height, size_t* depth,
                  size_t* channels, double** buf) {
    size_t w = 0, h = 0, dp = 0, c = 0; ImgType t;
    if (!image3d_info(img, &w, &h, &dp, &c, &t)) return false;
    double* out = malloc(sizeof(double) * dp * h * w * c);
    if (!out) return false;
    const Expr* d = img->data.function.args[0];

    if (is_ndarray(d)) {
        const NDArrayData* a = &d->data.ndarray;
        size_t n = dp * h * w * c;
        /* The same memcpy the planar loader got, and it belongs here for the same reason: a "Real"
         * float64 volume needs no conversion at all, since img_to_unit is the identity for it.
         *
         * It was added to image_load alone at first, and the volumetric path kept walking n elements
         * through ndt_get's dtype switch -- which is this subsystem's most repeated bug in its
         * purest form. The measurement is what found it: a volumetric pad sat at 6.5x NumPy where
         * the planar one had just been brought to 2.2x, and the pad arithmetic is the same code. */
        if (a->dtype == NDT_FLOAT64 && t == IMG_REAL) {
            memcpy(out, a->data, sizeof(double) * n);
        } else {
            for (size_t i = 0; i < n; i++) {
                double re = 0.0, imv = 0.0;
                ndt_get(a->data, i, a->dtype, &re, &imv);
                if (imv != 0.0) { free(out); return false; }
                out[i] = img_to_unit(re, t);
            }
        }
    } else {
        size_t i = 0;
        for (size_t z = 0; z < dp; z++) {
            const Expr* sl = d->data.function.args[z];
            for (size_t y = 0; y < h; y++) {
                const Expr* row = sl->data.function.args[y];
                for (size_t x = 0; x < w; x++) {
                    const Expr* px = row->data.function.args[x];
                    for (size_t k = 0; k < c; k++) {
                        const Expr* v = (c == 1) ? px : px->data.function.args[k];
                        double re = 0.0, imv = 0.0;
                        if (!na_read_scalar(v, &re, &imv) || imv != 0.0) { free(out); return false; }
                        out[i++] = img_to_unit(re, t);
                    }
                }
            }
        }
    }
    if (width) *width = w;
    if (height) *height = h;
    if (depth) *depth = dp;
    if (channels) *channels = c;
    *buf = out;
    return true;
}

/* Nested Lists from a flat double buffer of any rank -- the fallback when packing declines.
 *
 * Distinct from nd_nest, which reads an NDArray buffer through a dtype and applies unit scaling.
 * This one takes plain doubles already in unit scale, which is what a filter produces. */
static Expr* dbuf_nest(const double* buf, const int64_t* dims, int rank, size_t offset) {
    size_t n = (size_t)dims[0];
    Expr** kids = malloc(sizeof(Expr*) * n);
    if (!kids) return NULL;
    bool ok = true;
    for (size_t i = 0; i < n; i++) kids[i] = NULL;
    if (rank == 1) {
        for (size_t i = 0; i < n && ok; i++) {
            kids[i] = expr_new_real(buf[offset + i]);
            if (!kids[i]) ok = false;
        }
    } else {
        size_t stride = 1;
        for (int r = 1; r < rank; r++) stride *= (size_t)dims[r];
        for (size_t i = 0; i < n && ok; i++) {
            kids[i] = dbuf_nest(buf, dims + 1, rank - 1, offset + i * stride);
            if (!kids[i]) ok = false;
        }
    }
    if (!ok) {
        for (size_t i = 0; i < n; i++) expr_free(kids[i]);
        free(kids);
        return NULL;
    }
    Expr* o = expr_new_function(expr_new_symbol(SYM_List), kids, n);
    free(kids);
    return o;
}

Expr* image3d_build_real(const double* buf, size_t width, size_t height, size_t depth,
                         size_t channels) {
    if (!buf || width == 0 || height == 0 || depth == 0 || channels == 0) return NULL;
    int64_t dims[4];
    int rank;
    if (channels == 1) { rank = 3; dims[0] = (int64_t)depth; dims[1] = (int64_t)height;
                         dims[2] = (int64_t)width; }
    else { rank = 4; dims[0] = (int64_t)depth; dims[1] = (int64_t)height;
           dims[2] = (int64_t)width; dims[3] = (int64_t)channels; }
    void* raw = NULL;
    Expr* nd = ndbuild_open(rank, dims, NDT_FLOAT64, &raw);
    if (nd && raw) {
        memcpy(raw, buf, sizeof(double) * depth * height * width * channels);
        /* Visible surface, for the reason image_build_real documents: a packed List inside a
         * resting container is materialised by eval.c's post-gate on every evaluation. */
        nd->data.ndarray.present_as = NDA_HEAD_NDARRAY;
        Expr* two[2];
        two[0] = nd;
        two[1] = expr_new_string("Real");
        if (!two[1]) { expr_free(nd); return NULL; }
        return expr_new_function(expr_new_symbol(SYM_Image3D), two, 2);
    }
    if (nd) expr_free(nd);

    /* NESTED FALLBACK, and its absence was a live bug.
     *
     * ndbuild_open declines an array under the packing threshold, so a small volume -- a 3-voxel
     * z-line, an 8-voxel cube -- got NULL here and the whole convolution DECLINED rather than
     * returning a nested result. The 2-D builder always had this fallback; the 3-D one was written
     * without it and only large volumes were tried, so it looked correct. Building the nested form
     * for the small case is what makes the two ranks behave alike. */
    Expr* out = dbuf_nest(buf, dims, rank, 0);
    if (!out) return NULL;
    Expr* two[2];
    two[0] = out;
    two[1] = expr_new_string("Real");
    if (!two[1]) { expr_free(out); return NULL; }
    return expr_new_function(expr_new_symbol(SYM_Image3D), two, 2);
}

/* Image3D[data] / Image3D[data, type] / Image3D[volume, type] -- same normalisation, inference,
 * coercion and conversion as Image. */
/* Image3D[{image1, image2, ...}] stacks 2-D images of one size, channel count and type into a
 * volume, image1 the first slice (audit Image3D#1). */
static Expr* img3_stack(const Expr* list) {
    if (list->type != EXPR_FUNCTION || list->data.function.head->type != EXPR_SYMBOL
        || list->data.function.head->data.symbol.name != SYM_List) return NULL;
    size_t n = list->data.function.arg_count;
    if (n == 0) return NULL;
    size_t w0 = 0, h0 = 0, c0 = 0; ImgType t0 = IMG_REAL;
    for (size_t i = 0; i < n; i++) {
        size_t w, h, c; ImgType t;
        if (!image_info(list->data.function.args[i], &w, &h, &c, &t)) return NULL;
        if (i == 0) { w0 = w; h0 = h; c0 = c; t0 = t; }
        else if (w != w0 || h != h0 || c != c0 || t != t0) return NULL;
    }
    Expr** sl = malloc(sizeof(Expr*) * n);
    if (!sl) return NULL;
    for (size_t i = 0; i < n; i++)
        sl[i] = expr_new_function(expr_new_symbol("ImageData"),
                    (Expr*[]){ expr_copy(list->data.function.args[i]), expr_new_string(img_type_name(t0)) }, 2);
    Expr* data = expr_new_function(expr_new_symbol(SYM_List), sl, n);
    free(sl);
    return expr_new_function(expr_new_symbol(SYM_Image3D), (Expr*[]){ data, expr_new_string(img_type_name(t0)) }, 2);
}

static Expr* builtin_image3d(Expr* res) {
    if (res->data.function.arg_count == 1) {
        Expr* st = img3_stack(res->data.function.args[0]);
        if (st) return st;
    }
    return img_construct(res, "Image3D", true);
}

static Expr* builtin_image3dq(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    bool q = image3d_info(res->data.function.args[0], NULL, NULL, NULL, NULL, NULL);
    return expr_new_symbol(q ? SYM_True : SYM_False);
}

void image_init(void) {
    symtab_add_builtin("Image3D", builtin_image3d);
    symtab_get_def("Image3D")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Image3D",
        "Image3D[data] is a volumetric image, normalising to Image3D[data, type]; Image3D[{img1, img2, ...}] "
        "stacks 2-D images as slices. The data is a "
        "depth x height x width array of voxels, or depth x height x width x channels for colour, "
        "so it is indexed data[[z, y, x]] with slices outermost. ImageDimensions reports "
        "{width, height, depth} -- FULLY REVERSED from that order, which is Mathematica's "
        "convention. Type inference and the accessors match Image: ImageQ is False for a volume "
        "(use Image3DQ), while ImageDimensions, ImageChannels, ImageType and ImageData all accept "
        "either rank.");

    symtab_add_builtin("Image3DQ", builtin_image3dq);
    symtab_get_def("Image3DQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Image3DQ",
        "Image3DQ[expr] gives True if expr is a valid volumetric image in canonical form. "
        "Malformed input to Image3D stays unevaluated, so this is how validity is tested.");

    symtab_set_packed_aware("Image3D");
    symtab_set_packed_aware("Image3DQ");
    /* The image heads are listed in src/pack.c's AWARE table, which is where
     * tools/check_packed_aware.py looks. Setting the flag here as well because pack_init() runs
     * before image_init() in core_init, and the table's effect must survive whatever order the
     * modules happen to initialise in. */
    symtab_set_packed_aware("Image");
    symtab_set_packed_aware("ImageData");
    symtab_set_packed_aware("ImageDimensions");
    symtab_set_packed_aware("ImageChannels");
    symtab_set_packed_aware("ImageType");
    symtab_set_packed_aware("ImageQ");
    symtab_add_builtin("Image", builtin_image);
    symtab_get_def("Image")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Image",
        "Image[data] is a raster image, normalising to the canonical Image[data, type]; presentation "
        "options (ColorSpace, Interleaving, ImageSize, ...) are accepted and dropped. "
        "The data is a rectangular height x width array of pixel values, or "
        "height x width x channels for a colour image, so it is indexed data[[y, x]] with "
        "rows running down the image -- note that ImageDimensions reports {width, height}, "
        "transposed relative to this. The type is inferred from the values: all-integer data "
        "in {0, 1} is \"Bit\", all-integer in 0..255 is \"Byte\", anything else is \"Real\". "
        "Image[data, type] states the type instead -- \"Bit\" (0 or 1), \"Byte\" (0..255), "
        "\"Bit16\" (0..65535) or \"Real\" (\"Real32\" and \"Real64\" are accepted as synonyms) -- "
        "and, as in Mathematica, COERCES the data to it: an integer type rounds each value to the "
        "nearest integer and clips it to the type's range, so Image[{{0, 300}}, \"Byte\"] stores "
        "{0, 255}; \"Real\" keeps any real value. Image[image, type] converts an image between "
        "types, preserving brightness. Data that is not a rectangular array of real numbers (ragged, "
        "non-numeric or complex) is left unevaluated.");

    symtab_add_builtin("ImageQ", builtin_imageq);
    symtab_get_def("ImageQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ImageQ",
        "ImageQ[expr] gives True if expr is a valid image in canonical form, and False "
        "otherwise. Malformed input to Image stays unevaluated, so ImageQ is how validity is "
        "tested.");

    symtab_add_builtin("ImageDimensions", builtin_imagedimensions);
    symtab_get_def("ImageDimensions")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ImageDimensions",
        "ImageDimensions[image] gives {width, height}. This is TRANSPOSED relative to "
        "ImageData, which returns a height x width array -- the same convention Mathematica "
        "uses.");

    symtab_add_builtin("ImageChannels", builtin_imagechannels);
    symtab_get_def("ImageChannels")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ImageChannels",
        "ImageChannels[image] gives the number of colour channels: 1 for a grey image, "
        "otherwise the length of each pixel's value list (3 for RGB, 4 with an alpha "
        "channel).");

    symtab_add_builtin("ImageType", builtin_imagetype);
    symtab_get_def("ImageType")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ImageType",
        "ImageType[image] gives the pixel type as \"Bit\", \"Byte\", \"Bit16\" or \"Real\". The type "
        "fixes the range of a stored value, which is what makes ImageData's scaling to the "
        "unit interval well defined.");

    symtab_add_builtin("ImageData", builtin_imagedata);
    symtab_get_def("ImageData")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ImageData",
        "ImageData[image] gives the pixel array as reals in [0, 1], scaling out the image's "
        "type -- a \"Byte\" 255 comes back as exactly 1.0. The array is height x width, or "
        "height x width x channels for a colour image, interleaved. "
        "ImageData[image, type] gives the stored values unscaled instead, where type must be "
        "the image's own type; converting between types is a separate operation with its own "
        "rounding, not something this does silently.");
}

/* ---- serialisation for the notebook ---------------------------------------- */

static const char B64[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

/* Standard base64 of `n` bytes into `out`, which must hold 4*((n+2)/3) + 1. */
static void b64_encode(const unsigned char* in, size_t n, char* out) {
    size_t o = 0;
    size_t i = 0;
    for (; i + 3 <= n; i += 3) {
        unsigned v = ((unsigned)in[i] << 16) | ((unsigned)in[i + 1] << 8) | in[i + 2];
        out[o++] = B64[(v >> 18) & 63];
        out[o++] = B64[(v >> 12) & 63];
        out[o++] = B64[(v >> 6) & 63];
        out[o++] = B64[v & 63];
    }
    if (i < n) {
        unsigned v = (unsigned)in[i] << 16;
        bool two = (i + 1 < n);
        if (two) v |= (unsigned)in[i + 1] << 8;
        out[o++] = B64[(v >> 18) & 63];
        out[o++] = B64[(v >> 12) & 63];
        out[o++] = two ? B64[(v >> 6) & 63] : '=';
        out[o++] = '=';
    }
    out[o] = '\0';
}

/* One unit-interval sample to a byte, clamped. A filter can leave values slightly outside [0, 1] --
 * a Laplacian goes negative, an unnormalised kernel can exceed one -- and a viewer must show
 * something rather than wrap around. */
static unsigned char to_byte(double v) {
    if (!(v > 0.0)) return 0;                 /* also catches NaN */
    if (v >= 1.0) return 255;
    return (unsigned char)(v * 255.0 + 0.5);
}


/* ------------------------------------------------------- volume face export
 *
 * A volume shown as one slice is a volume the reader cannot see. Mathematica draws an Image3D as a
 * shaded block whose visible faces carry the voxels on them, and that is a picture you can turn.
 *
 * WHAT TRAVELS. The six BOUNDARY FACES, not the volume: three of them are visible from any given
 * viewpoint, so six is everything a rotatable opaque block can ever show. For a 256^3 volume that
 * is 6 * 65536 samples instead of 16.7 million -- the difference between a payload and a transfer.
 * Internal structure is not sent because an opaque box cannot display it; a cutting plane or a
 * translucent rendering would need the volume, and would be a different feature.
 *
 * Each face is capped at FACE_MAX on a side by nearest-neighbour subsampling. Nearest rather than
 * averaging: these are the same voxels the 2-D display shows with `image-rendering: pixelated`, and
 * a smoothed face would disagree with the slice view of the same data.
 */
#define FACE_MAX 256

/* One face, as base64 RGBA plus its own dimensions. */
typedef struct { size_t w, h; char* b64; } FaceOut;

/* Build one face: an ALPHA-COMPOSITED PROJECTION THROUGH the volume along that face's axis,
 * from the near side inward -- not the boundary layer.
 *
 * WHY NOT THE BOUNDARY. The first version sent the outermost slice, on the reasoning that an opaque
 * box shows only its surface. It is a true statement about opaque boxes and it made the renderer
 * useless: a ball with clearance on every side has nothing but zeros on its boundary, so
 * `GaussianFilter[ball, 2]`, `Dilation[ball, 2]` and `MeanFilter[ball, 1]` all rendered as identical
 * BLACK hexagons. Three different results, three blank pictures, each of them "correct".
 *
 * So each face now carries what a viewer actually wants from a volume: what you see looking into it
 * from that side. Rays are composited front to back in the usual emission-absorption form,
 *
 *     C += v * a * T ;  A += a * T ;  T *= (1 - a)      with  a = v * K
 *
 * which makes a solid interior visible without saturating a noisy one -- the colour is a
 * transmittance-weighted average along the ray, so structure survives instead of collapsing to the
 * maximum. A maximum-intensity projection was the cheaper option and turns any noise field into a
 * flat white square.
 *
 * K is per-sample opacity, scaled by the ray length so the same shape reads the same in a 32-deep
 * volume and a 256-deep one: 4/len means a unit-valued path of a quarter of the volume's depth
 * reaches ~63% opacity. Accumulated alpha is the OUTPUT alpha, so empty space stays transparent and
 * a ball looks like a ball rather than filling its bounding box.
 */
static bool face_build(const double* buf, size_t w, size_t h, size_t d, size_t c,
                       int axis, bool far, FaceOut* out) {
    size_t su, sv, len;                /* face extent, and the ray length through the volume */
    if (axis == 2)      { su = w; sv = h; len = d; }
    else if (axis == 0) { su = d; sv = h; len = w; }
    else                { su = w; sv = d; len = h; }

    size_t step_u = (su + FACE_MAX - 1) / FACE_MAX;
    size_t step_v = (sv + FACE_MAX - 1) / FACE_MAX;
    if (step_u < 1) step_u = 1;
    if (step_v < 1) step_v = 1;
    size_t fu = (su + step_u - 1) / step_u;
    size_t fv = (sv + step_v - 1) / step_v;
    if (!fu || !fv || !len) return false;

    double kk = 4.0 / (double)len;
    if (kk > 1.0) kk = 1.0;

    unsigned char* rgba = (unsigned char*)malloc(fu * fv * 4);
    if (!rgba) return false;
    for (size_t j = 0; j < fv; j++) {
        for (size_t i = 0; i < fu; i++) {
            size_t u = i * step_u, v = j * step_v;
            double acc[3] = {0.0, 0.0, 0.0};
            double alpha = 0.0, trans = 1.0;
            for (size_t t = 0; t < len; t++) {
                /* Near side first: a face on the high-index side walks inward from the far end. */
                size_t tt = far ? len - 1 - t : t;
                size_t x, y, z;
                if (axis == 2)      { x = u; y = v; z = tt; }
                else if (axis == 0) { z = u; y = v; x = tt; }
                else                { x = u; z = v; y = tt; }

                const double* px = buf + ((z * h + y) * w + x) * c;
                double r, g, b, lum;
                if (c >= 3) { r = px[0]; g = px[1]; b = px[2]; }
                else        { r = g = b = px[0]; }
                lum = (r + g + b) / 3.0;
                /* An alpha channel in the data scales its own voxel's contribution. */
                if (c == 2)      lum *= px[1];
                else if (c == 4) lum *= px[3];

                {
                    double a = lum * kk;
                    if (a <= 0.0) continue;          /* empty space contributes nothing */
                    if (a > 1.0) a = 1.0;
                    acc[0] += r * a * trans;
                    acc[1] += g * a * trans;
                    acc[2] += b * a * trans;
                    alpha  += a * trans;
                    trans  *= (1.0 - a);
                    if (trans < 0.003) break;        /* saturated: the rest is invisible */
                }
            }
            {
                unsigned char* o = rgba + (j * fu + i) * 4;
                /* Un-premultiply: the canvas wants straight colour with alpha beside it. */
                double inv = alpha > 1e-9 ? 1.0 / alpha : 0.0;
                o[0] = to_byte(acc[0] * inv);
                o[1] = to_byte(acc[1] * inv);
                o[2] = to_byte(acc[2] * inv);
                o[3] = to_byte(alpha);
            }
        }
    }
    size_t n = fu * fv * 4;
    char* b64 = (char*)malloc(4 * ((n + 2) / 3) + 1);
    if (!b64) { free(rgba); return false; }
    b64_encode(rgba, n, b64);
    free(rgba);
    out->w = fu; out->h = fv; out->b64 = b64;
    return true;
}

char* image_to_json(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head
        || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* head = e->data.function.head->data.symbol.name;
    if (!head) return NULL;

    size_t w = 0, h = 0, d = 0, c = 0, slice = 0;
    double* buf = NULL;
    bool vol = false;
    if (head == SYM_Image) {
        if (!image_load((Expr*)e, &w, &h, &c, &buf)) return NULL;
    } else if (head == SYM_Image3D) {
        if (!image3d_load((Expr*)e, &w, &h, &d, &c, &buf)) return NULL;
        vol = true;
        slice = d / 2;
    } else {
        return NULL;
    }

    size_t npx = w * h;
    /* calloc, not malloc: the pixel loop below fills every byte, but GCC cannot relate its
       trip count (npx) to the npx*4 bytes b64_encode reads and flags a phantom uninitialized
       read (-Wmaybe-uninitialized) on the degenerate npx==0 path. Zero-init settles it and is
       correct for a 0-pixel image; the cost is negligible on this once-per-export path. */
    unsigned char* rgba = calloc(npx, 4);
    size_t b64len = 4 * ((npx * 4 + 2) / 3) + 1;
    char* b64 = malloc(b64len);
    if (!rgba || !b64) { free(buf); free(rgba); free(b64); return NULL; }

    const double* plane = vol ? (buf + slice * w * h * c) : buf;
    for (size_t i = 0; i < npx; i++) {
        const double* px = plane + i * c;
        unsigned char r, g, b;
        if (c >= 3) { r = to_byte(px[0]); g = to_byte(px[1]); b = to_byte(px[2]); }
        else        { r = g = b = to_byte(px[0]); }
        rgba[i * 4 + 0] = r;
        rgba[i * 4 + 1] = g;
        rgba[i * 4 + 2] = b;
        rgba[i * 4 + 3] = (c == 2 || c == 4) ? to_byte(px[c - 1]) : 255;
    }
    b64_encode(rgba, npx * 4, b64);
    free(rgba);
    /* `buf` is still needed for a volume: the faces are read from it below. Freed on every path
       out of the volume branch, and immediately here for a plain image. */
    double* vbuf = buf;
    if (!vol) { free(buf); vbuf = NULL; }

    size_t cap = b64len + 160;
    char* json = malloc(cap);
    if (!json) { free(b64); return NULL; }
    if (vol) {
        /* The six boundary faces travel with the volume so the front end can draw a block the
         * reader can turn. The middle slice stays in `data` as well: it is what a 2-D-only
         * consumer can still show, and it costs one plane. */
        static const struct { const char* name; int axis; bool far; } FACES[6] = {
            { "front", 2, false }, { "back", 2, true },
            { "left",  0, false }, { "right", 0, true },
            { "top",   1, false }, { "bottom", 1, true },
        };
        FaceOut fo[6];
        size_t total = 0, i;
        bool ok = true;
        for (i = 0; i < 6; i++) { fo[i].b64 = NULL; fo[i].w = fo[i].h = 0; }
        for (i = 0; i < 6 && ok; i++)
            ok = face_build(vbuf, w, h, d, c, FACES[i].axis, FACES[i].far, &fo[i]);
        for (i = 0; i < 6; i++) if (fo[i].b64) total += strlen(fo[i].b64) + 64;

        if (ok) {
            char* j2 = (char*)malloc(cap + total + 256);
            if (j2) {
                int off = snprintf(j2, cap + total + 256,
                    "{\"w\":%zu,\"h\":%zu,\"channels\":%zu,\"depth\":%zu,\"slice\":%zu,"
                    "\"kind\":\"volume\",\"faces\":{", w, h, c, d, slice + 1);
                for (i = 0; i < 6; i++)
                    off += snprintf(j2 + off, cap + total + 256 - (size_t)off,
                                    "%s\"%s\":{\"w\":%zu,\"h\":%zu,\"data\":\"%s\"}",
                                    i ? "," : "", FACES[i].name, fo[i].w, fo[i].h, fo[i].b64);
                snprintf(j2 + off, cap + total + 256 - (size_t)off, "},\"data\":\"%s\"}", b64);
                for (i = 0; i < 6; i++) free(fo[i].b64);
                free(b64);
                free(json);
                free(vbuf);
                return j2;
            }
        }
        for (i = 0; i < 6; i++) free(fo[i].b64);
        /* Faces could not be built: fall back to the slice-only payload rather than failing, so a
         * volume still shows something. */
        snprintf(json, cap,
                 "{\"w\":%zu,\"h\":%zu,\"channels\":%zu,\"depth\":%zu,\"slice\":%zu,\"data\":\"%s\"}",
                 w, h, c, d, slice + 1, b64);
    } else
        snprintf(json, cap, "{\"w\":%zu,\"h\":%zu,\"channels\":%zu,\"data\":\"%s\"}", w, h, c, b64);
    free(b64);
    free(vbuf);
    return json;
}

bool image_real_value(const Expr* e, double* out) {
    if (!e) return false;
    if (numeric_machine_value(e, out)) return isfinite(*out);
    double re = 0.0, im = 0.0;
    if (e->type != EXPR_FUNCTION && e->type != EXPR_SYMBOL) {
        if (na_read_scalar(e, &re, &im) && im == 0.0 && isfinite(re)) { *out = re; return true; }
        return false;
    }
    if (!expr_is_numeric_quantity(e)) return false;     /* Pi and E are symbols */
    Expr* n = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                                              (Expr*[]){ expr_copy((Expr*)e) }, 1));
    bool ok = na_read_scalar(n, &re, &im) && im == 0.0 && isfinite(re);
    expr_free(n);
    if (ok) *out = re;
    return ok;
}

/* A message naming one offending argument, through the message funnel (so Quiet and Check see it). */
void image_message(const char* head, const char* tag, const char* fmt, const Expr* e) {
    char* s = e ? expr_to_string((Expr*)e) : NULL;
    mth_message(head, tag, fmt, s ? s : "");
    free(s);
}
