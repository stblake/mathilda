/* sciio_zip.c -- ZIP members through the vendored miniz (src/external/miniz).
 *
 * This is the single point of inclusion of miniz.c. Only the in-memory reading
 * half is compiled, and the zlib-compatible names are left out, so nothing in
 * it collides with a zlib linked for another format.
 */
#define MINIZ_NO_STDIO
#define MINIZ_NO_TIME
#define MINIZ_NO_DEFLATE_APIS
#define MINIZ_NO_ARCHIVE_WRITING_APIS
#define MINIZ_NO_ZLIB_COMPATIBLE_NAMES

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wunused-variable"
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wpedantic"
#endif
#include "../external/miniz/miniz.c"
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

#include "sciio_zip.h"
#include "sciio_internal.h"

#include <stdlib.h>
#include <string.h>

struct SioZip { mz_zip_archive ar; };

SioZip* sio_zip_open(const void* data, size_t len)
{
    SioZip* z = (SioZip*)calloc(1, sizeof *z);
    if (!z) return NULL;
    if (!mz_zip_reader_init_mem(&z->ar, data, len, 0)) { free(z); return NULL; }
    return z;
}

void sio_zip_close(SioZip* z)
{
    if (!z) return;
    mz_zip_reader_end(&z->ar);
    free(z);
}

SioZipStatus sio_zip_read(SioZip* z, const char* name, char** out, int64_t* len)
{
    mz_zip_archive_file_stat st;
    int idx = mz_zip_reader_locate_file(&z->ar, name, NULL, 0);
    bool nomem = false;
    char* buf;
    *out = NULL;
    *len = 0;
    if (idx < 0) return SIO_ZIP_ABSENT;
    if (!mz_zip_reader_file_stat(&z->ar, (mz_uint)idx, &st) || !st.m_is_supported || st.m_is_encrypted)
        return SIO_ZIP_BAD;
    /* Deflate expands at most 1032 : 1, so a larger declared size is a lie. */
    if (st.m_uncomp_size / 1032 > st.m_comp_size + 1) return SIO_ZIP_BAD;
    buf = (char*)sio_buf_alloc_lazy((int64_t)st.m_uncomp_size + 1, 1, &nomem);
    if (!buf) return SIO_ZIP_NOMEM;
    if (!mz_zip_reader_extract_to_mem(&z->ar, (mz_uint)idx, buf, (size_t)st.m_uncomp_size, 0)) {
        free(buf);
        return SIO_ZIP_BAD;
    }
    buf[st.m_uncomp_size] = '\0';
    *out = buf;
    *len = (int64_t)st.m_uncomp_size;
    return SIO_ZIP_OK;
}
