/* sciio_zip.h -- read-only access to the members of a ZIP archive held in
 * memory (the container of .xlsx). The implementation is the vendored miniz.
 */
#ifndef MATHILDA_SCIIO_ZIP_H
#define MATHILDA_SCIIO_ZIP_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct SioZip SioZip;

/* Open the archive in data[0..len) (borrowed; must outlive the handle). NULL
 * when it is not a readable ZIP archive. */
SioZip* sio_zip_open(const void* data, size_t len);
void sio_zip_close(SioZip* z);

typedef enum { SIO_ZIP_OK = 0, SIO_ZIP_ABSENT, SIO_ZIP_BAD, SIO_ZIP_NOMEM } SioZipStatus;

/* Unpack the member `name` (compared without regard to case, as the Office
 * packaging rules ask) into a malloc'd buffer with one trailing NUL not counted
 * in *len. The size the archive declares is checked against what its
 * compressed bytes could possibly expand to before anything is allocated, and
 * the checksum after unpacking. SIO_ZIP_NOMEM: General::nomem was emitted. */
SioZipStatus sio_zip_read(SioZip* z, const char* name, char** out, int64_t* len);

#endif
