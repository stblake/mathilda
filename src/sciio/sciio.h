/* sciio.h -- Import / Export of scientific array formats: HDF5, netCDF,
 * GRIB, Parquet and Matrix Market; and Import of CSV, TSV and XLSX tables.
 * See docs/design/scientific_io.md.
 *
 * The Import and Export builtins (src/imageio.c) ask these first. Each takes
 * the whole call (borrowed) and returns either the answer -- the imported
 * value, the exported file name, or $Failed after a message -- or NULL when
 * the call does not name one of these formats (by explicit format name or by
 * file extension), in which case Import/Export carries on with the image,
 * graphics and text formats exactly as before.
 */
#ifndef MATHILDA_SCIIO_H
#define MATHILDA_SCIIO_H

#include "expr.h"

Expr* sciio_import(const Expr* call);
Expr* sciio_export(const Expr* call);

/* The format names these add to $ImportFormats / $ExportFormats, NULL-terminated. */
extern const char* const sciio_format_names[];

/* Registers nothing of its own (Import/Export are imageio.c's); kept for the
 * library handles that need process-wide setup (HDF5's error printing is
 * switched off so libhdf5 never writes to stderr behind the message funnel). */
void sciio_init(void);

#endif
