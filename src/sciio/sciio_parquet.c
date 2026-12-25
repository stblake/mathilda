/* Placeholder entry points for the parquet format: the implementation lands in
 * the next commit. */
#include "sciio_internal.h"
const char* const sio_parquet_elements[] = { NULL };
Expr* sio_parquet_import(const SioRequest* rq) { return sio_nolib(rq, "the parquet reader"); }
Expr* sio_parquet_export(const SioRequest* rq) { return sio_nolib(rq, "the parquet writer"); }
