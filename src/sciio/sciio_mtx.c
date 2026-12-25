/* Placeholder entry points for the mtx format: the implementation lands in
 * the next commit. */
#include "sciio_internal.h"
const char* const sio_mtx_elements[] = { NULL };
Expr* sio_mtx_import(const SioRequest* rq) { return sio_nolib(rq, "the mtx reader"); }
Expr* sio_mtx_export(const SioRequest* rq) { return sio_nolib(rq, "the mtx writer"); }
