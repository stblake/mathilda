/* signal_compile_rows.h — the signal heads' rows of the A_NDFNV table.
 *
 * Included INSIDE the ND_FNVS initialiser in src/compile/compile_ndfnv.c (with
 * SIGNAL_NDFNV_ROWS defined), so the signal subsystem owns its Compile[]
 * lowering next to its delegates instead of growing the compiler's own
 * table. One row per call shape; see NdFnVSpec in compile_internal.h for the
 * `sig` letters. Every delegate is declared in signal_internal.h, borrows the
 * rebuilt call, and returns a fresh NDArray of the promised dtype or declines.
 */
#ifdef SIGNAL_NDFNV_ROWS
#endif
