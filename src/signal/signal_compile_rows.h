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
    /* RecurrenceFilter[{a, b}, x], with initial outputs and/or a Padding rule.
     * Rank 1 or 2 data (a matrix is filtered along both levels); complex when
     * any operand is ('W': an all-integer call widens to Real). A complex
     * Padding constant over real operands makes the interpreter's answer
     * complex, which the VM's dtype check turns into a decline. */
    { "RecurrenceFilter", "Pv",   builtin_recurrence_filter, 'W', 0, 1, 0 },
    { "RecurrenceFilter", "Pva",  builtin_recurrence_filter, 'W', 0, 1, 0 },
    { "RecurrenceFilter", "Pvk",  builtin_recurrence_filter, 'W', 0, 1, 0 },
    { "RecurrenceFilter", "Pvak", builtin_recurrence_filter, 'W', 0, 1, 0 },
    /* ZeroPhaseFilter[{a, b}, x] with up to three option rules. */
    { "ZeroPhaseFilter", "Pv",    builtin_zero_phase_filter, 'W', 0, 1, 0 },
    { "ZeroPhaseFilter", "Pvk",   builtin_zero_phase_filter, 'W', 0, 1, 0 },
    { "ZeroPhaseFilter", "Pvkk",  builtin_zero_phase_filter, 'W', 0, 1, 0 },
    { "ZeroPhaseFilter", "Pvkkk", builtin_zero_phase_filter, 'W', 0, 1, 0 },
#endif
