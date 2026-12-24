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
    /* Rate changes. Downsample / Upsample keep the element type (an int64
     * array stays exact); the numeric resamplers widen to Real. */
    { "Downsample",       "vi",   builtin_downsample,         'S', 0, 0, 0 },
    { "Downsample",       "vii",  builtin_downsample,         'S', 0, 0, 0 },
    { "Downsample",       "vk",   builtin_downsample,         'S', 0, 0, 0 },
    { "Downsample",       "vkk",  builtin_downsample,         'S', 0, 0, 0 },
    { "Upsample",         "vi",   builtin_upsample,           'S', 0, 0, 0 },
    { "Upsample",         "vii",  builtin_upsample,           'S', 0, 0, 0 },
    { "Upsample",         "vk",   builtin_upsample,           'S', 0, 0, 0 },
    { "Upsample",         "vkk",  builtin_upsample,           'S', 0, 0, 0 },
    { "PolyphaseFilter",  "avk",  builtin_polyphase_filter,   'W', 0, 1, 0 },
    { "RationalResample", "vk",   builtin_rational_resample,  'W', 0, 0, 0 },
    { "FourierResample",  "vi",   builtin_fourier_resample,   'W', 0, 0, 0 },
    { "WienerFilter",     "vi",   builtin_wiener_filter,      'W', 0, 0, NDF_INT | NDF_REAL },
    { "WienerFilter",     "vir",  builtin_wiener_filter,      'W', 0, 0, NDF_INT | NDF_REAL },
#endif
