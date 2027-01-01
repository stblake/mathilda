/* atomicfile.h -- replacing a file all at once or not at all.
 *
 * A writer that fails halfway (a full disk, an interrupt, a value it refuses)
 * must leave an existing file as it was and never leave a short one that reads
 * as valid. So it writes a temporary file beside the target and renames it
 * over the target once the whole file is written:
 *
 *     AtomicFile a;
 *     switch (atomic_file_begin(&a, path)) { ... }
 *     ... write a.tmp, close it ...
 *     ok = atomic_file_end(&a, wrote_everything);
 *
 * The target is resolved through symbolic links (the link stays a link to the
 * rewritten file), an existing target that is not writable is refused (a
 * rename would replace a read-only file), and the new file keeps the old one's
 * permission bits. Used by Export for every format written in src/sciio/, and
 * by DumpSave.
 */
#ifndef MATHILDA_ATOMICFILE_H
#define MATHILDA_ATOMICFILE_H

#include <stdbool.h>

typedef struct {
    char* target;     /* the file to replace, symbolic links resolved */
    char* tmp;        /* the file to write, in the same directory */
    bool  existed;
    unsigned mode;    /* permission bits of the existing target */
} AtomicFile;

typedef enum { ATOMIC_OK = 0, ATOMIC_DENIED, ATOMIC_NOMEM } AtomicStatus;

/* Choose the temporary name. Nothing is created yet. On failure there is
 * nothing to end. */
AtomicStatus atomic_file_begin(AtomicFile* a, const char* path);
/* With `commit`, rename the temporary file over the target; without, or when
 * the rename fails, remove it. Releases `a`. True when the target is the new
 * file. */
bool atomic_file_end(AtomicFile* a, bool commit);

#endif
