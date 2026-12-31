#ifndef FILES_H
#define FILES_H

#include "expr.h"

/* Filesystem predicates and path-string utilities.
 *
 *   FileExistsQ["name"]    True if a filesystem object named "name"
 *                          exists (file, directory, symlink, FIFO,
 *                          socket, device, ...).  False otherwise.
 *                          Interpreted relative to the current working
 *                          directory; $Path is not searched.
 *
 *   FileSize["name"]       The size of the file "name", in bytes, as an
 *                          integer (not a Quantity).  Symbolic links are
 *                          followed to their target.  Interpreted relative
 *                          to the current working directory; $Path is not
 *                          searched.  Returns $Failed and prints a
 *                          FileSize::nffil message if the file cannot be
 *                          found.
 *
 *   FileExtension["name"]  The substring after the last `.` in the
 *                          file-name component of "name", excluding
 *                          the dot.  "" when there is no extension,
 *                          when the name ends with `.`, when the name
 *                          is a pure directory (ends with `/`), or
 *                          when the leading dots are leading (".foo"
 *                          has no extension; "a.b.c" has extension
 *                          "c").  Pure string manipulation; no
 *                          filesystem access.
 *
 *   FileBaseName["name"]   The file-name component of "name" with
 *                          its final extension (if any) removed.
 *                          Mirrors FileExtension's notion of what
 *                          counts as an extension.  Pure string
 *                          manipulation; no filesystem access.
 *
 *   FilePrint["name"]      Prints the raw textual contents of "name"
 *   FilePrint["name", n]   to stdout.  With a positive integer second
 *   FilePrint["name", -n]  argument prints the first n lines; with a
 *   FilePrint["name",      negative integer prints the last |n|.  A
 *       m;;n]              Span argument selects a half-open line
 *   FilePrint["name",      range (1-based, inclusive) with optional
 *       m;;n;;s]           signed step `s`.  Returns Null on success
 *                          and $Failed if the file cannot be opened.
 *
 *   FileNameJoin[{...}]    Joins path components into a single file name
 *   FileNameJoin["name"]   suitable for the current operating system, or
 *                          canonicalizes a lone name.  An empty leading
 *                          component yields an absolute path.  Accepts an
 *                          OperatingSystem->"Windows"|"MacOSX"|"Unix"
 *                          option to select the separator convention.
 *                          Pure string manipulation; no filesystem access.
 *
 *   FileNameSplit["name"]  Splits "name" into a List of path components —
 *                          the structural inverse of FileNameJoin.  A
 *                          leading separator yields a leading "" part
 *                          (absolute path); trailing/duplicate separators
 *                          are dropped.  On Windows a leading \\host\share
 *                          UNC prefix is kept as a single part.  Accepts the
 *                          same OperatingSystem->"..." option.  Pure string
 *                          manipulation; no filesystem access.
 */

void files_init(void);

Expr* builtin_fileexistsq(Expr* res);
Expr* builtin_filesize(Expr* res);
Expr* builtin_fileextension(Expr* res);
Expr* builtin_filebasename(Expr* res);
Expr* builtin_fileprint(Expr* res);
Expr* builtin_filenamejoin(Expr* res);
Expr* builtin_filenamesplit(Expr* res);

/* DirectoryName["name"] / DirectoryName["name", n] -- directory portion of a
 * path, as a pure string operation ("/a/b/c.txt" -> "/a/b/"). */
Expr* builtin_directoryname(Expr* res);

/* FileNames[forms, dirs, n] -- names of the files matching forms in dirs,
 * searched to depth n; directories count as entries. */
Expr* builtin_filenames(Expr* res);

/* Directory[] / SetDirectory["dir"] / ResetDirectory[] / DirectoryStack[] --
 * the working directory and the stack SetDirectory pushes onto. */
Expr* builtin_directory(Expr* res);
Expr* builtin_setdirectory(Expr* res);
Expr* builtin_resetdirectory(Expr* res);
Expr* builtin_directorystack(Expr* res);
Expr* builtin_environment(Expr* res);
Expr* builtin_directoryq(Expr* res);

/* Text-file helpers shared with Import (src/imageio.c) and ReadString (src/io/read.c). */
size_t files_crlf_normalize(char* buf, size_t len);
/* Whole file, bytes untouched (ReadString, Import "String"); caller frees. */
char* files_slurp_raw(const char* path, size_t* len);
char* files_slurp_text(const char* path, size_t* len);
/* Rewrite the 0 bytes of buf[0, *len) as C0 80, a String's U+0000; consumes buf
 * and returns the (possibly new) NUL-terminated buffer. */
char* files_hold_nuls(char* buf, size_t* len);
/* The path a String or File["s"] names, a leading `~` expanded (malloc'd);
 * NULL for any other expression. */
char* file_arg_path(const Expr* a);
Expr* files_import_text(const char* path, const char* fmt);
/* The value of $TemporaryDirectory at startup, from the environment (malloc'd,
 * no trailing separator); NULL when out of memory. */
char* files_tempdir_from_env(void);
/* Export[path, e, fmt] for fmt "Text"/"String"/"Lines": the file name, or
 * $Failed (with a message) when it cannot be written; NULL for any other fmt. */
Expr* files_export_text(const char* path, const Expr* e, const char* fmt);
Expr* builtin_parentdirectory(Expr* res);
Expr* builtin_filenametake(Expr* res);
Expr* builtin_absolutefilename(Expr* res);
Expr* builtin_filetype(Expr* res);
Expr* builtin_tofilename(Expr* res);
Expr* builtin_deletefile(Expr* res);

/* The values of $BaseDirectory and $UserBaseDirectory, from the environment and
 * the platform defaults; usable before core_init().  The user directory is NULL
 * when there is no home directory.  Caller frees. */
char* mathilda_base_directory(void);
char* mathilda_user_base_directory(void);

/* Create whatever is missing of the tree under a base directory:
 *   <base>/Applications/  <base>/Autoload/  <base>/Kernel/init.m
 * Existing files are left untouched.  Returns false, silently, when part of it
 * could not be created (a system directory without administrator rights). */
bool mathilda_create_base_tree(const char* base);

/* <base>/Applications.  Caller frees. */
char* mathilda_applications_directory(const char* base);

/* <base>/Kernel/init.m.  Caller frees. */
char* mathilda_init_file(const char* base);

/* <base>/Kernel/settings.m (settings.c).  Caller frees. */
char* mathilda_settings_file(const char* base);

#endif /* FILES_H */
