/* urlfetch.h -- downloads for Import (ImportString never fetches), and the private
 * temporary files both read from.
 *
 * The transfer is made by the `curl` program, started directly (no shell).
 * It is part of macOS and of Windows 10 and later and is packaged by every
 * Linux distribution, uses the system's own certificates and proxy settings,
 * and costs the build no dependency. */
#ifndef MATHILDA_IO_URLFETCH_H
#define MATHILDA_IO_URLFETCH_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

/* Does s start with http://, https://, ftp:// or ftps:// (any case)? */
bool url_has_scheme(const char* s);

/* url_has_scheme, and s holds no white space: the whole string is one URL. */
bool url_is_url(const char* s);

/* Is the value of $AllowInternet True? url_fetch refuses every URL while it is
 * anything else. A new feature that opens a connection must go through
 * url_fetch or ask this itself. */
bool url_internet_allowed(void);

/* Give $AllowInternet its default, True. */
void urlfetch_init(void);

/* Download url into a new temporary file named after the last part of the
 * URL's path, so its extension still tells the format. Returns the path, to be
 * given to temp_file_release. On failure returns NULL and sets *value to the
 * caller's result: $Failed after a message, or $Aborted. */
char* url_fetch(const char* url, Expr** value);

/* The path of a file `name` (which does not exist yet) in a new private
 * directory; NULL when that cannot be created. temp_file_release deletes both
 * and frees the path. Files still held when the program exits are deleted
 * then (Quit[] or a timeout inside an imported package skips the release). */
char* temp_file_new(const char* name);
void  temp_file_release(char* path);

#endif
