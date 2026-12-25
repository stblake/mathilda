# $CacheBaseDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$CacheBaseDirectory`**

gives the per-user directory for cached data: ~/Library/Caches/Mathilda on macOS, $XDG\_CACHE\_HOME/Mathilda (else ~/.cache/Mathilda) on Unix, %LOCALAPPDATA%\Mathilda on Windows. The MATHILDA\_CACHE environment variable overrides it.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)
