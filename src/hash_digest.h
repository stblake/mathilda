/* hash_digest.h -- byte-string digests for Hash[s, "type", format].
 *
 * Self-contained, portable C99 implementations of MD5 (RFC 1321), SHA-1 and
 * the SHA-2 family (FIPS 180-4), SHA-3 and Keccak (FIPS 202), CRC-32 (the
 * zlib polynomial) and Adler-32. No platform crypto library is linked: the
 * values are the standard test-vector values on every build. */
#ifndef HASH_DIGEST_H
#define HASH_DIGEST_H

#include <stddef.h>
#include <stdint.h>

#define HASH_DIGEST_MAX 64            /* SHA-512: the longest digest, in bytes */

/* Digest `n` bytes of `data` with the named algorithm into `out` (at least
 * HASH_DIGEST_MAX bytes). Returns the digest length in bytes, or
 *    0  when `type` names no algorithm the reference knows (Hash::invhash),
 *   -1  when it names one implemented there but not here (MD2, MD4,
 *       RIPEMD160, RIPEMD160SHA256): the call stays unevaluated, silently.
 * Names: "MD5", "SHA" (SHA-1), "SHA224", "SHA256", "SHA384", "SHA512",
 * "SHA256SHA256", "SHA3-224", "SHA3-256", "SHA3-384", "SHA3-512",
 * "Keccak224", "Keccak256", "Keccak384", "Keccak512", "CRC32", "Adler32". */
int hash_digest(const char* type, const uint8_t* data, size_t n, uint8_t* out);

#endif /* HASH_DIGEST_H */
