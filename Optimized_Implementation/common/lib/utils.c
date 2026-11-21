/**
 *
 * Reference ISO-C11 Implementation of LESS.
 *
 * @version 1.1 (March 2023)
 *
 * @author Alessandro Barenghi <alessandro.barenghi@polimi.it>
 * @author Gerardo Pelosi <gerardo.pelosi@polimi.it>
 *
 * This code is hereby placed in the public domain.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHORS ''AS IS'' AND ANY EXPRESS
 * OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHORS OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
 * BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
 * WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE
 * OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE,
 * EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 *
 **/

#include "utils.h"
#include "rng.h"

#include <string.h>

/// swaps a and b if
void cswap(uintptr_t *a,
           uintptr_t *b,
           const uintptr_t mask) {
    *a ^= (mask & *b);
    *b ^= (mask & *a);
    *a ^= (mask & *b);
}

/// Bytes of XOF output consumed per key in merge_exchange
#define MERGE_EXCHANGE_KEY_BYTES 4

/// Batcher merge-exchange sorting network
///
/// \param keys[in/out]: sort keys
/// \param payload[in/out]: carried along by the same swaps
/// \param n[in]: number of elements, n <= N
void merge_exchange_network(uint32_t *keys,
                            uint16_t *payload,
                            const uint32_t n) {
    if (n < 2) { return; }

    uint32_t t = 1;
    while (t < n - t) t += t;

    for (uint32_t p = t; p > 0; p >>= 1) {
        uint32_t q = t << 1u;
        uint32_t r = 0;
        uint32_t d = p;
        do {
            q >>= 1;
            for (uint32_t i = 0; i < (n - d); i++) {
                if ((i & p) == r) {
                    const uint32_t ka = keys[i];
                    const uint32_t kb = keys[i + d];

                    const uint64_t borrow = (uint64_t)kb - (uint64_t)ka;
                    const uint32_t mask = (uint32_t)0 - (uint32_t)(borrow >> 63);

                    const uint32_t kdiff = (ka ^ kb) & mask;
                    keys[i]     = ka ^ kdiff;
                    keys[i + d] = kb ^ kdiff;

                    const uint16_t va = payload[i];
                    const uint16_t vb = payload[i + d];
                    const uint16_t vdiff = (uint16_t)((va ^ vb) & (uint16_t)mask);
                    payload[i]     = (uint16_t)(va ^ vdiff);
                    payload[i + d] = (uint16_t)(vb ^ vdiff);
                }
            }
            d = q - p;
            r = p;
        } while (q != p);
    }
}

/// Uniform permutation sampling by sorting random keys through Batcher's
/// merge-exchange network:
///
///   - draw n uniform 32-bit keys
///   - reject and redraw if any two are equal
///   - sort (key, payload) pairs; the sort permutation is the output
///
/// Randomness consumed: MERGE_EXCHANGE_KEY_BYTES*n bytes per attempt.
/// \param P[in/out]: permutation to shuffle
/// \param n[in]: number of elements, n <= N
/// \param state[in/out]: initialised prng state
void merge_exchange(uint16_t *P,
                    const uint32_t n,
                    SHAKE_STATE_STRUCT *state) {
    uint32_t keys[N];
    uint16_t original[N];
    uint8_t raw[N * MERGE_EXCHANGE_KEY_BYTES];

    if (n < 2) { return; }

    // Kept so a rejected attempt restarts from the caller's input
    memcpy(original, P, (size_t)n * sizeof(uint16_t));

    while (1) {
        csprng_randombytes(raw, (size_t)n * MERGE_EXCHANGE_KEY_BYTES, state);
        for (uint32_t i = 0; i < n; i++) {
            const uint8_t *b = raw + (size_t)i * MERGE_EXCHANGE_KEY_BYTES;
            keys[i] = (uint32_t)b[0]
                    | ((uint32_t)b[1] << 8)
                    | ((uint32_t)b[2] << 16)
                    | ((uint32_t)b[3] << 24);
        }

        memcpy(P, original, (size_t)n * sizeof(uint16_t));
        merge_exchange_network(keys, P, n);

        // Succeeds if no repeated keys are found
        uint32_t dup = 0;
        for (uint32_t i = 0; i + 1 < n; i++) {
            dup |= (uint32_t)(keys[i] == keys[i + 1]);
        }
        if (dup == 0) { return; }
    }
}

#if defined(USE_AVX2) || defined(USE_AVX512)
#include <immintrin.h>
/// taken from kyber
/// Description: Compare two arrays for equality in constant time.
/// Arguments:   const uint8_t *a: pointer to first byte array
///              const uint8_t *b: pointer to second byte array
///              size_t len: length of the byte arrays
///
/// Returns 0 if the byte arrays are equal, 1 otherwise
int verify(const uint8_t *a,
           const uint8_t *b,
           size_t len) {
    size_t i;
    uint64_t r;
    __m256i f, g, h;

    h = _mm256_setzero_si256();
    for(i=0;i<len/32;i++) {
        f = _mm256_loadu_si256((__m256i *)&a[32*i]);
        g = _mm256_loadu_si256((__m256i *)&b[32*i]);
        f = _mm256_xor_si256(f,g);
        h = _mm256_or_si256(h,f);
    }
    r = 1u - (uint32_t)_mm256_testz_si256(h,h);

    a += 32*i;
    b += 32*i;
    len -= 32*i;

    for(i=0;i<len;i++) {
        r |= a[i] ^ b[i];
    }

    r = (-r) >> 63;
    return r;
}
#else
/// Compare two arrays for equality in constant time.
/// taken from the kyber impl.
/// \param a[in]: pointer to the first byte array
/// \param b[in]: pointer to the second byte array
/// \param len[in]: length of the byte array
/// \returns 0 if the byte arrays are equal, 1 otherwise
int verify(const uint8_t *a,
           const uint8_t *b,
           const size_t len) {
    uint8_t r = 0;

    for(size_t i=0;i<len;i++) {
        r |= a[i] ^ b[i];
    }

    return (-(uint64_t)r) >> 63;
}
#endif

#define MAX_KEYPAIR_INDEX (NUM_KEYPAIRS-1)
#define KEYPAIR_INDEX_MASK ( ((uint16_t)1 << BITS_TO_REPRESENT(MAX_KEYPAIR_INDEX)) -1 )
/* bitmask for rejection sampling of the position */
#define  POSITION_MASK (( (uint16_t)1 << BITS_TO_REPRESENT(T-1))-1)

/* Expands a digest expanding it into a fixed weight string with elements in
 * Z_{NUM_KEYPAIRS}. */
void SampleChallenge(uint8_t fixed_weight_string[T],
                     const uint8_t digest[HASH_DIGEST_LENGTH]) {
    SHAKE_STATE_STRUCT shake_state;
    initialize_csprng(&shake_state,
                      (const unsigned char *) digest,
                      HASH_DIGEST_LENGTH);

    uint64_t rnd_buf;
    uint32_t c = 0;
    for (uint32_t i = 0; i < T-W; i++) {
        fixed_weight_string[i] = 0;
    }

    if (NUM_KEYPAIRS != 2) {
        for (uint32_t i = T-W; i < T; i++) {
            uint8_t value;
            do {
                if (c == 0) {
                    csprng_randombytes((unsigned char *) &rnd_buf,
                                     sizeof(uint64_t),
                                     &shake_state);
                    c = 64u / BITS_TO_REPRESENT(MAX_KEYPAIR_INDEX);
                }

                value = rnd_buf & (KEYPAIR_INDEX_MASK);
                rnd_buf >>= BITS_TO_REPRESENT(MAX_KEYPAIR_INDEX);
                c -= 1;
            } while (value >= (NUM_KEYPAIRS-1));
            fixed_weight_string[i] = value + 1;
        }
    } else {
        for (uint32_t i = T-W; i < T; i++) {
            fixed_weight_string[i] = 1;
        }
    }

    for (uint32_t p = T - W; p < T; p++) {
        POSITION_T pos;
        do {
            if (c == 0) {
                csprng_randombytes((unsigned char *) &rnd_buf,
                                   sizeof(uint64_t),
                                   &shake_state);
                c = 64u / BITS_TO_REPRESENT(T-1);
            }
            pos = rnd_buf & (POSITION_MASK);
            rnd_buf >>= BITS_TO_REPRESENT(T-1);
            c -= 1;
        } while (pos > p);
        const uint8_t tmp = fixed_weight_string[p];
        fixed_weight_string[p] = fixed_weight_string[pos];
        fixed_weight_string[pos] = tmp;
    }
}

