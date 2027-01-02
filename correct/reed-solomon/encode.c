#include "encode.h"

ssize_t correct_reed_solomon_encode(correct_reed_solomon *rs, const uint8_t *msg, size_t msg_length, uint8_t *encoded) {
    if (msg_length > rs->message_length) {
        return -1;
    }

    if (rs->min_distance == 32 && rs->gen_mul64) {
        uint64_t p0 = 0;
        uint64_t p1 = 0;
        uint64_t p2 = 0;
        uint64_t p3 = 0;
        const uint64_t *gen_mul64 = rs->gen_mul64;

        for (size_t i = 0; i < msg_length; i++) {
            uint8_t fb = (uint8_t)(msg[i] ^ (uint8_t)p0);
            const uint64_t *row = gen_mul64 + ((size_t)fb << 2);
            p0 = ((p0 >> 8) | (p1 << 56)) ^ row[0];
            p1 = ((p1 >> 8) | (p2 << 56)) ^ row[1];
            p2 = ((p2 >> 8) | (p3 << 56)) ^ row[2];
            p3 = (p3 >> 8) ^ row[3];
        }

        if (encoded != msg && msg_length > 0) {
            memmove(encoded, msg, msg_length);
        }

        uint8_t *parity = encoded + msg_length;
        for (unsigned int k = 0; k < 8; k++) {
            unsigned int sh = k * 8;
            parity[k] = (uint8_t)(p0 >> sh);
            parity[8 + k] = (uint8_t)(p1 >> sh);
            parity[16 + k] = (uint8_t)(p2 >> sh);
            parity[24 + k] = (uint8_t)(p3 >> sh);
        }

        return rs->block_length;
    }

    if (rs->min_distance > 0 && rs->gen_mul) {
        size_t nroots = rs->min_distance;
        uint8_t parity[255];
        memset(parity, 0, nroots);
        const field_element_t *gen_mul = rs->gen_mul;

        for (size_t i = 0; i < msg_length; i++) {
            uint8_t fb = (uint8_t)(msg[i] ^ parity[0]);
            const field_element_t *row = gen_mul + (size_t)fb * nroots;
            for (size_t j = 0; j + 1 < nroots; j++) {
                parity[j] = (uint8_t)(parity[j + 1] ^ row[j]);
            }
            parity[nroots - 1] = row[nroots - 1];
        }

        if (encoded != msg && msg_length > 0) {
            memmove(encoded, msg, msg_length);
        }
        memcpy(encoded + msg_length, parity, nroots);

        return rs->block_length;
    }

    if (rs->min_distance == 0) {
        if (encoded != msg && msg_length > 0) {
            memmove(encoded, msg, msg_length);
        }
        return rs->block_length;
    }

    size_t pad_length = rs->message_length - msg_length;
    for (unsigned int i = 0; i < msg_length; i++) {
        rs->encoded_polynomial.coeff[rs->encoded_polynomial.order - (i + pad_length)] = msg[i];
    }

    memset(rs->encoded_polynomial.coeff + (rs->encoded_polynomial.order + 1 - pad_length), 0, pad_length);
    memset(rs->encoded_polynomial.coeff, 0, (rs->encoded_polynomial.order + 1 - rs->message_length));

    polynomial_mod(rs->field, rs->encoded_polynomial, rs->generator, rs->encoded_remainder);

    for (unsigned int i = 0; i < msg_length; i++) {
        encoded[i] = rs->encoded_polynomial.coeff[rs->encoded_polynomial.order - (i + pad_length)];
    }

    for (unsigned int i = 0; i < rs->min_distance; i++) {
        encoded[msg_length + i] = rs->encoded_remainder.coeff[rs->min_distance - (i + 1)];
    }

    return rs->block_length;
}
