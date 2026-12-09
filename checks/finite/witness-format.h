#ifndef DYADIC_WITNESS_FORMAT_H
#define DYADIC_WITNESS_FORMAT_H

#include <ctype.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>

/* Fixed little-endian records, independent of host layouts. */
enum { DYADIC_HEADER_BYTES = 28, DYADIC_RECORD_BYTES = 40 };
#define DYADIC_MAGIC "DYADIC01"
#define DYADIC_SUBSET_MAGIC "DYSUBS01"

static inline void store_le(unsigned char *out, uint64_t value, unsigned size)
{
    for (unsigned i = 0; i < size; ++i) {
        out[i] = (unsigned char)(value & 255);
        value >>= 8;
    }
}

static inline uint64_t load_le(const unsigned char *in, unsigned size)
{
    uint64_t value = 0;
    for (unsigned i = size; i > 0; --i) {
        value = (value << 8) | in[i - 1];
    }
    return value;
}

static inline int64_t load_i64(const unsigned char *in)
{
    const uint64_t value = load_le(in, 8);
    return value <= INT64_MAX ? (int64_t)value : -1 - (int64_t)(UINT64_MAX - value);
}

static inline int read_support(FILE *input, unsigned *u, unsigned *v)
{
    char row[128];
    size_t size = 0;
    int byte;
    while ((byte = fgetc(input)) != EOF && byte != '\n') {
        if (!byte || size + 1 == sizeof(row)) return -1;
        row[size++] = (char)byte;
    }
    if (ferror(input)) return -1;
    if (byte == EOF && !size) return 0;
    row[size] = 0;
    const unsigned char *cursor = (const unsigned char *)row;
    unsigned *out[2] = {u, v};
    for (unsigned i = 0; i < 2; ++i) {
        while (isspace(*cursor)) ++cursor;
        if (!isdigit(*cursor)) return -1;
        unsigned value = 0;
        while (isdigit(*cursor)) {
            const unsigned digit = (unsigned)*cursor++ - '0';
            if (value > (UINT_MAX - digit) / 10) return -1;
            value = 10 * value + digit;
        }
        if (i == 0 && !isspace(*cursor)) return -1;
        *out[i] = value;
    }
    while (isspace(*cursor)) ++cursor;
    return *cursor ? -1 : 1;
}

#endif
