/* This executable trusts neither proposals nor their disposition. */
#include "witness-format.h"

#include <inttypes.h>
#include <stddef.h>
#include <string.h>

#ifdef DYADIC_FLINT_SOURCE_LAYOUT
#include <acb.h>
#else
#include <flint/acb.h>
#endif

enum { PREC = 128 };
_Static_assert(sizeof(slong) >= sizeof(int64_t), "64-bit FLINT is required");

struct arb_work {
    acb_t z, square, term[3], value, slope, complex_tmp;
    arb_t modulus, derivative, residual, curvature, radius, tmp;
    arb_t outer[2], energy[2], scale[2], ratio;
    arf_t endpoint, least;
};

static void init(struct arb_work *w)
{
    acb_init(w->z);
    acb_init(w->square);
    acb_init(w->value);
    acb_init(w->slope);
    acb_init(w->complex_tmp);
    for (unsigned j = 0; j < 3; ++j) acb_init(w->term[j]);
    arb_init(w->modulus);
    arb_init(w->derivative);
    arb_init(w->residual);
    arb_init(w->curvature);
    arb_init(w->radius);
    arb_init(w->tmp);
    arb_init(w->ratio);
    for (unsigned j = 0; j < 2; ++j) {
        arb_init(w->outer[j]);
        arb_init(w->energy[j]);
        arb_init(w->scale[j]);
    }
    arf_init(w->endpoint);
    arf_init(w->least);
    arf_pos_inf(w->least);
    arb_one(w->radius);
    arb_mul_2exp_si(w->radius, w->radius, -25);
}

static void clear(struct arb_work *w)
{
    acb_clear(w->z);
    acb_clear(w->square);
    acb_clear(w->value);
    acb_clear(w->slope);
    acb_clear(w->complex_tmp);
    for (unsigned j = 0; j < 3; ++j) acb_clear(w->term[j]);
    arb_clear(w->modulus);
    arb_clear(w->derivative);
    arb_clear(w->residual);
    arb_clear(w->curvature);
    arb_clear(w->radius);
    arb_clear(w->tmp);
    arb_clear(w->ratio);
    for (unsigned j = 0; j < 2; ++j) {
        arb_clear(w->outer[j]);
        arb_clear(w->energy[j]);
        arb_clear(w->scale[j]);
    }
    arf_clear(w->endpoint);
    arf_clear(w->least);
}

static void powers(struct arb_work *w, unsigned u, unsigned v, unsigned n)
{
    unsigned exponents[3] = {u, v, n};
    acb_set(w->square, w->z);
    for (unsigned j = 0; j < 3; ++j) acb_one(w->term[j]);
    do {
        for (unsigned j = 0; j < 3; ++j) {
            if (exponents[j] & 1u) acb_mul(w->term[j], w->term[j], w->square, PREC);
            exponents[j] >>= 1;
        }
        if (exponents[2]) acb_sqr(w->square, w->square, PREC);
    } while (exponents[2]);
}

static int root_radius(struct arb_work *w, arb_t result, unsigned n, unsigned u,
                       unsigned v, int b, int64_t real, int64_t imag)
{
    if (real <= -(INT64_C(1) << 45) || real >= (INT64_C(1) << 45) ||
        imag <= -(INT64_C(1) << 45) || imag >= (INT64_C(1) << 45)) return 0;
    arb_set_si(acb_realref(w->z), (slong)real);
    arb_set_si(acb_imagref(w->z), (slong)imag);
    acb_mul_2exp_si(w->z, w->z, -44);
    acb_abs(w->modulus, w->z, PREC);
    arb_sub(w->tmp, w->modulus, w->radius, PREC);
    arb_get_lbound_arf(w->endpoint, w->tmp, PREC);
    if (arf_cmp_si(w->endpoint, 1) <= 0) return 0;
    arb_set_arf(result, w->endpoint);

    powers(w, u, v, n);
    if (b < 0) acb_neg(w->term[1], w->term[1]);
    acb_add(w->value, w->term[0], w->term[1], PREC);
    acb_add(w->value, w->value, w->term[2], PREC);
    acb_add_ui(w->value, w->value, 1, PREC);
    acb_abs(w->residual, w->value, PREC);

    acb_mul_ui(w->slope, w->term[0], u, PREC);
    acb_mul_ui(w->complex_tmp, w->term[1], v, PREC);
    acb_add(w->slope, w->slope, w->complex_tmp, PREC);
    acb_mul_ui(w->complex_tmp, w->term[2], n, PREC);
    acb_add(w->slope, w->slope, w->complex_tmp, PREC);
    acb_abs(w->derivative, w->slope, PREC);
    arb_div(w->derivative, w->derivative, w->modulus, PREC);
    arb_mul_2exp_si(w->derivative, w->derivative, -25);

    const uint64_t coefficient = (uint64_t)u * (u - 1) + (uint64_t)v * (v - 1) + (uint64_t)n * (n - 1);
    arb_add(w->tmp, w->modulus, w->radius, PREC);
    arb_pow_ui(w->curvature, w->tmp, n - 2, PREC);
    arb_mul_ui(w->curvature, w->curvature, (ulong)coefficient, PREC);
    arb_mul_2exp_si(w->curvature, w->curvature, -51);
    arb_add(w->residual, w->residual, w->curvature, PREC);
    return arb_lt(w->residual, w->derivative);
}

static int witness(struct arb_work *w, unsigned n, unsigned u, unsigned v, int b,
                   const unsigned char *record, unsigned *least_u, unsigned *least_v)
{
    if (!root_radius(w, w->outer[0], n, u, v, b, load_i64(record + 8), load_i64(record + 16)) ||
        !root_radius(w, w->outer[1], n, n - v, n - u, b, load_i64(record + 24), load_i64(record + 32))) return 0;
    for (unsigned j = 0; j < 2; ++j) {
        arb_mul(w->tmp, w->outer[j], w->outer[j], PREC);
        arb_pow_ui(w->scale[j], w->tmp, n - 1, PREC);
        arb_mul(w->energy[j], w->scale[j], w->tmp, PREC);
        arb_sub_ui(w->energy[j], w->energy[j], 1, PREC);
        arb_sub_ui(w->tmp, w->tmp, 1, PREC);
        arb_div(w->energy[j], w->energy[j], w->tmp, PREC);
    }
    arf_t minimum;
    arf_init(minimum);
    arf_pos_inf(minimum);
    for (unsigned j = 0; j < 2; ++j) {
        arb_mul(w->ratio, w->energy[j], w->scale[1 - j], PREC);
        arb_div(w->ratio, w->ratio, w->energy[1 - j], PREC);
        arb_get_lbound_arf(w->endpoint, w->ratio, PREC);
        if (arf_cmp_si(w->endpoint, 4) <= 0) {
            arf_clear(minimum);
            return 0;
        }
        if (arf_cmp(w->endpoint, minimum) < 0) arf_set(minimum, w->endpoint);
    }
    if (arf_cmp(minimum, w->least) < 0) {
        arf_set(w->least, minimum);
        *least_u = u;
        *least_v = v;
    }
    arf_clear(minimum);
    return 1;
}

static int record_check(struct arb_work *w, unsigned n, unsigned u, unsigned v, int b,
                        unsigned *least_u, unsigned *least_v, uint64_t *pending)
{
    unsigned char record[DYADIC_RECORD_BYTES];
    if (fread(record, 1, sizeof(record), stdin) != sizeof(record) ||
        load_le(record, 4) != u || load_le(record + 4, 4) != v) {
        fprintf(stderr, "missing, truncated or misordered support (%u,%u)\n", u, v);
        return 0;
    }
    if (!witness(w, n, u, v, b, record, least_u, least_v)) {
        printf("%s[%u,%u,%d]", *pending ? "," : "", u, v, b);
        ++*pending;
    }
    return 1;
}

int main(int argc, char **argv)
{
    unsigned char header[DYADIC_HEADER_BYTES];
    if (fread(header, 1, sizeof(header), stdin) != sizeof(header)) return 2;
    const int subset = memcmp(header, DYADIC_SUBSET_MAGIC, 8) == 0;
    if ((subset && argc != 2) || (!subset && (argc != 1 || memcmp(header, DYADIC_MAGIC, 8)))) return 2;
    const unsigned n = (unsigned)load_le(header + 8, 4);
    const unsigned shard = (unsigned)load_le(header + 12, 4);
    const unsigned shards = (unsigned)load_le(header + 16, 4);
    const uint64_t limit = load_le(header + 20, 8);
    if (n < 256 || n > 262144 || (n & (n - 1)) || shard >= shards || shards > 1024 ||
        (subset && (shard != 0 || shards != 1))) return 2;
    const uint64_t half = n / 2;
    const uint64_t half_pairs = (half * (half - 1) + half * (half - 1) / 2 - n / 4) / 2;
    const uint64_t full_count = (half_pairs + shards - 1 - shard) / shards;
    const uint64_t expected = subset || (limit && limit < full_count) ? limit : full_count;
    struct arb_work w;
    init(&w);
    uint64_t visited = 0, selected = 0, pending = 0;
    unsigned least_u = 0, least_v = 0;
    printf("{\"degree\":%u,\"shard\":%u,\"shards\":%u,\"precision_bits\":%u,\"subset\":%s,"
           "\"limit\":%" PRIu64 ",\"unresolved\":[", n, shard, shards, PREC,
           subset ? "true" : "false", subset ? 0 : limit);
    if (subset) {
        FILE *manifest = fopen(argv[1], "r");
        int status = -1;
        unsigned u = 0, v = 0, previous_u = 0, previous_v = 0;
        if (manifest) {
            while ((status = read_support(manifest, &u, &v)) > 0) {
                const int different = (u & 1u) != (v & 1u);
                if (!u || u >= v || v >= n || u + v >= n || (!different && !(u & 1u)) ||
                    u < previous_u || (u == previous_u && v <= previous_v) || selected >= expected ||
                    !record_check(&w, n, u, v, different ? 1 : -1, &least_u, &least_v, &pending)) {
                    status = -1;
                    break;
                }
                previous_u = u;
                previous_v = v;
                ++selected;
            }
            fclose(manifest);
        }
        if (status < 0) {
            fputs("invalid subset manifest or stream\n", stderr);
            clear(&w);
            return 3;
        }
    } else {
        for (unsigned u = 1; u < n / 2 && selected < expected; ++u) {
            for (unsigned v = u + 1; v < n - u && selected < expected; ++v) {
                const int different = (u & 1u) != (v & 1u);
                if ((!different && !(u & 1u)) || visited++ % shards != shard) continue;
                if (!record_check(&w, n, u, v, different ? 1 : -1, &least_u, &least_v, &pending)) {
                    clear(&w);
                    return 3;
                }
                ++selected;
            }
        }
    }
    if (selected != expected || fgetc(stdin) != EOF || ferror(stdin)) {
        fputs("incorrect support count or trailing input\n", stderr);
        clear(&w);
        return 3;
    }
    printf("],\"expected_pairs\":%" PRIu64 ",\"arb_certified_pairs\":%" PRIu64
           ",\"least_lower_hex\":\"%a\",\"least_support\":[%u,%u]}\n",
           expected, selected - pending, arf_get_d(w.least, ARF_RND_FLOOR), least_u, least_v);
    clear(&w);
    return 0;
}
