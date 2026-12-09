// Reuse the native Newton start heuristics. The output is untrusted by Arb.
#define main stage_iii_main
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#include "certify-dyadic-native.cpp"
#pragma GCC diagnostic pop
#undef main

#include "witness-format.h"
#include <charconv>
#include <cstring>

template <typename T>
bool decimal(std::string_view input, T &out)
{
    const auto conversion = std::from_chars(input.data(), input.data() + input.size(), out);
    return conversion.ec == std::errc{} && conversion.ptr == input.data() + input.size();
}

bool emit(const Search &search, Support h)
{
    const Witness suggestion = search.run(h);
    unsigned char record[DYADIC_RECORD_BYTES]{};
    store_le(record, h.u, 4);
    store_le(record + 4, h.v, 4);
    const std::array coordinates{suggestion.outer.center.real(), suggestion.outer.center.imag(),
                                 suggestion.reciprocal.center.real(), suggestion.reciprocal.center.imag()};
    for (unsigned i = 0; i < coordinates.size(); ++i) {
        const int64_t dyadic = std::llround(std::ldexp(coordinates[i], 44));
        store_le(record + 8 + 8 * i, uint64_t(dyadic), 8);
    }
    return std::fwrite(record, 1, sizeof(record), stdout) == sizeof(record);
}

int main(int argc, char **argv)
{
    unsigned n = 0, shard = 0, shards = 0;
    uint64_t limit = 0;
    const bool subset = argc == 4 && std::string_view(argv[1]) == "--subset";
    std::vector<Support> supports;
    if (subset) {
        shards = 1;
        if (!decimal(argv[2], n) || n < 256 || n > 262144 || (n & (n - 1))) return 2;
        FILE *input = std::fopen(argv[3], "r");
        if (!input) return 2;
        unsigned u = 0, v = 0;
        int status = 0;
        while ((status = read_support(input, &u, &v)) > 0) {
            if (u == 0 || u >= v || v >= n || u + v >= n || !sign_for(u, v, n) ||
                (!supports.empty() && std::pair{u, v} <= std::pair{supports.back().u, supports.back().v})) {
                status = -1;
                break;
            }
            supports.push_back({u, v, n, sign_for(u, v, n)});
        }
        std::fclose(input);
        if (status < 0) return 2;
        limit = supports.size();
    } else if ((argc != 4 && argc != 5) || !decimal(argv[1], n) || !decimal(argv[2], shard) ||
        !decimal(argv[3], shards) || (argc == 5 && !decimal(argv[4], limit)) ||
        n < 256 || n > 262144 || (n & (n - 1)) || shard >= shards || shards > 1024) {
        std::cerr << "usage: propose degree shard shards [limit] | propose --subset degree manifest\n";
        return 2;
    }
    unsigned char header[DYADIC_HEADER_BYTES]{};
    std::memcpy(header, subset ? DYADIC_SUBSET_MAGIC : DYADIC_MAGIC, 8);
    store_le(header + 8, n, 4);
    store_le(header + 12, shard, 4);
    store_le(header + 16, shards, 4);
    store_le(header + 20, limit, 8);
    if (std::fwrite(header, 1, sizeof(header), stdout) != sizeof(header)) return 3;
    const Search search(n);
    if (subset) {
        for (const Support h : supports) if (!emit(search, h)) return 3;
        return std::fflush(stdout) == EOF ? 3 : 0;
    }
    uint64_t visited = 0, selected = 0;
    for (unsigned u = 1; u < n / 2 && (!limit || selected < limit); ++u) {
        for (unsigned v = u + 1; v <= n - u && (!limit || selected < limit); ++v) {
            const int sign = sign_for(u, v, n);
            if (!sign || (visited++ % shards) != shard) continue;
            if (!emit(search, {u, v, n, sign})) return 3;
            ++selected;
        }
    }
    return std::fflush(stdout) == EOF ? 3 : 0;
}
