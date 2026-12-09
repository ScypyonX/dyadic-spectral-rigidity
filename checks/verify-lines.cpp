#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {

using Integer = std::int64_t;
using Wide = __int128_t;

struct Bounds {
    Integer lower;
    Integer upper;
};

struct Template {
    std::array<Bounds, 3> angles;
    Integer tolerance;
};

struct Relation {
    int p;
    int q;
    int ell;
};

struct Cell {
    int i;
    int j;
};

Integer floor_div(Integer a, Integer b) {
    if (b < 0) {
        return floor_div(-a, -b);
    }
    return a / b - (a % b < 0);
}

bool intersects(Relation line, int target, Cell cell) {
    const int base = line.p * cell.i + line.q * cell.j;
    const int top = base + line.p + line.q;
    const int left = base + line.q;
    const int right = cell.i == cell.j ? left : base + line.p;
    return std::min({base, top, left, right}) <= target &&
           target <= std::max({base, top, left, right});
}

bool accepts(const Template &item, Relation line, int degree, Integer scale, int divisor) {
    Integer lower = 0;
    Integer upper = 0;
    const std::array<int, 3> weights{line.p, line.q, line.ell};
    for (std::size_t k = 0; k < weights.size(); ++k) {
        const auto bounds = item.angles[k];
        const Integer a = weights[k] * bounds.lower;
        const Integer b = weights[k] * bounds.upper;
        lower += std::min(a, b);
        upper += std::max(a, b);
    }
    if ((line.p / divisor) % 2 != 0 && (line.q / divisor) % 2 != 0) {
        lower -= line.q * (scale / 2);
        upper -= line.q * (scale / 2);
    }
    const Integer closest = floor_div(lower + upper + scale, 2 * scale) * scale;
    const Integer phase_error = std::max(closest - lower, upper - closest);
    const Integer length_sq = line.p * line.p + line.q * line.q;
    const Wide residual = Wide{length_sq} * item.tolerance * item.tolerance -
                          Wide{phase_error} * phase_error;
    return residual > 0 && 4 * Wide{degree} * degree * residual >
                               Wide{length_sq} * length_sq * scale * scale;
}

class Table {
public:
    explicit Table(std::istream &input) {
        if (!(input >> mesh >> degree >> scale) || mesh < 1 || mesh > 8192 ||
            (mesh & (mesh - 1)) || degree < 8192 || degree > (1 << 25) ||
            (degree & (degree - 1)) || scale != (1 << 24)) {
            throw std::runtime_error("Invalid table dimensions");
        }
        data.resize(static_cast<std::size_t>(mesh) * (mesh + 1) / 2);
        for (int i = 0; i < mesh; ++i) {
            for (int j = i; j < mesh; ++j) {
                int row, column, count;
                if (!(input >> row >> column >> count) || row != i || column != j ||
                    count < 0 || count > 32768) {
                    throw std::runtime_error("Invalid cell header");
                }
                auto &entries = data[index({i, j})];
                for (int k = 0; k < count; ++k) {
                    Template item;
                    for (auto &bounds : item.angles) {
                        if (!(input >> bounds.lower >> bounds.upper) || bounds.lower > bounds.upper ||
                            bounds.lower < -2 * scale || bounds.upper > 2 * scale) {
                            throw std::runtime_error("Invalid angle bounds");
                        }
                    }
                    if (!(input >> item.tolerance) || item.tolerance <= 0 ||
                        item.tolerance > scale) {
                        throw std::runtime_error("Invalid tolerance");
                    }
                    entries.push_back(item);
                }
            }
        }
        input >> std::ws;
        if (!input.eof()) {
            throw std::runtime_error("Unexpected lines after table");
        }
    }

    Cell first_failure(Relation line, int divisor) const {
        const int target = line.ell * mesh;
        for (int i = 0; i < mesh; ++i) {
            int low = i;
            int high = mesh - 1;
            const int a = target - line.p * i;
            const int b = a - line.p;
            if (line.q != 0) {
                const int start = static_cast<int>(floor_div(a, line.q));
                const int end = static_cast<int>(floor_div(b, line.q));
                // Include cells touching an endpoint, then check exact intersections.
                low = std::max(low, std::min(start, end) - 1);
                high = std::min(high, std::max(start, end));
            } else if (std::min(a, b) > 0 || std::max(a, b) < 0) {
                continue;
            }
            for (int j = low; j <= high; ++j) {
                const Cell cell{i, j};
                if (!intersects(line, target, cell)) {
                    continue;
                }
                const auto &entries = data[index(cell)];
                if (std::none_of(entries.begin(), entries.end(), [&](const Template &item) {
                        return accepts(item, line, degree, scale, divisor);
                    })) {
                    return cell;
                }
            }
        }
        return {-1, -1};
    }

    int short_limit() const {
        if (degree >= 32768) {
            return 65;
        }
        return degree >= 16384 ? 67 : 96;
    }

    void describe(std::ostream &out) const {
        out << "mesh=" << mesh << " minimum_degree=" << degree << '\n';
    }

private:
    std::size_t index(Cell cell) const {
        return static_cast<std::size_t>(cell.i) * (2 * mesh - cell.i + 1) / 2 +
               (cell.j - cell.i);
    }

    int mesh;
    int degree;
    Integer scale;
    std::vector<std::vector<Template>> data;
};

Relation reciprocal(Relation line) {
    const Relation target{line.q, line.p, line.p + line.q - line.ell};
    if (target.p < 0 || (target.p == 0 && target.q < 0)) {
        return {-target.p, -target.q, -target.ell};
    }
    return target;
}

void verify(const Table &table, std::ostream &missing) {
    std::array<Integer, 2> count{}, forward{}, both{};
    const int limit = table.short_limit();
    for (int p = 0; p < limit; ++p) {
        for (int q = p == 0 ? 1 : 1 - limit; q < limit; ++q) {
            const int divisor = std::gcd(p, q);
            if (p * p + q * q >= limit * limit || (divisor & (divisor - 1)) != 0) {
                continue;
            }
            const int sign = (p / divisor) % 2 != 0 && (q / divisor) % 2 != 0;
            const int low = std::min({0, q, p + q});
            const int high = std::max({0, q, p + q});
            for (int ell = low + 1; ell < high; ++ell) {
                if (std::gcd(divisor, ell) != 1) {
                    continue;
                }
                const Relation line{p, q, ell};
                const Cell f = table.first_failure(line, divisor);
                const Cell r = f.i < 0 ? table.first_failure(reciprocal(line), divisor) : f;
                ++count[sign];
                forward[sign] += f.i < 0;
                both[sign] += f.i < 0 && r.i < 0;
                if (f.i >= 0 || r.i >= 0) {
                    missing << p << ' ' << q << ' ' << ell << ' ' << f.i << ' ' << f.j << ' '
                            << r.i << ' ' << r.j << '\n';
                }
            }
        }
    }
    table.describe(std::cout);
    for (int sign = 0; sign < 2; ++sign) {
        std::cout << (sign == 0 ? "positive" : "opposite")
                  << " relations=" << count[sign] << " outer=" << forward[sign]
                  << " both=" << both[sign] << " remaining=" << count[sign] - both[sign] << '\n';
    }
}

} // namespace

int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "Usage: verify-lines missing.txt < table.txt\n";
        return 2;
    }
    try {
        std::ofstream missing(argv[1]);
        missing.exceptions(std::ios::failbit | std::ios::badbit);
        const Table table(std::cin);
        verify(table, missing);
        missing.flush();
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
