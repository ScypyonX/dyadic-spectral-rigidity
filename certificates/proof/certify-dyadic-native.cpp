// Native root proposals followed by outward binary64 certificates.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <numbers>
#include <string_view>
#include <vector>

using Complex = std::complex<double>;
constexpr double pi = std::numbers::pi_v<double>;
constexpr double radius = 0x1p-25;
constexpr double slack = 0x1p-49;
constexpr double underflow_slack = 0x1p-1000;
static_assert(sizeof(double) == sizeof(uint64_t) && std::numeric_limits<double>::is_iec559);

double up(double x) {
    if (x == -std::numeric_limits<double>::infinity()) return -std::numeric_limits<double>::max();
    if (!std::isfinite(x)) return x;
    if (x == 0) return std::numeric_limits<double>::denorm_min();
    uint64_t bits = std::bit_cast<uint64_t>(x);
    return std::bit_cast<double>(x > 0 ? bits + 1 : bits - 1);
}

double down(double x) { return -up(-x); }
double plus(double a, double b) { return up(a + b); }
double times(double a, double b) { return up(a * b); }
double norm_upper(Complex z) { return plus(std::abs(z.real()), std::abs(z.imag())); }
double norm_lower(Complex z) { return std::max(std::abs(z.real()), std::abs(z.imag())); }

Complex multiply(Complex x, Complex y) {
    return {x.real()*y.real() - x.imag()*y.imag(), x.real()*y.imag() + x.imag()*y.real()};
}

struct Ball { Complex z; double e = 0; };

Ball operator+(Ball a, Ball b) {
    double round = plus(times(slack, plus(norm_upper(a.z), norm_upper(b.z))), underflow_slack);
    return {a.z + b.z, plus(plus(a.e, b.e), round)};
}

Ball operator*(Ball a, Ball b) {
    double x = norm_upper(a.z), y = norm_upper(b.z);
    double round = plus(times(slack, times(x, y)), underflow_slack);
    double spread = plus(plus(times(x, b.e), times(y, a.e)), times(a.e, b.e));
    return {multiply(a.z, b.z), plus(round, spread)};
}

template<typename T, typename Mul>
std::array<T, 3> powers(T z, T one, std::array<unsigned, 3> degrees, Mul mul) {
    std::array<T, 3> r{one, one, one};
    while (degrees[2] != 0) {
        for (size_t j = 0; j < r.size(); ++j) {
            if (degrees[j] & 1u) r[j] = mul(r[j], z);
            degrees[j] >>= 1;
        }
        if (degrees[2] != 0) z = mul(z, z);
    }
    return r;
}

double upper_power(double x, unsigned degree) {
    double result = 1;
    while (degree != 0) {
        if (degree & 1u) result = times(result, x);
        degree >>= 1;
        if (degree != 0) x = times(x, x);
    }
    return result;
}

struct Support {
    unsigned u, v, n;
    int sign;
    std::array<unsigned, 3> degrees() const { return {u, v, n}; }
};

struct Root {
    double lower = 0;
    Complex center{};
};

struct Witness {
    Support h;
    Root outer, reciprocal;
    double bound;
};

// Returns a lower bound for the modulus of a root outside the unit circle.
double certify_outer(Complex center, Support h) {
    if (!std::isfinite(center.real()) || !std::isfinite(center.imag())) return 0;
    Complex z{std::ldexp(std::round(std::ldexp(center.real(), 44)), -44),
              std::ldexp(std::round(std::ldexp(center.imag(), 44)), -44)};
    double xx = std::abs(z.real()), yy = std::abs(z.imag());
    double hi = up(std::sqrt(plus(times(xx, xx), times(yy, yy))));
    double lo = down(std::sqrt(down(down(xx*xx) + down(yy*yy))));
    if (!(lo > 1 + radius && hi < 1.0 + 8.0/h.n)) return 0;
    auto [a, b, d] = powers(Ball{z}, Ball{{1, 0}}, h.degrees(), [](Ball x, Ball y) { return x*y; });
    if (h.sign < 0) b.z = -b.z;
    Ball value = Ball{{1, 0}} + a + b + d;
    Ball slope = Ball{{double(h.u), 0}} * a + Ball{{double(h.v), 0}} * b + Ball{{double(h.n), 0}} * d;
    double derivative = down(down(norm_lower(slope.z) - slope.e) / hi);
    double coefficients = double(h.u)*(h.u-1) + double(h.v)*(h.v-1) + double(h.n)*(h.n-1);
    double second = times(coefficients, upper_power(plus(hi, radius), h.n-2));
    double residual = plus(norm_upper(value.z), value.e);
    if (plus(residual, times(second, radius*radius/2)) < down(derivative*radius))
        return down(lo - radius);
    return 0;
}

double energy(double x, unsigned n, bool upper) {
    // Product identity for a geometric sum of dyadic length.
    double (*round)(double) = upper ? up : down;
    x = round(x*x);
    double product = 1;
    for (unsigned k = n; k > 1; k >>= 1) {
        product = round(product*round(1+x));
        x = round(x*x);
    }
    return product;
}

double two_ratios(double r, double s, unsigned n) {
    if (!(r > 1 && s > 1)) return 0;
    double first = down(energy(r, n, false) / energy(up(1/s), n, true));
    double second = down(energy(s, n, false) / energy(up(1/r), n, true));
    return std::min(first, second);
}

struct Vector {
    int64_t x, y;
    Vector operator-(Vector other) const { return {x-other.x, y-other.y}; }
    Vector operator*(int64_t factor) const { return {x*factor, y*factor}; }
    Vector operator+(Vector other) const { return {x+other.x, y+other.y}; }
};

int64_t dot(Vector a, Vector b) { return a.x*b.x + a.y*b.y; }
int64_t determinant(Vector a, Vector b) { return a.x*b.y - a.y*b.x; }

struct Lattice {
    Vector a, b;
    unsigned inverse;
    bool use_x;

    Lattice(Support h, const std::vector<unsigned>& inverses)
        : inverse(inverses[(h.u & 1u) ? h.u : h.v]), use_x(h.u & 1u) {
        unsigned off = ((use_x ? h.v : h.u)*inverse) & (h.n-1);
        a = use_x ? Vector{1, off} : Vector{off, 1};
        b = use_x ? Vector{0, h.n} : Vector{h.n, 0};
        while (true) {
            if (dot(a,a) > dot(b,b)) std::swap(a,b);
            int64_t cross = dot(a,b), square = dot(a,a);
            if (2*std::abs(cross) <= square) break;
            int64_t m = (std::abs(cross)+square/2)/square;
            b = b-a*(cross < 0 ? -m : m);
        }
    }

    unsigned closest(double x, double y, unsigned n) const {
        double d = double(determinant(a,b));
        int64_t i = std::llround((x*b.y-y*b.x)/d);
        int64_t j = std::llround((a.x*y-a.y*x)/d);
        double best = std::numeric_limits<double>::infinity();
        Vector center = a*i+b*j;
        Vector nearest = center;
        for (int k = -1; k <= 1; ++k) {
            for (int l = -1; l <= 1; ++l) {
                Vector p = center + a*k + b*l;
                double dx = p.x-x, dy = p.y-y, score = dx*dx+dy*dy;
                if (score < best) { best = score; nearest = p; }
            }
        }
        return unsigned((use_x ? nearest.x : nearest.y)*inverse) & (n-1);
    }
};

int sign_for(unsigned u, unsigned v, unsigned n) {
    if ((u+v)&1u) return 1;
    return (u&1u) && u+v != n ? -1 : 0;
}

struct RelationScan {
    unsigned n, length;
    struct Normal { int p; unsigned divisor, modulus, inverse; };
    std::vector<Normal> normals;
    std::vector<unsigned> stamp, candidates;

    RelationScan(unsigned n_, unsigned length_, const std::vector<unsigned>& inverse)
        : n(n_), length(length_), stamp(n) {
        for (unsigned q = 1; q < length; ++q) {
            unsigned divisor = std::gcd(q,n);
            for (int p = 1-int(length); p < int(length); ++p) {
                if (p*p+q*q < length*length)
                    normals.push_back({p,divisor,n/divisor,inverse[q/divisor]});
            }
        }
    }

    const std::vector<unsigned>& row(unsigned u) {
        candidates.clear();
        auto include = [&](unsigned v) {
            if (stamp[v] != u && sign_for(u,v,n) != 0) {
                stamp[v] = u;
                candidates.push_back(v);
            }
        };
        unsigned begin = u+1, end = n-u;
        if (n/std::gcd(u,n) < length) {
            for (unsigned v = begin; v <= end; ++v) include(v);
            return candidates;
        }
        for (auto normal : normals) {
            int64_t value = -int64_t(normal.p)*u;
            if (unsigned(value) & (normal.divisor-1)) continue;
            unsigned residue = unsigned((value/int64_t(normal.divisor))*normal.inverse);
            for (unsigned v = begin+((residue-begin)&(normal.modulus-1)); v <= end; v += normal.modulus)
                include(v);
        }
        return candidates;
    }
};

Complex improve(Complex z, Support h, unsigned iterations) {
    for (unsigned i = 0; i < iterations; ++i) {
        if (!(std::norm(z) > 0.96 && std::norm(z) < 1.04)) return {};
        auto [a,b,d] = powers(z, Complex{1,0}, h.degrees(), multiply);
        b *= h.sign;
        Complex f = 1.0+a+b+d;
        if (std::norm(f) < 1e-17) return z;
        z = multiply(z, 1.0 - f/(double(h.u)*a+double(h.v)*b+double(h.n)*d));
    }
    return z;
}

struct Search {
    std::vector<Complex> roots;
    std::vector<unsigned> inverse;
    unsigned n;
    static constexpr double target = 2.65;
    const double theta = std::acos((3-target*target)/(2*target));
    const Complex W = -1.0 - std::polar(target, theta);

    explicit Search(unsigned n_) : roots(n_), inverse(n_), n(n_) {
        for (unsigned i = 0; i < n; ++i) roots[i] = std::polar(1.0, 2*pi*i/n);
        for (unsigned x = 1; x < n; x += 2) {
            unsigned y = 1;
            for (unsigned i = 0; i < 5; ++i) y *= 2 - x*y;
            inverse[x] = y & (n-1);
        }
    }

    Root analytic(Support h) const {
        double A = double(h.u)/n, B = double(h.v)/n;
        double X = std::pow(target, A), Y = std::pow(target, B);
        double offset = std::acos(std::clamp((4+X*X-Y*Y)/(4*X), -1.0, 1.0));
        double orientation = std::arg(W);
        Lattice lattice(h, inverse);
        Complex initial = std::polar(std::exp(std::log(target)/n), theta/n);
        Root best;
        for (int reflection : {1,-1}) {
            Complex U = std::polar(X, orientation+reflection*offset);
            double pa = std::arg(U)-A*theta;
            double pb = std::arg(W-U)-B*theta+(h.sign<0 ? pi : 0);
            unsigned k = lattice.closest(pa*n/(2*pi), pb*n/(2*pi), n);
            Complex z = improve(multiply(roots[k], initial), h, 9);
            double bound = certify_outer(z, h);
            if (bound > best.lower) best = {bound, z};
            if (best.lower > std::exp(0.76/n)) break;
        }
        return best;
    }

    Root scan(Support h, unsigned count, double r, Root best) const {
        unsigned state = h.u*0x9e3779b9u+h.v;
        for (unsigned i = 0; i < count; ++i) {
            state = (state ^ (state>>16))*0x7feb352du + 0x85ebca6bu;
            auto z = improve(roots[state&(n-1)]*r, h, 16);
            double bound = certify_outer(z, h);
            if (bound > best.lower) best = {bound,z};
            if (best.lower > std::exp(0.78/n)) break;
        }
        return best;
    }

    Witness run(Support h) const {
        Support rev{n-h.v,n-h.u,n,h.sign};
        Root r = analytic(h), s = analytic(rev);
        double ratio = two_ratios(r.lower,s.lower,n);
        if (ratio > 4) return {h,r,s,ratio};
        if (r.lower <= std::exp(0.78/n)) r = scan(h,32,std::exp(2.0/n),r);
        if (s.lower <= std::exp(0.78/n)) s = scan(rev,32,std::exp(2.0/n),s);
        return {h,r,s,two_ratios(r.lower,s.lower,n)};
    }
};

void print_terms(Support h) {
    std::cout << "[[0,1],[" << h.u << ",1],[" << h.v << ',' << h.sign << "],[" << h.n << ",1]]";
}

void print_witness(Witness witness) {
    std::cout << "{\"terms\":";
    print_terms(witness.h);
    for (auto [label, root] : {std::pair{"outer", witness.outer}, std::pair{"reciprocal", witness.reciprocal}}) {
        auto dyadic = [](double x) { return std::llround(std::ldexp(x,44)); };
        std::cout << ",\"" << label << "\":[" << dyadic(root.center.real()) << ',' << dyadic(root.center.imag()) << ']';
    }
    std::cout << ",\"lower_ratio\":" << witness.bound << '}';
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) {
        std::cerr << "usage: certify-n dyadic-degree shard-index shard-count [limit|--short-relations|--check-relations]\n";
        return 2;
    }
    unsigned n = std::strtoul(argv[1], nullptr, 10), shard = std::strtoul(argv[2], nullptr, 10);
    unsigned shards = std::strtoul(argv[3], nullptr, 10);
    if (n < 512 || n > 262144 || (n & (n-1)) || shard >= shards) return 2;
    std::string_view mode = argc == 5 ? std::string_view(argv[4]) : std::string_view{};
    bool short_only = mode == "--short-relations", check_relations = mode == "--check-relations";
    if (short_only && n < 16384) return 2;
    uint64_t limit = !mode.empty() && !short_only && !check_relations ? std::strtoull(argv[4], nullptr, 10) : 0;
    Search search(n);
    size_t phase_length = n >= 32768 ? 65 : 67;
    RelationScan relation_scan(n, phase_length, search.inverse);
    if (check_relations) {
        if (n > 4096) return 2;
        uint64_t checked = 0;
        for (unsigned u = 1; u < n/2; ++u) {
            relation_scan.row(u);
            for (unsigned v = u+1; v <= n-u; ++v) {
                int sign = sign_for(u,v,n);
                if (!sign) continue;
                Lattice lattice({u,v,n,sign}, search.inverse);
                bool short_vector = dot(lattice.a,lattice.a) < int64_t(phase_length*phase_length);
                if ((relation_scan.stamp[v] == u) != short_vector) {
                    std::cerr << "relation enumeration mismatch at " << u << ',' << v << '\n';
                    return 1;
                }
                ++checked;
            }
        }
        std::cout << "Checked " << checked << " normalized supports at degree " << n << '\n';
        return 0;
    }
    unsigned u_limit = n/2;
    uint64_t visited = 0, selected = 0, passed = 0, phase_excluded = 0;
    std::vector<Support> pending;
    std::vector<Witness> samples;
    Witness closest{{0,0,n,0},{},{},std::numeric_limits<double>::infinity()};
    auto verify_support = [&](Support h) {
        ++selected;
        Witness result = search.run(h);
        if (result.bound > 4) {
            ++passed;
            if (result.bound < closest.bound) closest = result;
            if (passed % 65536 == 1) samples.push_back(result);
        } else {
            pending.push_back(h);
        }
        if (selected % 1000000 == 0)
            std::cerr << "shard " << shard << ": " << selected << ", " << pending.size() << " pending\n";
    };
    for (unsigned u = 1; u < u_limit && (!limit || selected < limit); ++u) {
        if (short_only) {
            if ((u/2) % shards != shard) continue;
            const auto& row = relation_scan.row(u);
            unsigned all_supports = (u&1u) ? n-2*u-1 : n/2-u;
            phase_excluded += all_supports-row.size();
            for (unsigned v : row) verify_support({u,v,n,sign_for(u,v,n)});
        } else {
            for (unsigned v = u+1; v <= n-u && (!limit || selected < limit); ++v) {
                int sign = sign_for(u,v,n);
                if (sign != 0 && (visited++ % shards) == shard) verify_support({u,v,n,sign});
            }
        }
    }
    std::cout << "{\"degree\":" << n << ",\"shard\":" << shard << ",\"shards\":" << shards
              << ",\"limited\":" << (limit ? "true" : "false")
              << ",\"counts\":{\"representatives\":" << 2*(selected+phase_excluded) << ",\"rouche\":" << 2*passed;
    if (short_only) std::cout << ",\"phase_lattice\":" << 2*phase_excluded;
    std::cout << "},\"least_bound\":\"" << std::setprecision(17) << closest.bound << "\"";
    if (short_only) std::cout << ",\"phase_length\":" << phase_length;
    std::cout << ",\"least_bound_terms\":";
    print_terms(closest.h);
    std::cout << ",\"sampled_witnesses\":[";
    for (size_t i = 0; i < samples.size(); ++i) {
        if (i) std::cout << ',';
        print_witness(samples[i]);
    }
    if (passed) {
        if (!samples.empty()) std::cout << ',';
        print_witness(closest);
    }
    std::cout << ']';
    std::cout << ",\"unresolved\":[";
    for (size_t i = 0; i < pending.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << "{\"terms\":";
        print_terms(pending[i]);
        std::cout << '}';
    }
    std::cout << "]}\n";
}
