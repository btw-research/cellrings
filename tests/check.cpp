#include "cellrings.hpp"

#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>

namespace {
using namespace cellrings;
using std::vector;
void require(bool ok, const char *what) {
    if (!ok)
        throw std::runtime_error(what);
}
template <class F> void rejects(F f) {
    try {
        f();
    } catch (const std::invalid_argument &) {
        return;
    } catch (const std::length_error &) {
        return;
    }
    throw std::runtime_error("expected a rejected input");
}

// Independent oracle: permutations of vertex subsets and all-pairs
// distances. The tour starts at its least vertex in one direction.
Counts brute(int n, const vector<Edge> &edges) {
    int d[6][6];
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            d[i][j] = i == j ? 0 : 20;
    for (auto e : edges)
        d[e[0]][e[1]] = d[e[1]][e[0]] = 1;
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                d[i][j] = std::min(d[i][j], d[i][k] + d[k][j]);
    Counts result{};
    int v[6];
    for (int mask = 1; mask < (1 << n); ++mask) {
        int length = 0;
        for (int i = 0; i < n; ++i)
            if (mask & (1 << i))
                v[length++] = i;
        if (length < 3)
            continue;
        do {
            if (v[1] > v[length - 1])
                continue;
            bool ok = true;
            for (int i = 0; i < length && ok; ++i)
                for (int j = i + 1; j < length; ++j)
                    if (d[v[i]][v[j]] != std::min(j - i, length - j + i)) {
                        ok = false;
                        break;
                    }
            if (ok)
                ++result[length];
        } while (std::next_permutation(v + 1, v + length));
    }
    return result;
}

// All prefix graphs on each tested schedule. Include simultaneous births.
void check_levels(int sites, const vector<Edge> &edges, unsigned schedule, Options opt) {
    Network g(sites, edges);
    vector<Level> rank;
    for (std::size_t j = 0; j < edges.size(); ++j) {
        schedule = 1664525U * schedule + 1013904223U;
        rank.push_back(schedule >> 30);
    }
    std::array<Counts, 4> h{};
    auto all = g.intervals(
        rank,
        [&](const Cycle &ring, int n, Level b, Level d) {
            require(b < d && b < 4 && (d < 4 || d == forever), "invalid interval");
            Level birth = 0;
            for (int k = 0; k < n; ++k)
                birth = std::max(birth, rank.at(std::abs(ring[k]) - 1));
            require(birth == b, "birth equals largest edge rank");
            for (Level t = b; t < std::min(d, 4u); ++t)
                ++h[t][n];
        },
        opt);
    for (Level t = 0; t < 4; ++t) {
        vector<Edge> active;
        for (std::size_t j = 0; j < edges.size(); ++j)
            if (rank[j] <= t)
                active.push_back(edges[j]);
        require(h[t] == brute(sites, active),
                "weighted prefix differs from permutation oracle");
    }
    for (int j = 3; j <= opt.maximum; ++j)
        require(all[j] >= h.back()[j], "final subset");
}

void exhaustive() {
    unsigned checked = 0;
    for (int n = 0; n <= 6; ++n) {
        vector<Edge> all;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                all.push_back({i, j, 0, 0, 0});
        for (unsigned mask = 0; mask < (1u << all.size()); ++mask) {
            vector<Edge> edges;
            for (unsigned i = 0; i < all.size(); ++i)
                if (mask & (1u << i))
                    edges.push_back(all[i]);
            Options opt;
            opt.maximum = 6;
            if (mask % 31 == 0)
                opt.cache_bytes = 0;
            const auto truth = brute(n, edges);
            require(Network(n, edges).histogram(opt) == truth, "finite histogram");
            check_levels(n, edges, mask, opt);
            auto truncated = truth;
            for (int cap = 5; cap >= 3; --cap) {
                opt.maximum = cap;
                truncated[cap + 1] = 0;
                require(Network(n, edges).histogram(opt) == truncated, "shorter ceiling");
            }
            ++checked;
        }
    }
    std::cout << checked << " finite labelled graphs on 0..6 vertices checked\n";
}

void high_degree() {
    // At vertex zero all 226 entries of the two-step ball are
    // different. The extra edge closes a 5-cycle through the root.
    vector<Edge> tree;
    for (int j = 1; j <= max_degree; ++j) {
        tree.push_back({0, j, 0, 0, 0});
        for (int k = 0; k < max_degree - 1; ++k) {
            int label = max_degree + 1 + (j - 1) * (max_degree - 1) + k;
            tree.push_back({j, label, 0, 0, 0});
        }
    }
    int last = max_degree * max_degree;
    tree.push_back({max_degree + 1, last, 0, 0, 0});
    Network g(last + 1, tree);
    for (auto cache : {0, 2000000}) {
        Options opt;
        opt.maximum = 5;
        opt.cache_bytes = cache;
        opt.ball_limit = last + 1;
        Counts h{};
        h[5] = 1;
        require(g.histogram(opt) == h, "extreme two-step ball");
        require(g.intervals(
                    vector<Level>(tree.size(), 7),
                    [](const Cycle &, int k, Level b, Level d) {
                        require(k == 5 && b == 7 && d == forever, "extreme interval");
                    },
                    opt) == h,
                "all two-step entries fit");
        --opt.ball_limit;
        rejects([&] {
            g.intervals(
                vector<Level>(tree.size(), 0), [](const Cycle &, int, Level, Level) {}, opt);
        });
    }
}

void disconnected() {
    // Two disjoint families of linked squares. Relabel them to
    // separate neighbors and force several patches of roots.
    constexpr int n = 2400;
    auto site = [](int i) { return (i * 577) % n; };
    vector<Edge> edges;
    for (int i = 0; i < n; i += 4) {
        for (int j = 0; j < 4; ++j)
            edges.push_back({site(i + j), site(i + (j + 1) % 4), 0, 0, 0});
        if (i > 0 && i != n / 2)
            edges.push_back({site(i - 4), site(i), 0, 0, 0});
    }
    Network g(n, edges);
    Options opt;
    opt.maximum = 9;
    opt.cache_bytes = 50000;
    Counts expected{};
    expected[4] = n / 4;
    require(g.histogram(opt) == expected, "patched roots");
    require(g.intervals(
                vector<Level>(edges.size(), 1),
                [](const Cycle &, int n, Level b, Level d) {
                    require(n == 4 && b == 1 && d == forever, "component lifetime");
                },
                opt) == expected,
            "patched root intervals");
}

void streamed_padding() {
    // Insert the square first. The triangle shares its root, so the
    // shorter result reuses the longer search branch's edge buffer.
    Network g(6, {{0, 1, 0, 0, 0}, {1, 2, 0, 0, 0}, {2, 3, 0, 0, 0},
                  {3, 0, 0, 0, 0}, {0, 4, 0, 0, 0}, {4, 5, 0, 0, 0},
                  {5, 0, 0, 0, 0}});
    Options opt;
    opt.maximum = 4;
    auto check = [&](auto stream) {
        Counts seen{};
        stream([&](const Cycle &word, int n, auto...) {
            require(n == 3 || n == 4, "unexpected streamed length");
            for (int k = 0; k < n; ++k)
                require(word[k] != 0, "empty streamed edge ID");
            for (int k = n; k < max_length; ++k)
                require(word[k] == 0, "nonzero streamed cycle padding");
            ++seen[n];
        });
        require(seen[3] == 1 && seen[4] == 1, "missing triangle or square");
    };
    check([&](auto out) { g.each(out, opt); });
    check([&](auto out) { g.intervals(vector<Level>(7, 1), out, opt); });
    check([&](auto out) { g.uncertain(vector<bool>(7, false), out, opt); });
}

void periodic() {
    Options opt;
    opt.maximum = 8;
    const vector<Edge> plane = {{0, 0, 1, 0, 0}, {0, 0, 0, 1, 0}};
    Network square(1, plane);
    require(square.histogram(opt)[4] == 1, "square fundamental face");
    auto a = square.cycles(opt);
    require(a.size() == 1, "long square paths have shortcuts");
    Network cube(1, {{0, 0, 1, 0, 0}, {0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}});
    auto h = cube.histogram(opt);
    require(h[4] == 3 && h[6] == 4, "cubic faces and skew hexagons");
    Network honey(2, {{0, 1, 0, 0, 0}, {0, 1, 1, 0, 0}, {0, 1, 0, 1, 0}});
    require(honey.histogram(opt)[6] == 1, "graphene");
    Network diamond(2, {{0, 1, 0, 0, 0}, {0, 1, 1, 0, 0}, {0, 1, 0, 1, 0}, {0, 1, 0, 0, 1}});
    require(diamond.histogram(opt)[6] == 4, "diamond");
    vector<Edge> circle;
    for (int k = 0; k < 20; ++k)
        circle.push_back({k, (k + 1) % 20, k < 10 ? 32 : -32, 1 - 2 * (k % 2), 0});
    opt.maximum = 20;
    opt.cache_bytes = 0;
    require(Network(20, circle).histogram(opt)[20] == 1, "length twenty");
    vector<Level> a20(20, forever - 2);
    a20.front() = forever - 1;
    auto long_ring =
        Network(20, circle)
            .intervals(
                a20,
                [](const Cycle &, int n, Level b, Level d) {
                    require(n == 20 && b == forever - 1 && d == forever, "large levels");
                },
                opt);
    require(long_ring[20] == 1, "long interval");
    auto discard = [](const Cycle &, int, Level, Level) {};
    rejects([&] { square.intervals({1, forever}, discard, opt); });
    rejects([&] { square.intervals({1}, discard, opt); });
    opt.maximum = 19;
    require(Network(20, circle).cycles(opt).empty(), "inclusive cap");
    circle.back()[2]++;
    opt.maximum = 20;
    require(Network(20, circle).cycles(opt).empty(), "infinite helix");
    require(Network(20, circle, Space::Quotient).cycles(opt).empty(), "winding walk");
    rejects([&] { Network(1, plane, Space::Quotient); });
    rejects([&] { Network(2, {{0, 1, 1, 0, 0}, {1, 0, -1, 0, 0}}); });
    rejects([&] { Network(1, {{0, 0, 0, 0, 0}}); });
    rejects([&] { Network(1, {{0, 2, 0, 0, 0}}); });
    rejects([&] { Network(1, {{0, 0, 33, 0, 0}}); });
    rejects([&] {
        Network(1, {{0, 0, 1, 0, 0},
                    {0, 0, 2, 0, 0},
                    {0, 0, 3, 0, 0},
                    {0, 0, 4, 0, 0},
                    {0, 0, 5, 0, 0},
                    {0, 0, 6, 0, 0},
                    {0, 0, 7, 0, 0},
                    {0, 0, 8, 0, 0}});
    });
    rejects([&] { square.cycles(opt, 0); });
    opt.ball_limit = 1;
    rejects([&] { square.histogram(opt); });
    opt.ball_limit = 1048576;
    opt.visit_limit = 1;
    rejects([&] { square.histogram(opt); });
    std::cout << "Periodic, cache, cutoff and input controls passed\n";
}
} // namespace

int main() try {
    {
        Network net(3, {{0, 1, 0, 0, 0}, {1, 1, 1, 0, 0}});
        require(net.incident(0) == vector<int>{1}, "incident source");
        require(net.incident(1) == vector<int>{-1, 2, -2}, "incident loop");
        require(net.incident(2).empty(), "isolated site");
        rejects([&] { net.incident(-1); });
        rejects([&] { net.incident(3); });
    }
    {
        Network square(4, {{0, 1, 0, 0, 0}, {1, 2, 0, 0, 0}, {2, 3, 0, 0, 0}, {0, 3, -1, 0, 0}});
        require(!square.first_winding(3).length, "short horizon");
        auto w = square.first_winding();
        require(w.length == 4 && w.counts.at({1, 0, 0}) == 1 && w.witness.size() == 4,
                "one winding square");
        rejects([&] { square.first_winding(4, 1); });
        rejects([&] { square.first_winding(21); });
        Network duplex(2, {{0, 1, 0, 0, 0}, {0, 1, 1, 0, 0}, {1, 0, 1, 0, 0}});
        auto u = duplex.first_winding(2);
        require(u.length == 2 && u.counts.at({1, 0, 0}) == 2 && u.counts.at({2, 0, 0}) == 1,
                "three paired bonds");
        Network chain(1, {{0, 0, 0, -1, 0}});
        require(chain.first_winding(1).counts.at({0, 1, 0}) == 1, "loop direction");
    }
    streamed_padding();
    periodic();
    disconnected();
    high_degree();
    exhaustive();
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return EXIT_FAILURE;
}
