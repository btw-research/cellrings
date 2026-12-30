// Test every required/optional split of every subgraph.
// Evaluate all admissible graphs by ordinary static searches, preserving
// signed IDs in the original superset. A no-op remapping would miss
// repeated translated bonds, e.g. two sides of a primitive square.
#include "cellrings.hpp"

#include <iostream>
#include <set>
#include <string>

namespace {
using namespace cellrings;
using Words = std::set<Cycle>;
void check(bool ok, const char *reason) {
    if (!ok)
        throw std::runtime_error(reason);
}
std::vector<Edge> select(const std::vector<Edge> &edges, unsigned mask) {
    std::vector<Edge> g;
    for (unsigned i = 0; i < edges.size(); ++i)
        if (mask & (1u << i))
            g.push_back(edges[i]);
    return g;
}
Cycle restore(const Cycle &a, int n, unsigned mask) {
    Cycle b{};
    for (int j = 0; j < n; ++j) {
        unsigned id = detail::edge_id(a[j]);
        unsigned rest = mask;
        while (id--)
            rest &= rest - 1;
        int k = 1;
        check(rest != 0, "invalid edge ID");
        while (!(rest & 1)) {
            ++k;
            rest >>= 1;
        }
        b[j] = a[j] < 0 ? -k : k;
    }
    return b;
}

int exhaustive(int sites, const std::vector<Edge> &edges, int length,
               Space space = Space::Periodic) {
    Options opt;
    opt.maximum = length;
    const unsigned end = 1u << edges.size();
    std::vector<Words> reference(end);
    for (unsigned mask = 0; mask < end; ++mask)
        Network(sites, select(edges, mask), space)
            .each(
                [&](const Cycle &a, int n) {
                    check(reference[mask].insert(restore(a, n, mask)).second,
                          "duplicate static");
                },
                opt);
    int cases = 0;
    for (unsigned p = 0; p < end; ++p) {
        Network g(sites, select(edges, p), space);
        for (unsigned f = p;; f = (f - 1) & p) {
            ++cases;
            std::vector<bool> required;
            for (unsigned j = 0; j < edges.size(); ++j)
                if (p & (1u << j))
                    required.push_back(f & (1u << j));
            Words any, all = reference[f];
            unsigned optional = p ^ f;
            for (unsigned choice = optional;; choice = (choice - 1) & optional) {
                const auto &current = reference[choice | f];
                any.insert(current.begin(), current.end());
                for (auto i = all.begin(); i != all.end();)
                    if (!current.count(*i))
                        i = all.erase(i);
                    else
                        ++i;
                if (choice == 0)
                    break;
            }
            for (int cached = 0; cached < 2; ++cached) {
                opt.cache_bytes = cached ? 4194304 : 0;
                Words found, sure;
                Counts possible{}, certain{};
                auto counts = g.uncertain(
                    required,
                    [&](const Cycle &a, int n, bool guaranteed) {
                        const auto b = restore(a, n, p);
                        check(found.insert(b).second, "duplicate ambiguous cycle");
                        ++possible[n];
                        if (guaranteed) {
                            sure.insert(b);
                            ++certain[n];
                        }
                    },
                    opt);
                if (found != any || sure != all) {
                    std::cerr << "p=" << p << " f=" << f << " sites=" << sites << " found "
                              << found.size() << "/" << any.size() << " sure " << sure.size()
                              << "/" << all.size() << '\n';
                    throw std::runtime_error("family mismatch");
                }
                check(counts.certain == certain && counts.possible == possible, "histograms");
            }
            if (f == 0)
                break;
        }
    }
    return cases;
}
} // namespace

int main() {
    std::vector<Edge> complete;
    for (int i = 0; i < 5; ++i)
        for (int j = i + 1; j < 5; ++j)
            complete.push_back(Edge{i, j, 0, 0, 0});
    int simple = exhaustive(5, complete, 5);
    check(simple == 59049, "incomplete sweep");
    std::cout << "All " << simple << " five-site assignments matched, both cache modes\n";
    // A six-cycle can be shortened by a two-hop path via a seventh vertex.
    int more =
        exhaustive(7, {{0, 1}, {2, 1}, {3, 2}, {3, 4}, {5, 4}, {5, 0}, {0, 6}, {3, 6}}, 6);
    more +=
        exhaustive(1, {{0, 0, -1, 0, 0}, {0, 0, 0, 1, 0}, {0, 0, 1, 1, 0}, {0, 0, 0, 0, 1}}, 6);
    more += exhaustive(
        2, {{0, 1}, {0, 1, -1, 0, 0}, {1, 0, 0, 1, 0}, {0, 0, 1, 0, 0}, {1, 1, 0, -1, 0}}, 9);
    more += exhaustive(
        3,
        {{0, 1}, {2, 0, 0, 0, 2}, {1, 2}, {1, 2, -1, 0, 0}, {0, 2, 0, 1, 0}, {1, 0, 1, 0, 0}},
        8);
    more += exhaustive(
        5, {{0, 1, 1, 0, 0}, {2, 1}, {3, 2, 1, 0, 0}, {0, 3}, {4, 1, 2, 0, 0}, {4, 3}, {0, 2}},
        5, Space::Quotient);
    more += exhaustive(6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 3}}, 12);
    std::cout << "Extended assignments " << more << " matched, both cache modes\n";
}
