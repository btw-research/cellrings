// CellRings. Count isometric rings in a labelled unit cell or its periodic lift.
// Standalone C++17 header. See README.md for definitions and examples.
#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace cellrings {

constexpr int max_length = 20;
constexpr int max_sites = 4000000;
constexpr int max_degree = 15;
using Edge = std::array<std::int64_t, 5>;  // source, target, image x,y,z
using Cycle = std::array<int, max_length>; // signed 1-based edge numbers, then zeros
using Counts = std::array<std::uint64_t, max_length + 1>;

struct Bounds {
    Counts possible{}, certain{};
};
// The first closed walk that returns to a different image. Counts
// identify cyclic rotations and reversal. Coordinates use a common
// orientation with the first nonzero component positive.
struct Winding {
    using Shift = std::array<int, 3>;
    int length = 0; // zero means none through the supplied limit
    std::map<Shift, std::uint64_t> counts;
    std::vector<int> witness;
    std::uint64_t visits = 0;
    std::size_t roots = 0;
};
enum class Space { Periodic, Quotient };
using Level = std::uint32_t; // ranks for a monotone edge sweep
constexpr Level forever = std::numeric_limits<Level>::max();
struct Options {
    int maximum = 12;
    std::size_t cache_bytes = 64u * 1024 * 1024;
    std::uint64_t visit_limit = 500000000;
    std::size_t ball_limit = 1048576;
};
struct Metrics {
    std::uint64_t visits = 0, balls = 0, entries = 0;
    std::size_t peak_cache_bytes = 0;
};

namespace detail {
using Key = std::uint64_t;
// Image digits use base 4096 and start at 2048. All partial walks
// and relative queries used below stay within 2*20*32 of zero.
// Vertex identifiers occupy the upper digits. Translation preserves
// the order of lifted vertices. Unsigned addition includes backtracking.
constexpr Key place = Key(1) << 36;
constexpr Key origin = 0x800800800ULL;
constexpr Key at(int v) noexcept {
    return Key(v) * place + origin;
}
constexpr int label(Key x) noexcept {
    return int(x >> 36);
}
constexpr Key relative(Key x, Key y) noexcept {
    return y - (x & (place - 1)) + origin;
}
constexpr Key shift(const Edge &e) noexcept {
    return (Key(e[2]) << 24) + (Key(e[3]) << 12) + Key(e[4]);
}
struct Arc {
    Key step;
    int edge;
};
using Graph = std::vector<std::vector<Arc>>;

// One exact table per source label, shared by every translated
// image of that source. The low four bits store 1+distance.
// A zero slot means absent within the searched radius.
struct Ball {
    std::vector<Key> slots;
    std::size_t bytes() const { return slots.capacity() * sizeof(Key); }
    static std::size_t start(Key id, std::size_t mask) {
        Key h = (id ^ (id >> 29)) * 11400714819323198485ULL;
        return std::size_t(h ^ (h >> 32)) & mask;
    }
    int distance(Key id) const {
        auto mask = slots.size() - 1;
        auto pos = start(id, mask);
        while (auto word = slots[pos]) {
            if ((word >> 4) == id)
                return int(word & 15) - 1;
            pos = (pos + 1) & mask;
        }
        return 100;
    }
    static void insert(std::vector<Key> &a, Key word) {
        auto mask = a.size() - 1;
        auto pos = start(word >> 4, mask);
        while (a[pos])
            pos = (pos + 1) & mask;
        a[pos] = word;
    }
};

class BallBuilder {
    std::vector<Key> queue_;
    std::size_t expected_ = 128;

  public:
    using Row = Ball;
    std::size_t build(Ball &row, int root, const Graph &graph_, const Options &opt_) {
        auto &tab = row.slots;
        tab.assign(expected_, 0);
        auto first = (at(root) << 4) | 1;
        Ball::insert(tab, first);
        queue_.clear();
        queue_.push_back(first);
        for (std::size_t i = 0; i < queue_.size(); ++i) {
            const Key a = queue_[i];
            const int d = int(a & 15);
            // A strictly shorter detour always fits this radius.
            // A valid ring itself supplies any final missing step.
            if (d >= opt_.maximum / 2)
                break;
            const Key x = a >> 4;
            for (auto arc : graph_[label(x)]) {
                const Key y = x + arc.step;
                auto mask = tab.size() - 1;
                auto pos = Ball::start(y, mask);
                while (tab[pos] && (tab[pos] >> 4) != y)
                    pos = (pos + 1) & mask;
                if (tab[pos])
                    continue;
                if (queue_.size() >= opt_.ball_limit)
                    throw std::length_error("local ball limit reached");
                const Key entry = (y << 4) | Key(d + 1);
                tab[pos] = entry;
                queue_.push_back(entry);
                if (queue_.size() * 3 >= tab.size() * 2) {
                    tab.assign(tab.size() * 2, 0);
                    for (Key e : queue_)
                        Ball::insert(tab, e);
                }
            }
        }
        // A rough capacity hint never participates in distance tests.
        expected_ = tab.size();
        while (expected_ > 16 && expected_ > queue_.size() * 4)
            expected_ /= 2;
        return queue_.size();
    }
};

// Each site stores the earliest activation rank of a route with a
// budget of 0,1,...,maximum/2 hops. We keep improving arrivals only.
struct Profile {
    Key site;
    std::array<Level, max_length / 2 + 1> first;
    Level best = forever;
    explicit Profile(Key v) : site(v) { first.fill(forever); }
};
struct Times {
    std::vector<unsigned> slots; // index+1, zero is empty
    std::vector<Profile> nodes;
    std::size_t bytes() const {
        return nodes.capacity() * sizeof(Profile) + slots.capacity() * sizeof(unsigned);
    }
    std::size_t find(Key id) const {
        auto mask = slots.size() - 1;
        auto pos = Ball::start(id, mask);
        while (slots[pos] && nodes[slots[pos] - 1].site != id)
            pos = (pos + 1) & mask;
        return pos;
    }
    const Profile *lookup(Key id) const {
        auto i = slots[find(id)];
        return i ? &nodes[i - 1] : nullptr;
    }
    Level first(Key id, int hops) const {
        auto p = lookup(id);
        return p ? p->first[hops] : forever;
    }
    unsigned ensure(Key id, std::size_t limit) {
        auto pos = find(id);
        if (slots[pos])
            return slots[pos] - 1;
        if (nodes.size() >= limit)
            throw std::length_error("local ball limit reached");
        auto i = unsigned(nodes.size());
        nodes.emplace_back(id);
        slots[pos] = i + 1;
        if (nodes.size() * 3 >= slots.size() * 2) {
            slots.assign(slots.size() * 2, 0);
            for (unsigned j = 0; j < nodes.size(); ++j)
                slots[find(nodes[j].site)] = j + 1;
        }
        return i;
    }
};

// Streaming lookup for small radii. A single table covers all images
// in the current ball. Collisions are chained by index, so vector growth
// does not move a link. The offsets in the chains are one-based.
struct RootTimes {
    struct Item : Profile {
        unsigned previous;
        Item(Key k, unsigned prev) : Profile(k), previous(prev) {}
    };
    std::vector<unsigned> slots;
    std::vector<Item> nodes;
    const Profile *lookup(Key id) const {
        unsigned i = slots[label(id)];
        while (i) {
            const auto &p = nodes[i - 1];
            if (p.site == id)
                return &p;
            i = p.previous;
        }
        return nullptr;
    }
    unsigned ensure(Key id, std::size_t limit) {
        auto &head = slots[label(id)];
        for (auto i = head; i; i = nodes[i - 1].previous)
            if (nodes[i - 1].site == id)
                return i - 1;
        if (nodes.size() >= limit)
            throw std::length_error("local ball limit reached");
        nodes.emplace_back(id, head);
        head = unsigned(nodes.size());
        return head - 1;
    }
    void clear() {
        for (auto &x : nodes)
            slots[label(x.site)] = 0;
        nodes.clear();
    }
};

inline unsigned edge_id(int e) noexcept {
    return unsigned(e > 0 ? e - 1 : -e - 1);
}

class TimeBuilder {
    const std::vector<Level> &ranks_;
    std::vector<unsigned> frontier_, next_;

  public:
    using Row = Times;
    Level rank(int edge) const { return ranks_[edge_id(edge)]; }
    explicit TimeBuilder(const std::vector<Level> &ranks) : ranks_(ranks) {}
    template <class Table>
    std::size_t build(Table &row, int root, const Graph &graph, const Options &opt) {
        if constexpr (std::is_same_v<Table, Times>)
            row.slots.assign(64, 0);
        else
            row.clear();
        row.ensure(at(root), opt.ball_limit);
        row.nodes[0].first[0] = row.nodes[0].best = 0;
        frontier_.assign(1, 0);
        for (int d = 1; d <= opt.maximum / 2 && !frontier_.empty(); ++d) {
            next_.clear();
            for (unsigned j : frontier_) {
                // Read the previous layer, even if this entry has
                // already improved in the current layer. New entries
                // can also move the nodes array.
                const Key v = row.nodes[j].site;
                const Level start = row.nodes[j].first[d - 1];
                for (const auto &a : graph[label(v)]) {
                    const Level t = std::max(start, ranks_[edge_id(a.edge)]);
                    const auto idx = row.ensure(v + a.step, opt.ball_limit);
                    auto &p = row.nodes[idx];
                    if (t >= p.best)
                        continue;
                    if (p.first[d] == forever)
                        next_.push_back(idx);
                    p.first[d] = p.best = t;
                }
            }
            frontier_.swap(next_);
        }
        for (auto &p : row.nodes)
            for (int d = 1; d <= opt.maximum / 2; ++d)
                p.first[d] = std::min(p.first[d], p.first[d - 1]);
        return row.nodes.size();
    }
};

template <class Builder, bool Uncertain = false> class Search {
    using Row = typename Builder::Row;
    Builder builder_;
    Space space_;
    const Graph &graph_;
    const std::vector<Key> &translations_;
    Options opt_;
    Metrics stats_;
    std::vector<Row> balls_;
    std::vector<int> touched_;
    std::size_t used_ = 0;
    std::array<Key, max_length> vertices_{};
    Cycle edges_{};
    Counts counts_{};
    int pinned_ = -1;

    // Eviction changes work, never membership. Keep the source
    // of the current walk live while other rows come and go.
    void trim(std::size_t extra) {
        if (used_ + extra <= opt_.cache_bytes)
            return;
        for (int i : touched_) {
            if (i == pinned_)
                continue;
            used_ -= balls_[i].bytes();
            balls_[i] = Row{};
        }
        touched_.clear();
        if (pinned_ >= 0)
            touched_.push_back(pinned_);
    }
    const Row &build(int root) {
        auto &row = balls_[root];
        const std::size_t size = builder_.build(row, root, graph_, opt_);
        trim(row.bytes());
        used_ += row.bytes();
        stats_.peak_cache_bytes = std::max(stats_.peak_cache_bytes, used_);
        touched_.push_back(root);
        ++stats_.balls;
        stats_.entries += size;
        return row;
    }
    const Row &get(int i) { return balls_[i].slots.empty() ? build(i) : balls_[i]; }
    bool shortcut(Key a, Key b, int d) {
        if (d <= 1)
            return false;
        if (balls_[label(a)].slots.empty() && !balls_[label(b)].slots.empty())
            std::swap(a, b);
        return get(label(a)).distance(relative(a, b)) < d;
    }

    // On the way back to the root we already know the cycle size.
    // Every new vertex has one antipode, or two for odd rings.
    bool accepts(int pos, Key q, int d) {
        int length = pos + d;
        int radius = length / 2;
        if (shortcut(vertices_[pos - radius], q, radius))
            return false;
        if (length % 2 && pos > radius + 1 && shortcut(vertices_[pos - radius - 1], q, radius))
            return false;
        return true;
    }
    bool closed(int n) const {
        if (space_ == Space::Periodic)
            return true;
        Key sum = 0;
        for (int i = 0; i < n; ++i) {
            int e = edges_[i];
            if (e > 0)
                sum += translations_[e - 1];
            else
                sum -= translations_[-e - 1];
        }
        return sum == 0;
    }
    // The first neighbor must be smaller than the last in a
    // canonical ring. If even the cheapest such exit is unavailable,
    // no continuation of the prefix can close.
    Level exit_rank(Key root, Key first) const {
        Level answer = forever;
        for (auto a : graph_[label(root)]) {
            auto q = root + a.step;
            if (q <= first || last_[label(q)] < label(root))
                continue;
            if constexpr (std::is_same_v<Row, Ball>)
                return 0;
            else
                answer = std::min(answer, builder_.rank(a.edge));
        }
        return answer;
    }
    // Only the prefix is live at a closing edge. A previous branch
    // may have written beyond it, even if that branch never closed.
    const Cycle &padded(int n) {
        std::fill(edges_.begin() + n, edges_.end(), 0);
        return edges_;
    }
    template <class Out> void descend(int i, int d, bool rising, const Ball &root, Out &out) {
        if (++stats_.visits > opt_.visit_limit)
            throw std::length_error("path visit limit reached");
        Key v = vertices_[i];
        for (auto a : graph_[label(v)]) {
            Key w = v + a.step;
            if (w < vertices_[0] || last_[label(w)] < label(vertices_[0]))
                continue;
            if (i == 0 && exit_rank(v, w) == forever)
                continue;
            edges_[i] = a.edge;
            if (w == vertices_[0]) {
                if (i >= 2 && vertices_[1] < v && closed(i + 1)) {
                    ++counts_[i + 1];
                    out(padded(i + 1), i + 1);
                }
                continue;
            }
            // A missing entry could be farther away on a partial
            // path. On any completion the shorter arc bounds d by
            // floor(maximum / 2), so the clamped value is exact.
            const int r = std::min(root.distance(w), opt_.maximum / 2);
            // A non-root endpoint has positive distance. Check before
            // indexing the ascending branch even in optimized builds.
            if (r <= 0)
                throw std::logic_error("invalid distance row");
            if (i + 1 + r > opt_.maximum || (!rising && r >= d))
                continue;
            if ((r == 1 && i >= 1 && w <= vertices_[1]) || (r < d && vertices_[r] == w))
                continue;
            if (r <= d && !accepts(i + 1, w, r))
                continue;
            vertices_[i + 1] = w;
            descend(i + 1, r, r > d, root, out);
        }
    }

    // A surviving ring through root i lies in the 2-core of the graph
    // induced by labels at least i. Smaller labels remain available
    // to the distance oracle. Remove them only from candidate walks.
    std::vector<int> last_;
    void compute_last() {
        int n = int(graph_.size());
        last_.assign(n, n);
        std::vector<int> degree(n), todo;
        for (int i = 0; i < n; ++i) {
            degree[i] = int(graph_[i].size());
            if (degree[i] < 2)
                todo.push_back(i);
        }
        for (int i = 0; i <= n; ++i) {
            while (!todo.empty()) {
                int a = todo.back();
                todo.pop_back();
                if (last_[a] < n)
                    continue;
                last_[a] = i - 1;
                for (auto e : graph_[a]) {
                    int b = label(at(a) + e.step);
                    if (--degree[b] == 1)
                        todo.push_back(b);
                }
            }
            if (i < n)
                todo.push_back(i);
        }
    }
    // Labels need not be spatially ordered. Visit nearby roots
    // together to reuse their shared distance tables. The comparison
    // defining a canonical ring still uses the original labels.
    std::vector<int> root_order() const {
        constexpr std::size_t patch = 512;
        if (graph_.size() <= 2 * patch)
            return {};
        std::vector<int> order;
        order.reserve(graph_.size());
        std::vector<unsigned char> seen(graph_.size(), 0);
        for (int start = 0; start < int(graph_.size()); ++start) {
            if (seen[start])
                continue;
            auto pos = order.size();
            const auto end = pos + patch;
            order.push_back(start);
            seen[start] = 1;
            while (pos < order.size() && pos < end) {
                int i = order[pos++];
                for (auto a : graph_[i]) {
                    int v = label(at(i) + a.step);
                    if (!seen[v]) {
                        seen[v] = 1;
                        order.push_back(v);
                    }
                }
            }
        }
        return order;
    }
    // At radius five or less, a strictly shorter path uses at most
    // four steps. Meet two tables of walks of length at most two.
    // Store the earliest usable rank for each relative displacement.
    // The degree bound guarantees at most 1 + 15 + 15*14 distinct keys.
    struct Move {
        Key delta;
        Level value;
        unsigned next;
    };
    struct Two {
        std::array<unsigned char, 128> heads{};
        std::vector<Move> entries;
        static unsigned slot(Key delta) { return unsigned((delta + origin) >> 36) & 127U; }
        void put(Key delta, Level value) {
            static_assert(1 + max_degree * max_degree <= 255);
            auto &head = heads[slot(delta)];
            for (unsigned j = head; j; j = entries[j - 1].next) {
                auto &item = entries[j - 1];
                if (item.delta == delta) {
                    item.value = std::min(item.value, value);
                    return;
                }
            }
            entries.push_back({delta, value, head});
            head = static_cast<unsigned char>(entries.size());
        }
        Level find(Key delta) const {
            for (unsigned j = heads[slot(delta)]; j; j = entries[j - 1].next) {
                auto &item = entries[j - 1];
                if (item.delta == delta)
                    return item.value;
            }
            return forever;
        }
    };
    std::vector<Two> pairs_;
    void prepare() {
        if (opt_.maximum > 11 || opt_.maximum < 4 ||
            opt_.ball_limit < 1 + max_degree * max_degree)
            return;
        // With an undirected graph, summing the degrees of neighbors
        // over all sources gives the sum of squared degrees. This
        // counts one step plus every non-backtracking second step.
        std::uint64_t bytes = std::uint64_t(graph_.size()) * sizeof(Two);
        if (bytes > opt_.cache_bytes)
            return;
        for (const auto &arcs : graph_) {
            bytes += (1 + arcs.size() * arcs.size()) * sizeof(Move);
            if (bytes > opt_.cache_bytes)
                return;
        }
        pairs_.resize(graph_.size());
        std::size_t stored = pairs_.capacity() * sizeof(Two);
        for (int i = 0; i < int(graph_.size()); ++i) {
            auto &row = pairs_[i];
            std::size_t bound = 1;
            for (auto a : graph_[i])
                bound += graph_[label(at(i) + a.step)].size();
            row.entries.reserve(bound);
            stored += row.entries.capacity() * sizeof(Move);
            row.put(0, 0);
            for (auto a : graph_[i]) {
                const Level q = builder_.rank(a.edge);
                row.put(a.step, q);
                const int j = label(at(i) + a.step);
                for (auto b : graph_[j])
                    if (b.edge != -a.edge)
                        row.put(a.step + b.step, std::max(q, builder_.rank(b.edge)));
            }
        }
        stats_.peak_cache_bytes = stored;
    }
    Level small(Key a, Key b, int d) const {
        if (d <= 1)
            return forever;
        if (graph_[label(a)].size() > graph_[label(b)].size())
            std::swap(a, b);
        if (d == 2) {
            for (auto u : graph_[label(a)])
                if (a + u.step == b)
                    return builder_.rank(u.edge);
            return forever;
        }
        auto &dest = pairs_[label(b)];
        if (d == 3)
            return dest.find(a - b);
        Level best = forever;
        if (d == 4) {
            for (auto v : graph_[label(a)])
                best =
                    std::min(best, std::max(builder_.rank(v.edge), dest.find(a - b + v.step)));
        } else {
            for (auto v : pairs_[label(a)].entries)
                best = std::min(best, std::max(v.value, dest.find(a - b + v.delta)));
        }
        return best;
    }
    Level shorter(Key a, Key b, int d) {
        if (d <= 1)
            return forever;
        if (!pairs_.empty())
            return small(a, b, d);
        if (balls_[label(a)].slots.empty() && !balls_[label(b)].slots.empty())
            std::swap(a, b);
        return get(label(a)).first(relative(a, b), d - 1);
    }
    // For the two-level uncertainty problem there are three outcomes.
    // An ordinary interval survives in F or P. A strict conflict would
    // need an absent bond or would contain a mandatory shortcut. Only
    // the tie at the optional level needs a cycle-specific check.
    static bool viable(Level lo, Level hi) noexcept {
        return lo < hi || (Uncertain && lo == 1 && hi == 1);
    }
    std::vector<unsigned char> chosen_;
    bool detour(Key x, Key end, int budget, int previous) {
        if (++stats_.visits > opt_.visit_limit)
            throw std::length_error("path visit limit reached");
        for (auto arc : graph_[label(x)]) {
            if (arc.edge == -previous ||
                (builder_.rank(arc.edge) && !chosen_[edge_id(arc.edge)]))
                continue;
            const Key next = x + arc.step;
            if (next == end || (budget > 1 && detour(next, end, budget - 1, arc.edge)))
                return true;
        }
        return false;
    }
    // The smallest admissible graph containing this rim contains
    // EVERY translate of each of its bonds. A shorter path here
    // persists in any larger realization of the same rim.
    bool possible(int n) {
        const int r = n / 2;
        if (r <= 1)
            return true;
        for (int i = 0; i < n; ++i)
            chosen_[edge_id(edges_[i])] = 1;
        bool ok = true;
        for (int i = 0; i < (n % 2 ? n : r); ++i) {
            if (detour(vertices_[i], vertices_[(i + r) % n], r - 1, 0)) {
                ok = false;
                break;
            }
        }
        for (int i = 0; i < n; ++i)
            chosen_[edge_id(edges_[i])] = 0;
        return ok;
    }

    template <class Table, class Out>
    void returning(int pos, Key q, int d, const Table &root, Level lo, Level hi, Out &out) {
        if ((d == 1 && q <= vertices_[1]) || !viable(lo, hi) || d < 1 ||
            pos + d > opt_.maximum || vertices_[d] == q)
            return;
        const int length = pos + d;
        const int radius = length / 2;
        hi = std::min(hi, shorter(vertices_[pos - radius], q, radius));
        if (!viable(lo, hi))
            return;
        if (length % 2 && pos > radius + 1)
            hi = std::min(hi, shorter(vertices_[pos - radius - 1], q, radius));
        if (!viable(lo, hi))
            return;
        vertices_[pos] = q;
        follow(pos, d, false, root, lo, hi, out);
    }

    // The path to v has root distance d throughout [lo,hi). While
    // its next edge exists the new distance differs by at most one.
    // Two bottleneck lookups split that interval into disjoint cases.
    template <class Table, class Out>
    void follow(int i, int d, bool rising, const Table &root, Level lo, Level hi, Out &out) {
        if (++stats_.visits > opt_.visit_limit)
            throw std::length_error("path visit limit reached");
        const Key v = vertices_[i];
        const int pos = i + 1;
        for (const auto &a : graph_[label(v)]) {
            Key w = v + a.step;
            if (w < vertices_[0] || last_[label(w)] < label(vertices_[0]))
                continue;
            Level start = std::max(lo, builder_.rank(a.edge));
            if (!i)
                start = std::max(start, exit_rank(v, w));
            if (!viable(start, hi))
                continue;
            edges_[i] = a.edge;
            if (w == vertices_[0]) {
                // A completed rim has distance one just before closing.
                // This check also forces the unique rise/plateau/return
                // pattern when optional ties keep multiple branches alive.
                if (i >= 2 && d == 1 && vertices_[1] < v && closed(pos)) {
                    if constexpr (Uncertain)
                        if (start == hi && !possible(pos))
                            continue;
                    ++counts_[pos];
                    out(padded(pos), pos, start, hi);
                }
                continue;
            }
            if (!rising && d == 1)
                continue;
            if constexpr (Uncertain)
                if (std::find(vertices_.begin(), vertices_.begin() + pos, w) !=
                    vertices_.begin() + pos)
                    continue;
            auto profile = root.lookup(w);
            if (!profile)
                continue;
            const Level same = profile->first[d];
            if (rising) {
                const auto last = std::min(hi, same);
                if (2 * pos <= opt_.maximum && viable(start, last)) {
                    vertices_[pos] = w;
                    follow(pos, d + 1, true, root, start, last, out);
                }
            }
            if (d == 0)
                continue;
            const Level down = profile->first[d - 1];
            if (rising)
                returning(pos, w, d, root, std::max(start, same), std::min(hi, down), out);
            if (d > 1)
                returning(pos, w, d - 1, root, std::max(start, down), hi, out);
        }
    }

  public:
    Search(const Graph &graph, const std::vector<Key> &translations, Space space, Options opt,
           Builder builder)
        : builder_(std::move(builder)), space_(space), graph_(graph),
          translations_(translations), opt_(opt), balls_(graph.size()) {
        if (opt_.maximum < 3 || opt_.maximum > max_length)
            throw std::invalid_argument("maximum ring length outside 3..20");
        if (opt_.ball_limit < 1 || opt_.ball_limit > max_sites)
            throw std::invalid_argument("ball limit outside 1..4000000");
    }
    template <class Out> Counts run(Out out, Metrics *metrics) {
        compute_last();
        if constexpr (Uncertain)
            chosen_.assign(translations_.size(), 0);
        RootTimes local;
        if constexpr (!std::is_same_v<Row, Ball>) {
            prepare();
            if (!pairs_.empty())
                local.slots.assign(graph_.size(), 0);
        }
        const auto order = root_order();
        for (int k = 0; k < int(graph_.size()); ++k) {
            const int i = order.empty() ? k : order[k];
            if (last_[i] < i)
                continue;
            vertices_[0] = at(i);
            if constexpr (!std::is_same_v<Row, Ball>) {
                if (!pairs_.empty()) {
                    stats_.entries += builder_.build(local, i, graph_, opt_);
                    ++stats_.balls;
                    follow(0, 0, true, local, 0, forever, out);
                    continue;
                }
            }
            const Row &root = get(i);
            pinned_ = i;
            if constexpr (std::is_same_v<Row, Ball>)
                descend(0, 0, true, root, out);
            else
                follow(0, 0, true, root, 0, forever, out);
            pinned_ = -1;
        }
        if (metrics)
            *metrics = stats_;
        return counts_;
    }
};

} // namespace detail

class Network {
    detail::Graph graph_;
    std::vector<detail::Key> translations_;
    Space space_;

  public:
    int sites() const noexcept { return static_cast<int>(graph_.size()); }
    Network(int sites, const std::vector<Edge> &edges, Space space = Space::Periodic)
        : space_(space) {
        if (sites < 0 || sites > max_sites || edges.size() > std::size_t(max_sites) * 4)
            throw std::invalid_argument("network too large or negative site count");
        graph_.resize(sites);
        translations_.reserve(edges.size());
        auto attach = [&](int u, detail::Key delta, int idx) {
            if (delta == 0)
                throw std::invalid_argument("self edge in the selected space");
            if (graph_[u].size() >= max_degree)
                throw std::invalid_argument("degree above fifteen");
            for (auto a : graph_[u])
                if (a.step == delta)
                    throw std::invalid_argument("duplicate bond");
            graph_[u].push_back({delta, idx});
        };
        for (auto e : edges) {
            if (e[0] < 0 || e[0] >= sites || e[1] < 0 || e[1] >= sites)
                throw std::invalid_argument("bond endpoint outside the unit cell");
            for (int k = 2; k < 5; ++k)
                if (e[k] < -32 || e[k] > 32)
                    throw std::invalid_argument("bond translations must lie in -32..32");
            int i = int(e[0]), j = int(e[1]);
            auto step = detail::at(j) - detail::at(i);
            auto t = detail::shift(e);
            translations_.push_back(t);
            if (space == Space::Periodic)
                step += t;
            int id = int(translations_.size());
            attach(i, step, id);
            attach(j, -step, -id);
        }
    }
    // All shortest walks to an intermediate layer have the same
    // translation until a first nonzero cycle is possible. Look for an
    // edge within a layer (odd) or two incoming paths that disagree (even).
    // See docs/winding.md for the sharp projection threshold.
    Winding first_winding(int maximum = max_length,
                          std::uint64_t visit_limit = 500000000) const {
        using detail::Arc;
        using detail::at;
        using detail::Key;
        using detail::label;
        using Count = std::uint64_t;
        if (maximum < 1 || maximum > max_length)
            throw std::invalid_argument("invalid winding length limit");
        auto plus = [](Count a, Count b) {
            if (a > std::numeric_limits<Count>::max() - b)
                throw std::overflow_error("winding multiplicity overflow");
            return a + b;
        };
        auto times = [](Count a, Count b) {
            if (b && a > std::numeric_limits<Count>::max() / b)
                throw std::overflow_error("winding multiplicity overflow");
            return a * b;
        };
        auto shift = [&](int e) {
            return e > 0 ? translations_[e - 1] : Key(0) - translations_[-e - 1];
        };
        Winding answer;
        auto charge = [&]() {
            if (answer.visits == visit_limit)
                throw std::length_error("winding visit limit reached");
            ++answer.visits;
        };
        // Every nonzero walk uses at least one translated bond. Visit
        // just one endpoint of each such bond. Earlier anchors stay out.
        std::vector<int> roots;
        for (int i = 0; i < int(graph_.size()); ++i) {
            for (Arc a : graph_[i]) {
                if (label(at(i) + a.step) >= i && shift(a.edge)) {
                    roots.push_back(i);
                    break;
                }
            }
        }
        if (roots.empty())
            return answer;
        struct Row {
            Key offset = 0;
            Count paths = 0;
            int depth = -1, parent = -1, edge = 0;
            bool mixed = false;
        };
        int best = maximum + 1;
        std::vector<Row> rows(graph_.size());
        std::vector<int> seen, conflict;
        auto hit = [&](int d, Key delta, int u, int v, int e, int f) {
            if (!delta || d > maximum || d > best)
                return;
            if (d < best) {
                best = d;
                answer.length = d;
                answer.counts.clear();
                auto &seq = answer.witness;
                seq.clear();
                for (int i = u; rows[i].parent != -1; i = rows[i].parent)
                    seq.push_back(rows[i].edge);
                std::reverse(seq.begin(), seq.end());
                seq.push_back(e);
                if (f)
                    seq.push_back(f);
                for (int j = v; rows[j].parent != -1; j = rows[j].parent)
                    seq.push_back(-rows[j].edge);
            }
            Key x = delta + detail::origin;
            Winding::Shift vec{int((x >> 24) & 4095) - 2048, int((x >> 12) & 4095) - 2048,
                               int(x & 4095) - 2048};
            if (vec < Winding::Shift{})
                for (auto &t : vec)
                    t = -t;
            Count &total = answer.counts[vec];
            total = plus(total, times(rows[u].paths, rows[v].paths));
        };
        for (int root : roots) {
            ++answer.roots;
            seen.clear();
            rows[root].depth = 0;
            rows[root].paths = 1;
            seen.push_back(root);
            std::size_t start = 0;
            for (int k = 0; start < seen.size() && 2 * k + 1 <= std::min(best, maximum); ++k) {
                auto end = seen.size();
                conflict.clear();
                for (std::size_t ix = start; ix < end; ++ix) {
                    int u = seen[ix];
                    const auto &r = rows[u];
                    for (Arc a : graph_[u]) {
                        charge();
                        int j = label(at(u) + a.step);
                        auto &t = rows[j];
                        Key moved = r.offset + shift(a.edge);
                        if (t.depth == k) {
                            if (u < j || (u == j && a.edge > 0))
                                hit(2 * k + 1, moved - t.offset, u, j, a.edge, 0);
                        } else if (2 * k + 2 <= std::min(best, maximum)) {
                            if (t.depth == -1) {
                                t = {moved, r.paths, k + 1, u, a.edge, false};
                                seen.push_back(j);
                            } else if (t.depth == k + 1 && !t.mixed) {
                                if (t.offset == moved)
                                    t.paths = plus(t.paths, r.paths);
                                else {
                                    t.mixed = true;
                                    conflict.push_back(j);
                                }
                            }
                        }
                    }
                }
                if (2 * k + 2 > std::min(best, maximum))
                    break;
                // Enumerate incoming edges only at ambiguous terminal
                // vertices. A pair of different phases closes one cycle
                // per choice of prefixes. No division by two is needed.
                for (int j : conflict) {
                    const auto &edges = graph_[j];
                    for (std::size_t x = 0; x < edges.size(); ++x) {
                        Arc a = edges[x];
                        int u = label(at(j) + a.step);
                        if (rows[u].depth != k)
                            continue;
                        for (std::size_t y = x + 1; y < edges.size(); ++y) {
                            charge();
                            Arc b = edges[y];
                            int v = label(at(j) + b.step);
                            if (rows[v].depth != k)
                                continue;
                            Key diff =
                                rows[u].offset - shift(a.edge) + shift(b.edge) - rows[v].offset;
                            hit(2 * k + 2, diff, u, v, -a.edge, b.edge);
                        }
                    }
                }
                start = end;
            }
            for (int i : seen)
                rows[i] = Row{};
            rows[root].depth = -2;
        }
        return answer;
    }
    // Signed one-based bond IDs in input order, including both directions
    // when a bond joins images of the same label.
    std::vector<int> incident(int site) const {
        if (site < 0 || std::size_t(site) >= graph_.size())
            throw std::invalid_argument("site outside the unit cell");
        std::vector<int> result;
        result.reserve(graph_[site].size());
        for (auto arc : graph_[site])
            result.push_back(arc.edge);
        return result;
    }
    // For each, intervals and uncertain, the callback receives a borrowed
    // Cycle with n signed one-based edge IDs followed by zeros. Copy the
    // Cycle during the callback to retain it. If the search or callback
    // throws, discard all output from that call, including earlier rows.
    template <class Out>
    Counts each(Out out, Options opt = {}, Metrics *metrics = nullptr) const {
        return detail::Search(graph_, translations_, space_, opt, detail::BallBuilder{})
            .run(std::move(out), metrics);
    }
    // At level k, use bonds e whose rank[e] <= k. Each callback
    // receives (edge IDs, length, first level, exclusive end). The
    // exclusive end is forever when there is no finite shortcut.
    template <class Out>
    Counts intervals(const std::vector<Level> &ranks, Out out, Options opt = {},
                     Metrics *metrics = nullptr) const {
        if (ranks.size() != translations_.size() ||
            std::find(ranks.begin(), ranks.end(), forever) != ranks.end())
            throw std::invalid_argument("supply one finite activation rank per bond");
        return detail::Search(graph_, translations_, space_, opt, detail::TimeBuilder(ranks))
            .run(std::move(out), metrics);
    }
    // Required bonds belong to every graph. Each remaining bond
    // can be included or omitted together with all of its translates.
    // Emit each possible ring once. The third argument is true for
    // rings that occur in EVERY graph. Endpoints bound the total,
    // but rings counted separately need not coexist.
    template <class Out>
    Bounds uncertain(const std::vector<bool> &required, Out out, Options opt = {},
                     Metrics *metrics = nullptr) const {
        if (required.size() != translations_.size())
            throw std::invalid_argument("supply one boolean per bond");
        Bounds result;
        if (std::find(required.begin(), required.end(), false) == required.end()) {
            result.possible =
                each([&](const Cycle &edges, int n) { out(edges, n, true); }, opt, metrics);
            result.certain = result.possible;
            return result;
        }
        std::vector<Level> ranks(required.size());
        for (std::size_t i = 0; i < ranks.size(); ++i)
            ranks[i] = required[i] ? 0 : 1;
        detail::Search<detail::TimeBuilder, true> search(graph_, translations_, space_, opt,
                                                         detail::TimeBuilder(ranks));
        result.possible = search.run(
            [&](const Cycle &edges, int n, Level lo, Level hi) {
                const bool guaranteed = lo == 0 && hi == forever;
                result.certain[n] += guaranteed;
                out(edges, n, guaranteed);
            },
            metrics);
        return result;
    }
    Counts histogram(Options opt = {}, Metrics *metrics = nullptr) const {
        return each([](const Cycle &, int) {}, opt, metrics);
    }
    std::vector<Cycle> cycles(Options opt = {}, std::size_t limit = 1000000,
                              Metrics *metrics = nullptr) const {
        std::vector<Cycle> result;
        each(
            [&](const Cycle &edges, int n) {
                if (result.size() >= limit)
                    throw std::length_error("ring count limit reached");
                Cycle ring{};
                std::copy_n(edges.begin(), n, ring.begin());
                result.push_back(ring);
            },
            opt, metrics);
        return result;
    }
};

} // namespace cellrings
