#include "cellrings.hpp"
#include <pybind11/stl.h>
#include <cstring>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
namespace py = pybind11;
namespace {
using namespace cellrings;
using Array = py::array_t<std::int64_t, py::array::c_style>;

Network create(int n, const Array &x, bool periodic) {
    if (x.ndim() != 2 || x.shape(1) != 5 || x.shape(0) > 4LL * max_sites)
        throw std::invalid_argument("expected five integer columns and at most 16000000 bonds");
    std::vector<Edge> edges(x.shape(0));
    const auto data = x.request();
    for (py::ssize_t i = 0; i < x.shape(0); ++i)
        std::memcpy(edges[i].data(),
                    static_cast<const char *>(data.ptr) + i * 5 * sizeof(std::int64_t),
                    5 * sizeof(std::int64_t));
    py::gil_scoped_release unlock;
    return Network(n, edges, periodic ? Space::Periodic : Space::Quotient);
}

py::tuple run(const Network &net, int maximum, std::uint64_t visits, std::size_t ball,
              std::size_t cache, bool emit, std::size_t limit) {
    Options opts;
    opts.maximum = maximum;
    opts.visit_limit = visits;
    opts.cache_bytes = cache;
    opts.ball_limit = ball;
    Metrics stats;
    Counts counts{};
    std::vector<int> result;
    {
        py::gil_scoped_release unlock;
        if (emit) {
            std::size_t nrings = 0;
            counts = net.each(
                [&](const Cycle &edges, int n) {
                    if (++nrings > limit)
                        throw std::length_error("ring count limit reached");
                    result.insert(result.end(), edges.begin(), edges.begin() + n);
                    result.insert(result.end(), maximum - n, 0);
                },
                opts, &stats);
        } else {
            counts = net.histogram(opts, &stats);
        }
    }
    py::array_t<std::uint64_t> hist(maximum + 1);
    std::copy_n(counts.begin(), maximum + 1, hist.mutable_data());
    py::array_t<int> rings({py::ssize_t(result.size() / maximum), py::ssize_t(maximum)});
    if (!result.empty())
        std::copy(result.begin(), result.end(), rings.mutable_data());
    return py::make_tuple(hist, rings, stats.visits, stats.balls, stats.entries,
                          stats.peak_cache_bytes);
}
} // namespace
PYBIND11_MODULE(_core, m) {
    py::class_<cellrings::Network>(m, "Network")
        .def(py::init(&create), py::arg("sites"), py::arg("edges").noconvert(),
             py::arg("periodic"))
        .def("run", &run)
        .def("first_winding",
             [](const cellrings::Network &net, int maximum, std::uint64_t limit) {
                 cellrings::Winding result;
                 {
                     py::gil_scoped_release unlock;
                     result = net.first_winding(maximum, limit);
                 }
                 py::list classes;
                 for (auto &entry : result.counts)
                     classes.append(py::make_tuple(entry.first, entry.second));
                 return py::make_tuple(result.length, classes, result.witness, result.visits,
                                       result.roots);
             });
}
