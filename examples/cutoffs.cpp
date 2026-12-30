// Four sides of a square enter at level 1. The diagonal enters at 2.
#include <cellrings.hpp>
#include <iostream>
#include <stdexcept>

int main() {
    using namespace cellrings;
    Network g(4, {{0, 1, 0, 0, 0}, {1, 2, 0, 0, 0}, {2, 3, 0, 0, 0},
                  {3, 0, 0, 0, 0}, {0, 2, 0, 0, 0}});
    Options opt;
    opt.maximum = 4;
    const auto totals = g.intervals(
        {1, 1, 1, 1, 2},
        [](const Cycle &, int length, Level birth, Level death) {
            if (length == 4 && (birth != 1 || death != 2))
                throw std::runtime_error("bad square");
            if (length == 3 && (birth != 2 || death != forever))
                throw std::runtime_error("bad triangle");
            std::cout << length << "-ring at levels [" << birth << ", ";
            if (death == forever)
                std::cout << "infinity";
            else
                std::cout << death;
            std::cout << ")\n";
        },
        opt);
    const auto final_counts = g.histogram(opt);
    if (totals[3] != 2 || totals[4] != 1 || final_counts[3] != 2 || final_counts[4] != 0)
        return 1;
    // A one-site square net has one square per cell. Its five-integer
    // bonds name the two lattice translations, each used both ways.
    Network plane(1, {{0, 0, 1, 0, 0}, {0, 0, 0, 1, 0}});
    return plane.histogram(opt)[4] == 1 ? 0 : 1;
}
