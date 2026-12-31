#ifndef MTCFD_TDB_H
#define MTCFD_TDB_H
#include <cmath>
#include <array>
#include <string>
#include <vector>

namespace mtcfd {
struct Term { double c, p, q; };
struct Interval
{
    double low, high;
    std::vector<Term> terms;
};
struct Function
{
    std::vector<Interval> ranges;
    std::string name;
    bool zeroOrder = false;

    double value(double t, double logT) const
    {
        if (ranges.empty()) return 0;
        for (const auto& range : ranges)
        {
            if (t < range.low || t >= range.high) continue;
            double sum = 0;
            for (const auto& term : range.terms)
            {
                double v = term.c;
                if (term.p == 1) v *= t;
                else if (term.p == 2) v = v*t*t;
                else if (term.p != 0) v *= std::pow(t,term.p);
                if (term.q == 1) v *= logT;
                else if (term.q != 0) v *= std::pow(logT,term.q);
                sum += v;
            }
            return sum;
        }
        return NAN;
    }
};
struct Database
{
    using Pair = std::vector<Function>;
    using Triple = std::array<Function,4>; // common and three weighted functions
    std::vector<std::string> elements;
    std::vector<std::vector<Pair>> binary;
    std::vector<std::vector<std::vector<Triple>>> ternary;
    explicit Database(const std::vector<std::string>& names);
    void load(const std::string& path, const std::string& phase);
};
}
#endif
