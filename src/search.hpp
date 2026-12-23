#pragma once
#include "flight.hpp"
#include <exception>
#include <optional>
#include <vector>

namespace lunar {
inline constexpr Time direct_limit = 10.0*day;
inline constexpr Time long_limit = 540.0*day;
inline constexpr VelK metre_per_second = speed_unit/1000.0;

// A coarse numerical hit is accepted only if it survives two reintegrations
// from the original launch with tighter tolerances.
inline std::optional<Time> verified_hit(Launch a, Time limit) {
    auto rough = propagate(a,limit,1e-10,10000.0_sec);
    if (rough.stop != Stop::moon) return {};
    auto fine = propagate(a,limit,1e-12);
    if (fine.stop != Stop::moon) return {};
    auto check = propagate(a,limit,5e-14,1800.0_sec);
    if (check.stop != Stop::moon || Abs(check.time-fine.time)>1.0_sec ||
        check.max_drift > Jacobi(1e-8)) return {};
    return check.time;
}

// Compare different launch points at a fixed speed. The parallel loop
// writes distinct indices. The reduction and tie-breaking are deterministic.
inline std::optional<Launch> scan(const std::vector<Launch>& grid, Time limit) {
    std::vector<std::optional<Time>> times(grid.size());
    std::vector<std::exception_ptr> errors(grid.size());
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
#endif
    for (int i=0; i<static_cast<int>(grid.size()); ++i) {
        // Exceptions must not escape an OpenMP parallel region.
        try {
            times[i] = verified_hit(grid[i],limit);
        } catch (...) {
            errors[i] = std::current_exception();
        }
    }
    for (const auto& error : errors)
        if (error) std::rethrow_exception(error);
    std::optional<Launch> result;
    Time best = limit+1.0_sec;
    for (std::size_t i=0; i<grid.size(); ++i)
        if (times[i] && *times[i]<best) {
            best = *times[i];
            result = grid[i];
        }
    return result;
}

// Search for an upper bound. Misses at one speed cannot exclude hits at
// lower speeds, so traverse the grid in ascending order instead of bisecting.
inline Launch coarse(Time limit, bool tangential_only) {
    const int first = static_cast<int>(std::ceil(double(lower_bound()/metre_per_second)));
    for (int mps=first; mps<=10950; ++mps) {
        std::vector<Launch> grid;
        for (int g=0; g<(tangential_only ? 1 : 12); ++g)
            for (int p=0; p<360; p+=2)
                grid.push_back({double(mps)*metre_per_second,double(p)*degree,(30.0*g)*degree});
        if (auto hit=scan(grid,limit)) return *hit;
    }
    throw std::runtime_error("No hit on search grid");
}

inline Launch search_long() {
    const Launch start = coarse(long_limit,true);
    // Inspect the preceding 2 m/s over a 12 degree arc around the winner.
    for (int i=20; i>=1; --i) {
        VelK v = start.v - (i/10.0)*metre_per_second;
        if (v<=lower_bound()) continue;
        std::vector<Launch> grid;
        for (int j=-60; j<=60; ++j)
            grid.push_back({v,start.phi+(j/10.0)*degree,Angle{}});
        if (auto hit=scan(grid,long_limit)) return *hit;
    }
    return start;
}

// Local refinement of the short transfer. Reduce the speed for each
// direction inside a bracket with an identified hit at the upper end.
// This bisection does not assume monotonicity on the full speed range.
inline Launch search_direct() {
    Launch best = coarse(direct_limit,false);
    auto improve = [&](Launch a) {
        if (propagate(a,direct_limit,1e-12).stop != Stop::moon) return;
        VelK low = a.v - 2.0*metre_per_second;
        for (int i=0; i<32; ++i) {
            VelK mid = (low+a.v)/2.0;
            if (propagate({mid,a.phi,a.gamma},direct_limit,1e-12).stop==Stop::moon)
                a.v = mid;
            else low = mid;
        }
        if (a.v<best.v) best = a;
    };
    improve(best);
    // Near perigee the line of apsides depends mostly on phi - 2*gamma.
    // Use this as a search coordinate while retaining both free angles.
    for (Angle step=2.0*degree; step>1e-5*degree; step*=0.5) {
        for (int sweep=0; sweep<24; ++sweep) {
            const Launch origin = best;
            for (int i=-1; i<=1; ++i)
                for (int j=-1; j<=1; ++j)
                    if (i || j)
                        improve({best.v, origin.phi+double(i+2*j)*step,origin.gamma+double(j)*step});
            if (best.v==origin.v) break;
        }
    }
    // Round upwards to 0.01 m/s, away from the grazing boundary.
    const VelK quantum = 0.01*metre_per_second;
    best.v = std::ceil(double(best.v/quantum))*quantum;
    if (!verified_hit(best,direct_limit)) throw std::runtime_error("Unstable direct hit");
    return best;
}
} // namespace lunar
