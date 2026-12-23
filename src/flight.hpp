#pragma once
#include "model.hpp"
#include <limits>
#include <ostream>

namespace lunar {
enum class Stop { time_limit, earth, moon };

struct Flight {
    Stop stop = Stop::time_limit;
    Time time{};
    State state{};
    LenK min_earth{std::numeric_limits<double>::infinity()};
    LenK min_moon{std::numeric_limits<double>::infinity()};
    Jacobi max_drift{};
    unsigned steps = 0;
};

// Locate a sign change on the dense output of a single accepted step.
template<class Solver, class Positive>
Time crossing(const Solver& solver, Time left, Time right, Positive after) {
    for (int i=0; i<60 && right-left > 1e-8_sec; ++i) {
        Time middle = (left+right)*0.5;
        if (after(solver.InterpStateByT(middle))) right = middle;
        else left = middle;
    }
    return (left+right)*0.5;
}

// If a step straddles periapsis, check that point even if both endpoints
// are outside the body. Only the incoming root represents first contact.
template<class Solver>
inline void check_body(Flight& f, const Solver& solver, LenK center, LenK surface,
                       LenK& minimum, Stop reason) {
    const auto& left = solver.GetPrevState();
    Time end = f.time;
    LenK dist = radius(f.state,center);
    using Product = decltype(radial_product(left,center));
    if (dist > surface && radial_product(left,center) < Product{} &&
        radial_product(f.state,center) >= Product{}) {
        end = crossing(solver, solver.GetPrevT(), end, [=](const State& s) {
            return radial_product(s,center) >= Product{};
        });
        dist = radius(solver.InterpStateByT(end),center);
    }
    if (dist <= surface) {
        f.stop = reason;
        f.time = crossing(solver, solver.GetPrevT(), end, [=](const State& s) {
            return radius(s,center) <= surface;
        });
        f.state = solver.InterpStateByT(f.time);
        dist = radius(f.state,center);
    }
    minimum = std::min(minimum,dist);
}

template<class Solver=Tsit>
inline Flight propagate(const Launch& launch, Time limit, double eps,
                        Time max_step=3600.0_sec, std::ostream* csv=nullptr) {
    if (!(limit > Time{} && eps > 0 && max_step > Time{} && launch.v >= VelK{}))
        throw std::invalid_argument("Invalid integration parameters");
    Solver solver;
    Flight f;
    State initial = launch.state();
    const Jacobi c0 = jacobi(initial);
    if (csv) *csv << "t_s,x_km,y_km,vx_km_s,vy_km_s,rE_km,rM_km,deltaC_km2_s2\n";
    auto observe = [&](State* s, Time* t, Time*, Time*, const Solver& step) {
        f.state = *s;
        f.time = *t;
        if (*t != Time{}) {
            if (++f.steps > 2000000) throw std::runtime_error("Step budget exceeded");
            check_body(f, step, earth_x, earth_radius, f.min_earth, Stop::earth);
            check_body(f, step, moon_x, moon_radius, f.min_moon, Stop::moon);
        } else {
            f.min_earth = radius(*s,earth_x);
            f.min_moon = radius(*s,moon_x);
        }
        const Jacobi delta = jacobi(f.state)-c0;
        if (!IsFinite(delta)) throw std::runtime_error("Non-finite trajectory");
        f.max_drift = std::max(f.max_drift,Abs(delta));
        if (csv) {
            const auto [x,y,u,v] = f.state;
            *csv << f.time.Magnitude() << ',' << x.Magnitude() << ',' << y.Magnitude()
                 << ',' << u.Magnitude() << ',' << v.Magnitude() << ','
                 << radius(f.state,earth_x).Magnitude() << ','
                 << radius(f.state,moon_x).Magnitude() << ',' << delta.Magnitude() << '\n';
        }
        return f.stop == Stop::time_limit;
    };
    solver.Integrate(&initial, Time{}, limit, rhs, std::min(1.0_sec,max_step),
                     max_step, eps, &observe);
    if (f.stop == Stop::time_limit && f.time != limit)
        throw std::runtime_error("Incomplete integration");
    return f;
}
} // namespace lunar
