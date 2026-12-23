#pragma once
#include "SpaceBallistics/Maths/Tsit5.hpp"
#include "SpaceBallistics/Maths/RKF5.hpp"
#include "SpaceBallistics/PhysEffects/BodyData.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace lunar {
using namespace SpaceBallistics;
using State = std::tuple<LenK, LenK, VelK, VelK>;
using Rate = std::tuple<VelK, VelK, AccK, AccK>;
using Jacobi = decltype(Sqr(VelK{}));
using Tsit = Tsit5<State, Time, Rate, EmptyT>;
using Fehlberg = RKF5<State, Time, Rate, EmptyT>;

inline constexpr auto earth_radius = BodyData<Body::Earth>::Rm;
inline constexpr auto moon_radius = BodyData<Body::Moon>::Re;
inline constexpr auto earth_gm = BodyData<Body::Earth>::K;
inline constexpr auto moon_gm = BodyData<Body::Moon>::K;
inline constexpr auto initial_radius = earth_radius + 200.0_km;
// SBLite, Tests/LunarOrbiterTest.cpp, PMoon. The circular model assumes
// synchronous rotation. Distances are derived from Kepler's third law.
inline constexpr Time period = To_Time(27.321661_day);
inline constexpr auto n = TwoPi<double> / period;
inline constexpr LenK separation = CbRt((earth_gm + moon_gm) / Sqr(n));
inline constexpr LenK earth_x = separation * (moon_gm / (earth_gm + moon_gm));
inline constexpr LenK moon_x = earth_x - separation;
inline constexpr Time day = To_Time(1.0_day);
inline constexpr Angle degree = To_Angle(1.0_deg);
inline constexpr VelK speed_unit = 1.0_km / 1.0_sec;

inline LenK radius(const State& s, LenK center) {
    return SqRt(Sqr(std::get<0>(s) - center) + Sqr(std::get<1>(s)));
}
inline auto radial_product(const State& s, LenK center) {
    auto [x,y,u,v] = s;
    return (x-center)*u + y*v;
}
inline VelK speed(const State& s) {
    return SqRt(Sqr(std::get<2>(s)) + Sqr(std::get<3>(s)));
}
inline VelK geocentric_speed(const State& s) {
    auto [x,y,u,v] = s;
    return SqRt(Sqr(u - n*y) + Sqr(v + n*(x-earth_x)));
}
inline Jacobi twice_potential(LenK x, LenK y) {
    auto r1 = SqRt(Sqr(x-earth_x)+Sqr(y));
    auto r2 = SqRt(Sqr(x-moon_x)+Sqr(y));
    return Sqr(n)*(Sqr(x)+Sqr(y)) + 2.0*(earth_gm/r1+moon_gm/r2);
}
inline Jacobi jacobi(const State& s) {
    auto [x,y,u,v] = s;
    return twice_potential(x,y) - Sqr(u) - Sqr(v);
}

// Equations (33)-(34) in Szebehely, §1.4. The positive x-axis points
// from the barycentre towards Earth. Positive rotation is counterclockwise.
inline std::pair<Rate,EmptyT> rhs(const State& s, Time, bool) {
    auto [x,y,u,v] = s;
    const auto re = radius(s, earth_x);
    const auto rm = radius(s, moon_x);
    if (!(re > LenK{} && rm > LenK{})) throw std::domain_error("Singular position");
    const auto ge = earth_gm / Cube(re);
    const auto gm = moon_gm / Cube(rm);
    const AccK ax = Sqr(n)*x + 2.0*n*v - ge*(x-earth_x) - gm*(x-moon_x);
    const AccK ay = Sqr(n)*y - 2.0*n*u - (ge+gm)*y;
    return {Rate{u,v,ax,ay},EmptyT{}};
}

// phi from +x, gamma from the prograde tangent towards the outward radius.
struct Launch {
    VelK v;
    Angle phi;
    Angle gamma;
    State state() const {
        return {earth_x + initial_radius*Cos(phi), initial_radius*Sin(phi),
                -v*Sin(phi-gamma), v*Cos(phi-gamma)};
    }
};

inline LenK find_l1() {
    LenK lo = moon_x + moon_radius, hi = earth_x - earth_radius;
    for (int i=0; i<60; ++i) {
        const LenK x = (lo+hi)*0.5;
        auto ax = std::get<2>(rhs({x,LenK{},VelK{},VelK{}},Time{},true).first);
        if (ax < AccK{}) lo = x;
        else hi = x;
    }
    return 0.5*(lo+hi);
}
inline VelK lower_bound() {
    // At fixed Earth distance r the potential is smallest where r_M = D.
    LenK dx = -Sqr(initial_radius)/(2.0*separation);
    LenK y = SqRt(Sqr(initial_radius)-Sqr(dx));
    return SqRt(twice_potential(earth_x+dx,y)-twice_potential(find_l1(),LenK{}));
}
} // namespace lunar
