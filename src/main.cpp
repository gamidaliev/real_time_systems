#include "search.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

namespace {
using namespace lunar;

// These launches reproduce the report without repeating the search.
constexpr Launch direct{10.90314*speed_unit, 63.561157*degree, 0.003052*degree};
constexpr Launch multiple{10.8809*speed_unit, 131.9*degree, Angle{}};
constexpr double tolerance = 5e-14;
constexpr Time max_step = 1800.0_sec;

double number(const char* arg) {
    std::size_t end = 0;
    double x = std::stod(arg,&end);
    if (arg[end] || !std::isfinite(x)) throw std::invalid_argument("Invalid number");
    return x;
}

void print_state(const State& s) {
    const auto [x,y,u,v] = s;
    std::cout << "  x,y (km): " << x.Magnitude() << ' ' << y.Magnitude()
              << "  vx,vy (km/s): " << u.Magnitude() << ' ' << v.Magnitude() << '\n';
}

Flight report(const Launch& a, Time limit, std::ostream* csv=nullptr) {
    const auto f = propagate(a,limit,tolerance,max_step,csv);
    std::cout << "\nv0 (synodic km/s) = " << a.v.Magnitude()
              << "  phi (deg) = " << double(a.phi/degree)
              << "  gamma (deg) = " << double(a.gamma/degree)
              << "\nv0 (Earth-centred inertial km/s) = "
              << geocentric_speed(a.state()).Magnitude() << '\n';
    print_state(a.state());
    const char* event = f.stop==Stop::moon ? "Moon" :
                        f.stop==Stop::earth ? "Earth" : "Time limit";
    std::cout << event << "  t (days) = " << double(f.time/day)
              << "  steps = " << f.steps << '\n';
    print_state(f.state);
    std::cout << "  min r_E (km) = " << f.min_earth.Magnitude()
              << "  min r_M (km) = " << f.min_moon.Magnitude()
              << "\n  final speed (synodic km/s) = " << speed(f.state).Magnitude()
              << "  max |dC| (km^2/s^2) = " << f.max_drift.Magnitude() << '\n';
    return f;
}

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void check() {
    const State l4{earth_x-separation/2.0,SqRt(3.0)*separation/2.0,VelK{},VelK{}};
    const auto [u,v,ax,ay] = rhs(l4,Time{},true).first;
    require(Abs(ax)<AccK(1e-16) && Abs(ay)<AccK(1e-16),"L4 not stationary");
    const auto fall = propagate({VelK{},Angle{},Angle{}},day,1e-12);
    require(fall.stop==Stop::earth && Abs(fall.min_earth-earth_radius)<1e-5_km,
            "Earth impact missed");
    const auto miss = propagate({direct.v-0.001*metre_per_second,direct.phi,direct.gamma},
                                direct_limit,tolerance,max_step);
    require(miss.stop==Stop::time_limit && miss.min_moon>moon_radius,
            "Unexpected hit below the direct threshold");
    // At fixed angles a hit lies between two misses, just 1 mm/s apart
    // from it on either side. Speed alone is not a monotone hit criterion.
    for (double offset : {-0.001,0.001}) {
        Launch a = multiple;
        a.v += offset*metre_per_second;
        auto nearby = propagate(a,long_limit,tolerance,max_step);
        require(nearby.stop==Stop::time_limit && nearby.min_moon>moon_radius,
                "Unexpected hit near the long transfer");
    }
    for (auto a : {direct,multiple}) {
        Time limit = a.v==direct.v ? direct_limit : long_limit;
        auto ts = propagate(a,limit,tolerance,max_step);
        auto rk = propagate<Fehlberg>(a,limit,tolerance,max_step);
        require(Abs(radius(a.state(),earth_x)-initial_radius)<1e-7_km,"Launch altitude");
        require(Abs(speed(a.state())-a.v)<VelK(1e-11) && a.v>lower_bound(),"Launch speed");
        for (const auto& f : {ts,rk}) {
            require(f.stop==Stop::moon && f.min_earth>earth_radius,"Invalid transfer");
            require(Abs(radius(f.state,moon_x)-moon_radius)<1e-5_km,"Contact residual");
            require(radial_product(f.state,moon_x).Magnitude()<0,"Outgoing contact");
            require(f.max_drift<Jacobi(1e-8),"Jacobi drift");
        }
        auto dx = std::get<0>(ts.state)-std::get<0>(rk.state);
        auto dy = std::get<1>(ts.state)-std::get<1>(rk.state);
        auto gap = SqRt(Sqr(dx)+Sqr(dy));
        require(Abs(ts.time-rk.time)<1.0_sec && gap<1.0_km,"Integrators disagree");
        std::cout << "v0 = " << a.v.Magnitude()
                  << " km/s: Tsit5 vs RKF5 |dt| (s) = " << Abs(ts.time-rk.time).Magnitude()
                  << ", |dr| (km) = " << gap.Magnitude() << '\n';
    }
    std::cout << "All checks passed.\n";
}
} // namespace

int main(int argc, char** argv) try {
    using namespace lunar;
    std::cout << std::setprecision(13);
    const std::string_view mode = argc>1 ? argv[1] : "";
    if (argc==2 && mode=="--test") {
        check();
        return 0;
    }
    if ((argc==6 || argc==7) && mode=="--run") {
        Launch a{number(argv[2])*speed_unit, number(argv[3])*degree, number(argv[4])*degree};
        Time t = number(argv[5])*day;
        std::ofstream out;
        if (argc==7) {
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.open(argv[6],std::ios::out|std::ios::noreplace);
            out << std::setprecision(17);
        }
        report(a,t,argc==7 ? &out : nullptr);
        if (out.is_open()) out.close();
        return 0;
    }
    if (argc!=1 && !(argc==2 && mode=="--search")) {
        std::cerr << "Usage: transfer [--test | --search | "
                     "--run v_km_s phi_deg gamma_deg days [new.csv]]\n";
        return 2;
    }
    std::cout << "D (km) = " << separation.Magnitude() << "  n (1/s) = " << n.Magnitude()
              << "\nx_E, x_M, x_L1 (km) = " << earth_x.Magnitude() << ' '
              << moon_x.Magnitude() << ' ' << find_l1().Magnitude()
              << "\nJacobi lower bound (km/s) = " << lower_bound().Magnitude() << '\n';
    const bool search = mode=="--search";
    auto a = search ? search_direct() : direct;
    require(report(a,direct_limit).stop==Stop::moon,"Direct solution did not hit");
    auto b = search ? search_long() : multiple;
    require(report(b,long_limit).stop==Stop::moon,"Long solution did not hit");
    const VelK upper = std::min(a.v,b.v);
    std::cout << "\nFeasible upper bound (km/s) = " << upper.Magnitude()
              << "\nBound gap (m/s) = " << double((upper-lower_bound())/metre_per_second)
              << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << '\n';
    return 1;
}
