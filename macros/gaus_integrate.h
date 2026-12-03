#ifndef APEX_gaus_integrate_h
#define APEX_gaus_integrate_h

#include <cmath> 
#include <utility> 
#include <array> 
#include <span> 
#include <utility> 
#include <ranges>
// fmt library
#include <fmt/format.h>

namespace {
    
    //order of quadrature
    constexpr int n_order = 4; 

    constexpr std::array<std::array<double,2>, n_order> weights_and_abscissa{
        std::array<double,2>{0.3478548451374538, -0.8611363115940526},
        std::array<double,2>{0.6521451548625461, -0.3399810435848563},	
        std::array<double,2>{0.6521451548625461, +0.3399810435848563},	
        std::array<double,2>{0.3478548451374538, +0.8611363115940526}
    };

};

template<typename F> concept DCallable = requires(const F& f, double x){
    { f.operator()(x) } -> std::same_as<double>; 
}; 

template<DCallable F> double gaus_integrate(const F& f, double xmin, double xmax)
{
    double val=0.; 
    for (const auto& [weight, abscissa] : weights_and_abscissa) {
        double x = ( (1. - abscissa)*xmin + (1. + abscissa)*xmax )/2.; 
        val += f(x)*weight; 
    }
    return val; 
};

/// requires function to accept span of doubles as argument, and return double 
template<typename F, int DoF> concept SpanCallable = requires(F&& f, std::span<const double, DoF> span)
{
    { f(span) } -> std::same_as<double>; 
};

template<int DoF> using gaus_integ_bound = std::pair<std::span<const double,DoF>, std::span<const double,DoF>>; 

template<int DoF> double gaus_integrate(auto&& f, gaus_integ_bound<DoF> integ_bound)
{
    static_assert(DoF > 0, "DoF must be positive"); 

    static_assert(std::is_invocable_v<decltype(f), std::span<const double,DoF>>, "passed function must be invocable with span of doubles");

    // integration bounds
    double xmin = integ_bound.first[0];
    double xmax = integ_bound.second[0];

    double val=0.; 
    std::array<double, DoF> buf; 
    
    if constexpr (DoF > 1) {

        // if the DoF is greater than 1, we recusrively call this function for a lower dimension. 
        // we do this using a buffer, where we perform gaussian integration in 'slices' starting with the 
        
        // remaining bounds 
        gaus_integ_bound<DoF-1> sub_bound{ integ_bound.first.last(DoF-1), integ_bound.second.last(DoF-1) };

        // call a D-1 dimensional gaus integration 
        for (const auto& [weight, abscissa] : weights_and_abscissa) {

            double x = ( (1. - abscissa)*xmin + (1. + abscissa)*xmax )/2.; 
            val += gaus_integrate<DoF-1>([&f,&buf,x](std::span<const double,DoF-1> inp){ 
                buf[0] = x; 
                std::ranges::copy(inp, buf.begin()+1); 
                return f(buf); 
            }, sub_bound); 
        }
    } else {

        for (const auto& [weight, abscissa] : weights_and_abscissa) {

            buf[0] = ( (1. - abscissa)*xmin + (1. + abscissa)*xmax )/2.;
            val += f(buf); 
        }
    }
    return val; 

}

#endif