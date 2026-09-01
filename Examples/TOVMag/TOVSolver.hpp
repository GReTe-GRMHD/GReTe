/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef TOV_TOVSOLVER_HPP_
#define TOV_TOVSOLVER_HPP_

// TOV solver for a cold polytrope P = K rho^Gamma (double only, no AMReX).
// It tabulates conformally flat isotropic-radius profiles: rho(rbar),
// press(rbar), eps(rbar), alpha(rbar), psi4(rbar). The TOV equations are
// integrated in the Schwarzschild (areal) radius r together with the ODE for
// the isotropic radius (Cook, Shapiro & Teukolsky 1992; Baumgarte & Shapiro).
//
// Equations.
// Interior (0 <= r <= R, R = surface areal radius), unknowns m(r)
// (enclosed mass), p(r) (pressure), nu(r) (metric potential,
// alpha = exp(nu)), and x(r) = ln(rbar/r) (rbar = isotropic radius):
//
//   e(r)     = rho(r) + p(r)/(Gamma-1)                    [rho from EOS]
//   dm/dr    = 4*pi*r^2*e
//   dp/dr    = -(e+p)*(m + 4*pi*r^3*p) / (r*(r - 2*m))
//   dnu/dr   =  (m + 4*pi*r^3*p) / (r*(r - 2*m))
//   dx/dr    = (exp(lambda) - 1)/r,   exp(lambda) = 1/sqrt(1 - 2*m/r)
//
// with p(0) = K*rho_center^Gamma, m(0) = 0, nu(0) = 0 (rescaled below),
// x(0) = 0 (rbar/r -> 1 at the centre); integrated outward with RK4
// until p drops to (near) zero, defining the surface (R, M = m(R)).
//
// nu(r) is fixed up to an additive constant, and rbar = r*exp(x) up to a
// multiplicative one. Both follow from matching the exterior Schwarzschild
// solution in isotropic coordinates at the surface:
//   alpha_ext(rbar)  = (1 - M/(2*rbar)) / (1 + M/(2*rbar))
//   psi4_ext(rbar)   = (1 + M/(2*rbar))^4
//   r_areal(rbar)    = rbar*(1 + M/(2*rbar))^2              [rbar >= rbar_surf]
// so rbar_surf = (R - M + sqrt(R*(R - 2*M))) / 2. The x(r) table is rescaled
// by rbar_surf / rbar_numeric(R), and nu(r) is shifted so that
// alpha(R) = alpha_ext(rbar_surf). The angular part of the metric gives
// psi4 = (r/rbar)^2.
//
// Outside the surface the profile is the exterior solution above, with
// rho = press = eps = 0 or an atmosphere floor.

#include <cassert>
#include <cmath>
#include <vector>

namespace tov
{

struct params_t
{
    double rho_center = 1.28e-3; // central baryonic density, code units
    double K           = 100.0;  // polytropic constant, code units
    double Gamma        = 2.0;    // adiabatic index
    double r_start       = 1.0e-6; // first ODE radius (>> 0, << R)
    double r_max          = 50.0;   // integration ceiling (>> expected R)
    int    n_steps          = 20000; // fixed RK4 steps over [r_start, r_max]
    double p_surface_frac = 1.0e-10; // surface: p < this * p_center
    double rho_atmo         = 1.0e-13; // exterior/atmosphere floor density
};

//! Cold polytrope: press = K rho^Gamma, eps = K rho^(Gamma-1)/(Gamma-1).
struct ColdPolytropeEOS
{
    double K, Gamma;
    double press(double rho) const { return K * std::pow(rho, Gamma); }
    double eps(double rho) const
    {
        return K * std::pow(rho, Gamma - 1.0) / (Gamma - 1.0);
    }
    //! Inverse of press(): rho = (p/K)^(1/Gamma).
    double rho_of_press(double p) const
    {
        return p <= 0.0 ? 0.0 : std::pow(p / K, 1.0 / Gamma);
    }
};

struct TOVPoint
{
    double rho, press, eps, alpha, psi4;
};

class TOVSolver
{
  public:
    explicit TOVSolver(params_t a_params)
        : m_params(a_params), m_eos{a_params.K, a_params.Gamma}
    {
        integrate();
    }

    double gravitational_mass() const { return m_M; }
    double areal_radius() const { return m_R_areal; }
    double isotropic_radius() const { return m_rbar_surf; }

    //! Evaluate the profile at isotropic radius rbar >= 0. Interior:
    //! table lookup (linear interpolation) on the rescaled rbar grid.
    //! Exterior (rbar >= isotropic_radius()): exact vacuum Schwarzschild
    //! in isotropic coordinates, matter at the atmosphere floor.
    TOVPoint evaluate(double rbar) const
    {
        if (rbar >= m_rbar_surf)
        {
            const double x    = m_M / (2.0 * rbar);
            const double alpha = (1.0 - x) / (1.0 + x);
            const double psi   = 1.0 + x;
            TOVPoint p{};
            p.rho   = m_params.rho_atmo;
            p.press = m_eos.press(m_params.rho_atmo);
            p.eps   = m_eos.eps(m_params.rho_atmo);
            p.alpha = alpha;
            p.psi4  = psi * psi * psi * psi;
            return p;
        }
        return interior_lookup(rbar);
    }

  private:
    params_t m_params;
    ColdPolytropeEOS m_eos;

    std::vector<double> m_rbar; // rescaled isotropic radius, ascending
    std::vector<double> m_rho;
    std::vector<double> m_press;
    std::vector<double> m_eps;
    std::vector<double> m_alpha;
    std::vector<double> m_psi4;

    double m_M         = 0.0;
    double m_R_areal    = 0.0;
    double m_rbar_surf = 0.0;

    struct State
    {
        double m, p, nu, x;
    };

    State rhs(double r, const State &s) const
    {
        const double rho = m_eos.rho_of_press(s.p);
        const double e    = rho + s.p / (m_params.Gamma - 1.0);
        const double denom = r - 2.0 * s.m;
        assert(denom > 0.0 && "TOVSolver: r - 2m <= 0 (unphysical / r_max too large)");
        const double src = (s.m + 4.0 * M_PI * r * r * r * s.p) / (r * denom);
        const double lambda_exp = 1.0 / std::sqrt(1.0 - 2.0 * s.m / r);

        State d{};
        d.m  = 4.0 * M_PI * r * r * e;
        d.p  = -(e + s.p) * src;
        d.nu = src;
        d.x  = (lambda_exp - 1.0) / r;
        return d;
    }

    static State add(const State &a, const State &b, double c)
    {
        return {a.m + c * b.m, a.p + c * b.p, a.nu + c * b.nu, a.x + c * b.x};
    }

    void integrate()
    {
        const double p_center = m_eos.press(m_params.rho_center);
        const double e_center =
            m_params.rho_center + p_center / (m_params.Gamma - 1.0);
        const double r0 = m_params.r_start;

        State s{};
        s.m  = (4.0 / 3.0) * M_PI * e_center * r0 * r0 * r0;
        s.p  = p_center;
        s.nu = 0.0;
        s.x  = 0.0;

        std::vector<double> r_tab, rbar_raw_tab, m_tab, p_tab, nu_tab;
        r_tab.push_back(r0);
        rbar_raw_tab.push_back(r0); // exp(0) * r0
        m_tab.push_back(s.m);
        p_tab.push_back(s.p);
        nu_tab.push_back(s.nu);

        const double dr = (m_params.r_max - r0) / m_params.n_steps;
        double r         = r0;
        const double p_floor = p_center * m_params.p_surface_frac;

        for (int i = 0; i < m_params.n_steps; ++i)
        {
            const State k1 = rhs(r, s);
            const State k2 = rhs(r + 0.5 * dr, add(s, k1, 0.5 * dr));
            const State k3 = rhs(r + 0.5 * dr, add(s, k2, 0.5 * dr));
            const State k4 = rhs(r + dr, add(s, k3, dr));

            State next{};
            next.m  = s.m + (dr / 6.0) * (k1.m + 2.0 * k2.m + 2.0 * k3.m + k4.m);
            next.p  = s.p + (dr / 6.0) * (k1.p + 2.0 * k2.p + 2.0 * k3.p + k4.p);
            next.nu = s.nu + (dr / 6.0) * (k1.nu + 2.0 * k2.nu + 2.0 * k3.nu + k4.nu);
            next.x  = s.x + (dr / 6.0) * (k1.x + 2.0 * k2.x + 2.0 * k3.x + k4.x);
            r += dr;
            s = next;

            if (s.p <= p_floor)
            {
                break;
            }

            r_tab.push_back(r);
            rbar_raw_tab.push_back(r * std::exp(s.x));
            m_tab.push_back(s.m);
            p_tab.push_back(s.p);
            nu_tab.push_back(s.nu);
        }

        // Surface: last tabulated (pre-floor) point.
        m_R_areal          = r_tab.back();
        m_M                = m_tab.back();
        const double rbar_num_surf = rbar_raw_tab.back();
        const double nu_num_surf   = nu_tab.back();

        // Exact isotropic surface radius: R = rbar*(1+M/(2*rbar))^2.
        m_rbar_surf =
            0.5 * (m_R_areal - m_M +
                  std::sqrt(m_R_areal * (m_R_areal - 2.0 * m_M)));
        const double rescale = m_rbar_surf / rbar_num_surf;

        const double nu_target_surf = 0.5 * std::log(1.0 - 2.0 * m_M / m_R_areal);
        const double nu_shift        = nu_target_surf - nu_num_surf;

        const std::size_t n = r_tab.size();
        m_rbar.resize(n);
        m_rho.resize(n);
        m_press.resize(n);
        m_eps.resize(n);
        m_alpha.resize(n);
        m_psi4.resize(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            const double rbar = rbar_raw_tab[i] * rescale;
            const double rho  = m_eos.rho_of_press(p_tab[i]);
            const double psi2 = r_tab[i] / rbar; // psi^2 = r/rbar
            m_rbar[i]  = rbar;
            m_rho[i]   = rho;
            m_press[i] = p_tab[i];
            m_eps[i]   = rho > 0.0 ? m_eos.eps(rho) : 0.0;
            m_alpha[i] = std::exp(nu_tab[i] + nu_shift);
            m_psi4[i]  = psi2 * psi2;
        }
    }

    TOVPoint interior_lookup(double rbar) const
    {
        // m_rbar is ascending (rbar is monotonic in r); rbar=0 clamps to
        // the first (near-centre) sample.
        if (rbar <= m_rbar.front())
        {
            return {m_rho.front(), m_press.front(), m_eps.front(),
                    m_alpha.front(), m_psi4.front()};
        }
        std::size_t lo = 0, hi = m_rbar.size() - 1;
        while (hi - lo > 1)
        {
            const std::size_t mid = (lo + hi) / 2;
            if (m_rbar[mid] <= rbar)
                lo = mid;
            else
                hi = mid;
        }
        const double t =
            (rbar - m_rbar[lo]) / (m_rbar[hi] - m_rbar[lo]);
        auto lerp = [&](const std::vector<double> &v)
        { return v[lo] + t * (v[hi] - v[lo]); };
        TOVPoint p{};
        p.rho   = lerp(m_rho);
        p.press = lerp(m_press);
        p.eps   = lerp(m_eps);
        p.alpha = lerp(m_alpha);
        p.psi4  = lerp(m_psi4);
        return p;
    }
};

} // namespace tov

#endif /* TOV_TOVSOLVER_HPP_ */
