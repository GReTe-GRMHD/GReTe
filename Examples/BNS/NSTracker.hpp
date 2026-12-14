/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 *
 * This file is derived from the Einstein Toolkit thorn NSTracker (src/NSTracker.c),
 * Copyright (C) 2008-2021 Frank Loeffler <frank.loeffler@uni-jena.de>,
 * which is licensed under the GNU General Public License, version 2 or
 * (at your option) any later version. This file is therefore distributed
 * under the same licence (GPLv2+), not under GReTe's own LICENSE.
 * Original: https://bitbucket.org/knarrff/nstracker
 * See THIRD_PARTY.md in GReTe's root directory.
 */

#ifndef NSTRACKER_HPP_
#define NSTRACKER_HPP_

#include <array>
#include <istream>
#include <ostream>

//! Tracks the two stars of an equal-mass binary so BNSLevel::tag_cells()
//! can centre its refinement spheres on where the stars ARE, not where
//! LORENE put them at t = 0.
//!
//! Port of the Einstein Toolkit thorn NSTracker (Frank Loeffler,
//! GPLv2+; src/NSTracker.c). Same algorithm:
//!
//!  - The caller measures one location per update: the global maximum of
//!    the density (the ET thorn reads Hydro_Analysis_rho_max_loc).
//!  - Star 1 is placed at that location or at its pi-rotated mirror
//!    (-x, -y, z), whichever is closer to star 1's previous position.
//!    For an equal-mass binary the global maximum can jump between the
//!    two stars from one step to the next; this keeps star 1 attached to
//!    the same physical star.
//!  - Star 2 is always the mirror (-x, -y, z) of star 1.
//!  - Updates are skipped if the density maximum is not positive, if
//!    t >= stop_time (stop_time >= 0), or if the new position is more
//!    than max_distance (max_distance >= 0) away from the old one.
//!
//! The pi-symmetry assumes equal masses and the centre of mass at the
//! origin of the frame the locations are given in. BNSLevel uses the
//! domain-centre-relative frame of Coordinates::compute_coord(), the same
//! frame tag_cells() and the LORENE initial data use.
//!
//! Plain C++ with no AMReX dependency, so the update logic can be unit
//! tested on its own (Tests/GRMHD/test_ns_tracker.cpp).
class NSTracker
{
  public:
    using vec3 = std::array<double, 3>;

    struct params_t
    {
        bool enabled        = false;
        double max_distance = -1.0; //!< < 0 disables the jump guard
        double stop_time    = -1.0; //!< < 0 disables stopping
        bool verbose        = false;
    };

    //! Outcome of one update() call, for logging.
    enum class Result
    {
        updated,
        disabled,
        no_density,    //!< density maximum not positive
        stopped,       //!< t >= stop_time
        jump_rejected, //!< new position farther than max_distance
    };

    NSTracker() = default;
    explicit NSTracker(const params_t &a_params) : m_params(a_params) {}

    void set_params(const params_t &a_params) { m_params = a_params; }
    [[nodiscard]] const params_t &params() const { return m_params; }
    [[nodiscard]] bool enabled() const { return m_params.enabled; }

    //! True once a position has been set (by set_initial() or update()).
    [[nodiscard]] bool valid() const { return m_valid; }

    [[nodiscard]] const vec3 &star1() const { return m_star1; }
    [[nodiscard]] vec3 star2() const { return mirror(m_star1); }

    //! Seed star 1's position (e.g. from the initial data) without the
    //! jump guard. Star 2 follows as the mirror.
    void set_initial(const vec3 &a_star1)
    {
        m_star1 = a_star1;
        m_valid = true;
    }

    //! One tracking step. `a_max_loc` is the location of the global
    //! density maximum, `a_max_value` its value, `a_time` the current
    //! simulation time. Mirrors NSTracker.c line by line.
    Result update(const vec3 &a_max_loc, double a_max_value, double a_time)
    {
        if (!m_params.enabled)
            return Result::disabled;
        if (!(a_max_value > 0.0))
            return Result::no_density;
        if (m_params.stop_time >= 0.0 && a_time >= m_params.stop_time)
            return Result::stopped;

        vec3 loc     = a_max_loc;
        double dist2 = 0.0;
        if (m_valid)
        {
            dist2                = distance2(m_star1, loc);
            const vec3 loc_mirr  = mirror(loc);
            const double dist2_m = distance2(m_star1, loc_mirr);
            if (dist2_m < dist2)
            {
                loc   = loc_mirr;
                dist2 = dist2_m;
            }
        }

        if (m_params.max_distance >= 0.0 &&
            dist2 > m_params.max_distance * m_params.max_distance)
            return Result::jump_rejected;

        m_star1 = loc;
        m_valid = true;
        return Result::updated;
    }

    //! Checkpoint support: the ET thorn keeps
    //! `nstracker_has_been_called_before` across checkpoints for the same
    //! reason: without it, the first update after a restart would skip
    //! the mirror choice and the jump guard.
    void write(std::ostream &a_os) const
    {
        a_os.precision(17);
        a_os << (m_valid ? 1 : 0) << ' ' << m_star1[0] << ' ' << m_star1[1]
             << ' ' << m_star1[2] << '\n';
    }

    bool read(std::istream &a_is)
    {
        int valid = 0;
        vec3 s{};
        if (!(a_is >> valid >> s[0] >> s[1] >> s[2]))
            return false;
        m_valid = (valid != 0);
        m_star1 = s;
        return true;
    }

    [[nodiscard]] static vec3 mirror(const vec3 &a_x)
    {
        return {-a_x[0], -a_x[1], a_x[2]};
    }

  private:
    params_t m_params;
    bool m_valid = false;
    vec3 m_star1{};

    [[nodiscard]] static double distance2(const vec3 &a, const vec3 &b)
    {
        const double dx = a[0] - b[0];
        const double dy = a[1] - b[1];
        const double dz = a[2] - b[2];
        return dx * dx + dy * dy + dz * dz;
    }
};

#endif /* NSTRACKER_HPP_ */
