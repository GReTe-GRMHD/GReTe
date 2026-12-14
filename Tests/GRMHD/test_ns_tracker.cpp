/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone tests for Examples/BNS/NSTracker.hpp (plain C++, no AMReX,
// no LORENE). Build/run:
//   Tests/GRMHD/run_ns_tracker_test.sh

#include "NSTracker.hpp"

#include <cmath>
#include <cstdio>
#include <sstream>

static int failures = 0;

static void check(bool ok, const char *name)
{
    std::printf("%s %s\n", ok ? "[ ok ]" : "[FAIL]", name);
    if (!ok)
        ++failures;
}

static double dist(const NSTracker::vec3 &a, const NSTracker::vec3 &b)
{
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) +
                     (a[1] - b[1]) * (a[1] - b[1]) +
                     (a[2] - b[2]) * (a[2] - b[2]));
}

static NSTracker::params_t enabled_params()
{
    NSTracker::params_t p;
    p.enabled = true;
    return p;
}

static void test_disabled()
{
    NSTracker tracker; // default: disabled
    const auto r = tracker.update({1.0, 2.0, 3.0}, 1.0, 0.0);
    check(r == NSTracker::Result::disabled && !tracker.valid(),
          "disabled tracker ignores updates");
}

static void test_first_update_takes_location()
{
    NSTracker tracker(enabled_params());
    const auto r = tracker.update({3.0, -1.0, 0.5}, 1.0, 0.0);
    check(r == NSTracker::Result::updated && tracker.valid() &&
              dist(tracker.star1(), {3.0, -1.0, 0.5}) == 0.0,
          "unseeded tracker takes the first location as star 1");
    check(dist(tracker.star2(), {-3.0, 1.0, 0.5}) == 0.0,
          "star 2 is the (-x, -y, z) mirror of star 1");
}

// Equal-mass binary on a circular orbit in the xy plane. Star A starts
// at (-r, 0, 0), star B at (+r, 0, 0). Each step the "global density
// maximum" lands on whichever star the noise favours; for equal masses
// it can be either. The tracker must stay on star A throughout.
static void test_orbit_with_alternating_maximum()
{
    const double r     = 15.0;
    const double omega = 0.02;
    const double dt    = 0.5;
    const int nsteps   = 2000; // > 3 full orbits

    NSTracker tracker(enabled_params());
    tracker.set_initial({-r, 0.0, 0.0});

    unsigned lcg   = 12345u;
    double max_err = 0.0;
    for (int n = 1; n <= nsteps; ++n)
    {
        const double t   = n * dt;
        const double phi = M_PI + omega * t; // star A's angle
        const NSTracker::vec3 star_a{r * std::cos(phi), r * std::sin(phi),
                                     0.0};
        const NSTracker::vec3 star_b = NSTracker::mirror(star_a);

        lcg = lcg * 1103515245u + 12345u;
        const bool on_b             = ((lcg >> 16) & 1u) != 0u;
        const NSTracker::vec3 max_x = on_b ? star_b : star_a;

        tracker.update(max_x, 1.0, t);
        max_err = std::fmax(max_err, dist(tracker.star1(), star_a));
    }
    check(max_err < 1e-12,
          "orbit: star 1 stays on the same star when the maximum alternates");
}

static void test_max_distance_guard()
{
    NSTracker::params_t p = enabled_params();
    p.max_distance        = 2.0;
    NSTracker tracker(p);
    tracker.set_initial({-10.0, 0.0, 0.0});

    auto r = tracker.update({-11.0, 1.0, 0.0}, 1.0, 1.0);
    check(r == NSTracker::Result::updated &&
              dist(tracker.star1(), {-11.0, 1.0, 0.0}) < 1e-15,
          "max_distance: small move accepted");

    // Far from star 1 AND from its mirror: rejected, position kept.
    r = tracker.update({0.0, 20.0, 0.0}, 1.0, 2.0);
    check(r == NSTracker::Result::jump_rejected &&
              dist(tracker.star1(), {-11.0, 1.0, 0.0}) < 1e-15,
          "max_distance: large jump rejected, old position kept");

    // The other star (mirror of star 1) is not a jump: mirrored back.
    r = tracker.update({11.5, -1.0, 0.0}, 1.0, 3.0);
    check(r == NSTracker::Result::updated &&
              dist(tracker.star1(), {-11.5, 1.0, 0.0}) < 1e-15,
          "max_distance: maximum on the other star is mirrored, not rejected");
}

static void test_stop_time()
{
    NSTracker::params_t p = enabled_params();
    p.stop_time           = 5.0;
    NSTracker tracker(p);
    tracker.set_initial({-10.0, 0.0, 0.0});

    auto r = tracker.update({-9.0, 0.0, 0.0}, 1.0, 4.9);
    check(r == NSTracker::Result::updated, "stop_time: update before stop");
    r = tracker.update({-8.0, 0.0, 0.0}, 1.0, 5.0);
    check(r == NSTracker::Result::stopped &&
              dist(tracker.star1(), {-9.0, 0.0, 0.0}) < 1e-15,
          "stop_time: no update at/after stop_time");
}

static void test_no_density()
{
    NSTracker tracker(enabled_params());
    tracker.set_initial({-10.0, 0.0, 0.0});
    const auto r = tracker.update({1.0, 1.0, 1.0}, 0.0, 1.0);
    check(r == NSTracker::Result::no_density &&
              dist(tracker.star1(), {-10.0, 0.0, 0.0}) < 1e-15,
          "no update when the density maximum is not positive");
}

static void test_checkpoint_roundtrip()
{
    NSTracker a(enabled_params());
    a.set_initial({-12.345678901234567, 0.1, -0.2});
    std::stringstream ss;
    a.write(ss);

    NSTracker b(enabled_params());
    const bool ok = b.read(ss);
    check(ok && b.valid() && dist(a.star1(), b.star1()) == 0.0,
          "checkpoint write/read round-trips the state exactly");

    NSTracker c(enabled_params());
    std::stringstream bad("garbage");
    check(!c.read(bad) && !c.valid(), "checkpoint read rejects garbage");
}

int main()
{
    test_disabled();
    test_first_update_takes_location();
    test_orbit_with_alternating_maximum();
    test_max_distance_guard();
    test_stop_time();
    test_no_density();
    test_checkpoint_roundtrip();

    if (failures == 0)
        std::printf("\nAll NSTracker checks passed.\n");
    else
        std::printf("\n%d NSTracker check(s) FAILED.\n", failures);
    return failures == 0 ? 0 : 1;
}
