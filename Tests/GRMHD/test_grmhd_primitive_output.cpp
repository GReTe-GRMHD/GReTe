/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRMHDPrimitiveOutput.hpp"

#include <cstdio>
#include <string>

int main()
{
    const char *expected[] = {"rho",  "press", "eps",   "velx", "vely",
                              "velz", "Bvecx", "Bvecy", "Bvecz"};
    const auto &fields = GRMHDPrimitiveOutput::fields();
    if (fields.size() != 9)
    {
        std::printf("FAIL: got %zu primitive output fields, expected 9\n",
                    fields.size());
        return 1;
    }
    for (std::size_t i = 0; i < fields.size(); ++i)
    {
        if (fields[i].derive_name != expected[i] ||
            fields[i].component_name != expected[i] ||
            fields[i].primitive_component != static_cast<int>(i))
        {
            std::printf("FAIL field %zu: derive=%s component=%s index=%d\n", i,
                        fields[i].derive_name, fields[i].component_name,
                        fields[i].primitive_component);
            return 1;
        }
    }
    std::puts("ALL TESTS PASSED");
    return 0;
}
