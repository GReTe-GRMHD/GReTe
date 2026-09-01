/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "LoreneBinNSReader.hpp"

#include <cstdio>
#include <stdexcept>
#include <string>

int main()
{
    const double x[1] = {0.0}, y[1] = {0.0}, z[1] = {0.0};
    try
    {
        bns::read_lorene_bin_ns(1, x, y, z, "/no/such/file.resu");
        std::printf("[FAIL] expected an exception, got none\n");
        return 1;
    }
    catch (const std::runtime_error &e)
    {
        const std::string msg = e.what();
        const bool ok = msg.find("LORENE") != std::string::npos;
        std::printf("%s threw runtime_error: %s\n", ok ? "[ ok ]" : "[FAIL]",
                    msg.c_str());
        return ok ? 0 : 1;
    }
}
