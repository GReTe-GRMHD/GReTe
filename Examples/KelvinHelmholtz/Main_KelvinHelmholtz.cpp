/* GReTe
 * Copyright 2026 GReTe.
 * Please refer to LICENSE in GReTe's root directory.
 */

// Our includes
#include "DefaultLevelBld.hpp"
#include "GRParmParse.hpp"
#include "SetupFunctions.hpp"
#include "SimulationParameters.hpp"

// Problem specific includes:
#include "KelvinHelmholtzLevel.hpp"

// NOLINTNEXTLINE(cppcoreguidelines-avoid-c-arrays,modernize-avoid-c-arrays)
int runGRTeclyn()
{
    BL_PROFILE("runGRTeclyn()");

    GRParmParse pp; // NOLINT(readability-identifier-length)
    if (just_check_params())
    {
        return 0;
    }

    amrex::Print() << "Now running a magnetized Kelvin-Helmholtz instability test\n";

    DefaultLevelBld<KelvinHelmholtzLevel> kelvinhelmholtz_level_bld;

    GRAmr amr(&kelvinhelmholtz_level_bld);

    amrex::Real stop_time{};
    pp.get("evolution.stop_time", stop_time);
    int max_steps{};
    pp.get("evolution.max_steps", max_steps);
    amr.init(0., stop_time);

    while ((amr.okToContinue() != 0) &&
           (amr.levelSteps(0) < max_steps || max_steps < 0) &&
           (amr.cumTime() < stop_time || stop_time < 0.0))
    {
        amr.coarseTimeStep(stop_time);
    }

    int check_int{};
    pp.get("amr.check_int", check_int);
    int plot_int{};
    pp.get("amr.plot_int", plot_int);
    if (amr.stepOfLastCheckPoint() < amr.levelSteps(0) && check_int >= 0)
    {
        amr.checkPoint();
    }

    if (amr.stepOfLastPlotFile() < amr.levelSteps(0) && plot_int >= 0)
    {
        amr.writePlotFile();
    }

    return 0;
}

int main(int argc, char *argv[])
{
    mainSetup(argc, argv);

    int status = runGRTeclyn();

    if (status == 0)
    {
        amrex::Print() << "GRETE finished.\n";
    }
    else
    {
        amrex::Print() << "GRETE failed with return code " << status << "\n";
    }

    mainFinalize();
    return status;
}
