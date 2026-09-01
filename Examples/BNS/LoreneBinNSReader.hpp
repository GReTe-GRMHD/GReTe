/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef BNS_LORENEBINNSREADER_HPP_
#define BNS_LORENEBINNSREADER_HPP_

#include "LoreneBinNSData.hpp"

namespace bns
{

//! Thin RAII bridge to LORENE's Lorene::Bin_NS.  This is the only
//! declaration the rest of GReTe sees; <bin_ns.h> is confined to the .cpp
//! (and only under -DHAVE_LORENE).  Coordinates are in km.
//! Throws std::runtime_error on any failure (missing file, LORENE read
//! error, or a build without LORENE).
LoreneBinNSData read_lorene_bin_ns(int npoints, const double *x_km,
                                   const double *y_km, const double *z_km,
                                   const char *filename);

} // namespace bns

#endif /* BNS_LORENEBINNSREADER_HPP_ */
