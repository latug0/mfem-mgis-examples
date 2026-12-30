/*!
 * \file   MFront/ALFENI_HardeningModulus.hxx
 * \brief  Hardening modulus of ALFENI as a function of the temperature
 * \copyright Copyright (C) 2021-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#pragma once

inline double computeHardeningModulus(const double T_actuelle) {
  double H = 1500e6;

  if (T_actuelle > 573.15) {
    H -= 1.5e6 * (T_actuelle - 573.15);
  }

  if (H < 100e6) {
    H = 100e6;
  }

  return H;
}