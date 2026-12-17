// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2026
//
#pragma once

#include <memory>
#include <stdexcept>
#include <string>

#include "test_case.hpp"

#include "cases/riemann_1d/riemann_1d.hpp"

/**
 * Create the test case from its name and its parameter file (both read from the main input file).
 * To add a new test case:
 *   1. create cases/my_case/my_case.hpp (and my_case.json) implementing TestCase<Field>;
 *   2. include it above;
 *   3. add the corresponding branch below.
 */
template<class Field>
std::unique_ptr<TestCase<Field>> make_test_case(const std::string& name_tc,
                                                const std::string& param_file) {
  if constexpr(Field::dim == 1) {
    if(name_tc == "riemann_1d") {
      return std::make_unique<Riemann1D<Field>>(param_file);
    }
  }

  throw std::invalid_argument("make_test_case: unknown test case '" + name_tc + "' in " +
                              std::to_string(Field::dim) + "D");
}
