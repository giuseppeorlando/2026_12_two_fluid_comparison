// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2026
//
#pragma once

#include <samurai/bc.hpp>

#include "flux_base.hpp"

// Default boundary condition: the value computed by the user-provided functor (or the constant values)
// is imposed in all the ghost cells needed by the numerical flux (one at first order, two with ORDER_2).
// Shared by all test cases
//
template<class Field>
struct Default: public samurai::Bc<Field> {
  INIT_BC(Default, samurai::flux_stencil_size)

  inline stencil_t get_stencil(constant_stencil_size_t) const override {
    return samurai::line_stencil_from<Field::dim, 0, samurai::flux_stencil_size>
           (1 - static_cast<int>(samurai::flux_stencil_size/2));
  }

  inline apply_function_t get_apply_function(constant_stencil_size_t, const direction_t&) const override {
    return [](Field& U, const stencil_cells_t& cells, const value_t& value) {
      for(std::size_t i = samurai::flux_stencil_size/2; i < samurai::flux_stencil_size; ++i) {
        U[cells[i]] = value;
      }
    };
  }
};
