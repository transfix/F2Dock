/*
  Copyright 2026 The University of Texas at Austin

        Advisor: Chandrajit Bajaj <bajaj@cs.utexas.edu>

  This file is part of F2Dock.

  F2Dock is free software; you can redistribute it and/or
  modify it under the terms of the GNU Lesser General Public
  License version 2.1 as published by the Free Software Foundation.

  F2Dock is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
  Lesser General Public License for more details.

  You should have received a copy of the GNU Lesser General Public
  License along with this library; if not, write to the Free Software
  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301 USA
*/

#pragma once

#include <stdexcept>
#include <string>

namespace f2dock {

// Thrown where the engine and its filters used to call exit(). An unreadable
// PQR file, a parameter file missing its QUAD keys or an allocation the code
// cannot carry on without used to end the process; in a library that means
// one bad job kills its host, so they now throw this instead.
//
// It derives from std::runtime_error, so a host that catches
// std::exception needs no F2Dock header to handle an engine failure, and one
// that wants to tell an engine failure from a std::bad_alloc can catch this.
//
// The message is the one the code used to print on its way out, so nothing
// a user relied on reading has been lost.
class error : public std::runtime_error {
public:
  explicit error(const std::string &what_arg) : std::runtime_error(what_arg) {}
  explicit error(const char *what_arg) : std::runtime_error(what_arg) {}
};

} // namespace f2dock
