/*
  Copyright 2011 The University of Texas at Austin

        Authors: Rezaul Alam Chowdhury <shaikat@cs.utexas.edu>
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

#ifndef UTILS_H

#define UTILS_H

#include <iostream>
#include <vector>
#include <string>
#include <format>
#include <math.h>
#include <cstdlib>
#include <cstring>
#include <pthread.h>

#if !defined(__APPLE__)
#include <malloc.h>
#endif

#include <stdarg.h>
#include <time.h>

#ifdef _WIN32
#include <sys/types.h>
#include <sys/timeb.h>
#else
#include <sys/time.h>
#endif

#ifdef freeMem
#undef freeMem
#endif
#define freeMem(ptr)                                                           \
  {                                                                            \
    if (ptr != NULL)                                                           \
      free(ptr);                                                               \
  }

#ifdef zeroIfLess
#undef zeroIfLess
#endif
#define zeroIfLess(a, b) (((a) < (b)) ? 0 : 1)

// Applies the 3x4 transform in `m` to (ox, oy, oz), writing (nx, ny, nz).
//
// This was a function-like macro called `transform`. Docking.h includes this
// header, so every translation unit in the engine had `transform` defined as a
// macro -- and any header parsed afterwards that declared a `transform` of its
// own failed to compile. <algorithm> declares std::transform, so the first
// standard header to be included after Docking.h broke the build:
// cvc/core/param_table.h was the one that found it, with 26 errors inside
// MSVC's <algorithm> and none in F2Dock's own sources.
//
// A function template keeps the macro's arithmetic exactly, including its
// implicit conversion on assignment, and does not take the name away from
// anybody else.
template <class T, class M, class U>
inline void transformPoint(T ox, T oy, T oz, const M *m, U &nx, U &ny, U &nz) {
  nx = ox * m[0] + oy * m[1] + oz * m[2] + m[3];
  ny = ox * m[4] + oy * m[5] + oz * m[6] + m[7];
  nz = ox * m[8] + oy * m[9] + oz * m[10] + m[11];
}

#ifndef M_PI
#define M_PI 3.1415926535897932384626433832795
#endif

namespace f2dock {
class message_sink;
} // namespace f2dock

#ifndef INV_SQRT_TWO
#define INV_SQRT_TWO 0.70710678118654752440084436210485
#endif

void printError(const std::string &msg);

// f_printf writes `msg` to `fp` and reports it to `sink`, which is how a host
// embedding the engine sees the results file as it is written. It used to echo
// to std::cout, so the echo could not be captured, suppressed or redirected --
// the same problem #47 solved for the engine's own messages.
//
// A null sink writes to stdout exactly as before, so the command line's output
// is unchanged. The sink is declared, not included: utils.h is pulled in by
// libraries that do not all have inc/ on their include path, and a forward
// declaration needs none.
void f_printf(f2dock::message_sink *sink, FILE *fp, const std::string &msg);
double getTime(void);
int skipWhiteSpaces(char *buf, int i);
int skipInitial(char *s1, char *s2, char *p);
int getInt(char *buf, int i, int *v);
int getDouble(char *buf, int i, double *v);
bool getDoublesInRange(char *buf, int i1, int i2, double *v);
int getAlphaString(char *buf, int i, char *s);
int getString(char *buf, int i, char *s);

#endif
