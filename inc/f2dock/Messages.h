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

#include <ostream>
#include <sstream>
#include <string>
#include <string_view>

namespace f2dock {

enum class severity {
  info,    // progress and the parameter echo: what the engine is doing
  warning, // something is off but the job goes on
  error    // the job is failing; usually followed by a throw
};

// Where a job's messages go.
//
// The engine wrote its messages straight to the console -- 383 `printf` calls,
// and a `printError` that wrote to `std::cerr` -- with no way for a host to
// capture, suppress or redirect them. That is the same shape of problem as the
// per-process state #44 moved onto the job: the destination was fixed at the
// call site, so every job in a process shared it. A job's messages now go to
// the sink its `DOCK_CONTEXT` carries.
//
// This is deliberately not a logging framework: no levels to configure, no
// sinks to compose, no formatting of its own. It is the narrowest thing that
// lets a host take the output -- one call, a severity, and a line of text the
// engine has already formatted. A host that wants `app.log()` writes four
// lines; one that wants to count warnings writes fewer.
//
// Threading: `message()` is called from the worker threads a job spawns, not
// only from the thread that started it, so an implementation must be safe to
// call from several threads at once. The default below is, because it writes
// through stdio, which serialises.
class message_sink {
public:
  virtual ~message_sink() = default;

  // `text` is the whole message, already formatted, and carries its own
  // newlines -- the engine's messages are not all one line, and some are
  // written in pieces, so a sink that adds a line ending of its own will not
  // reproduce the engine's output.
  virtual void message(severity level, std::string_view text) = 0;
};

// Send `text` to `sink`, or to the console when `sink` is null.
//
// A null sink writes exactly what the code wrote before: `info` to stdout,
// `warning` and `error` to stderr, with no decoration. That is what keeps the
// command line's output unchanged while the engine stops writing to it
// directly, and it is why nothing has to install a sink to keep working.
void say(message_sink *sink, severity level, std::string_view text);

// The same, with `printf` formatting. The format strings are the engine's own,
// kept as they were so the bytes do not change; the destination is what this
// increment changes.
void sayf(message_sink *sink, severity level, const char *format, ...)
#ifdef __GNUC__
    __attribute__((format(printf, 3, 4)))
#endif
    ;

// `severity::info`, which is what most of the engine's writes are.
void sayf(message_sink *sink, const char *format, ...)
#ifdef __GNUC__
    __attribute__((format(printf, 2, 3)))
#endif
    ;

// A message written with `operator<<`, for the engine's `std::cout` chains.
//
// `sayf` reproduces a `printf` call exactly because the call site carries the
// format string. A `std::cout` chain carries none: the formatting lives in
// `operator<<`, so rewriting one as `sayf` means choosing a specifier per
// value. That is how a `%d` ends up in front of a `long`; and for a `double`
// it is worse than it looks, because `std::cout << 1.5` writes `1.5` while
// `printf("%lf", 1.5)` writes `1.500000` -- `operator<<` defaults to six
// *significant* digits where `%lf` means six *decimal places*, so the obvious
// specifier is the wrong one. This keeps the chain instead, so the bytes stay
// what they were by construction rather than by a specifier someone chose.
//
// The message reaches the sink when the object dies, at the end of the full
// expression:
//
//     saying(sink) << "x = " << x << "\n";
//
// A chain that writes nothing sends nothing, so a guard around the write can
// stay a guard around the write.
//
// Threading: each message is built in its own buffer and handed to the sink in
// one call, so two threads writing at once interleave whole messages, not
// characters -- which is what `std::cout` did not guarantee.
class message_stream {
public:
  message_stream(message_sink *sink, severity level);
  ~message_stream();

  // Copying would send the message twice. `saying()` returns one by value
  // anyway: C++17 elides that, so no move constructor is needed either.
  message_stream(const message_stream &) = delete;
  message_stream &operator=(const message_stream &) = delete;

  template <class T> message_stream &operator<<(const T &value) {
    buffer_ << value;
    return *this;
  }

  // `std::endl` and the other `std::ostream` manipulators, so a converted
  // chain keeps whatever it ended with.
  message_stream &operator<<(std::ostream &(*manipulator)(std::ostream &)) {
    manipulator(buffer_);
    return *this;
  }

private:
  message_sink *sink_;
  severity level_;
  std::ostringstream buffer_;
};

// Start a message. `severity::info` is what the engine's `std::cout` writes
// are; its `std::cerr` ones are mostly `warning`, the job going on without
// whatever failed.
inline message_stream saying(message_sink *sink,
                             severity level = severity::info) {
  return message_stream(sink, level);
}

} // namespace f2dock
