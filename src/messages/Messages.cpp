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

#include "f2dock/Messages.h"

#include <cstdarg>
#include <cstdio>
#include <vector>

namespace f2dock {

namespace {

// Format into a string the way the call site's printf would have, with no
// length limit: the engine prints parameter echoes and file paths, and a
// truncated path is worse than none.
std::string formatted(const char *format, va_list args) {
  va_list measuring;
  va_copy(measuring, args);
  const int n = std::vsnprintf(nullptr, 0, format, measuring);
  va_end(measuring);

  if (n < 0)
    return std::string();

  std::vector<char> buffer(static_cast<std::size_t>(n) + 1);
  std::vsnprintf(buffer.data(), buffer.size(), format, args);
  return std::string(buffer.data(), static_cast<std::size_t>(n));
}

} // namespace

void say(message_sink *sink, severity level, std::string_view text) {
  if (sink != nullptr) {
    sink->message(level, text);
    return;
  }

  // No sink: write where this message was written before. stdout and stderr
  // are both flushed, because the engine's progress output was interleaved
  // with its errors and a reader relied on seeing them in order.
  std::FILE *stream = (level == severity::info) ? stdout : stderr;
  std::fwrite(text.data(), 1, text.size(), stream);
  std::fflush(stream);
}

void sayf(message_sink *sink, severity level, const char *format, ...) {
  va_list args;
  va_start(args, format);
  const std::string text = formatted(format, args);
  va_end(args);
  say(sink, level, text);
}

void sayf(message_sink *sink, const char *format, ...) {
  va_list args;
  va_start(args, format);
  const std::string text = formatted(format, args);
  va_end(args);
  say(sink, severity::info, text);
}

message_stream::message_stream(message_sink *sink, severity level)
    : sink_(sink), level_(level) {}

message_stream::~message_stream() {
  // `str()` copies; the alternative is `view()`, which would be a dangling
  // view once this buffer is gone -- `say` may hand it to a sink that stores
  // it. A message is a line of text, so the copy is not worth avoiding.
  const std::string text = buffer_.str();
  if (!text.empty())
    say(sink_, level_, text);
}

} // namespace f2dock
