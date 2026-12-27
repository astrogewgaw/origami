// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_PORT_H_
#define ORIGAMI_PORT_H_

// Wrappers for the compiler extensions that origami uses. Use these instead of
// the extensions themselves, so that porting to another compiler only requires
// changes here. (OpenMP is wrapped in parallel.h.)

// Promises that a pointer does not alias any other pointer in its scope.
#define ORIGAMI_RESTRICT __restrict__

namespace origami {

// Signed 128-bit integer.
using int128 = __int128;

}  // namespace origami

#endif  // ORIGAMI_PORT_H_
