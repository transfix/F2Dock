/*
  Copyright 2026 The University of Texas at Austin

  This file is part of F2Dock.

  F2Dock is free software; you can redistribute it and/or
  modify it under the terms of the GNU Lesser General Public
  License version 2.1 as published by the Free Software Foundation.
*/

// A docking run's results as data, and the legacy `.out` table as a function
// over that data (ROADMAP §3.2 F1, "results by value").
//
// The engine used to know its results only as bytes: printIntermediateStats
// drained the pose heap and printf'd each row, so a host that wanted the poses
// had to let the engine write a file and parse it back. The poses and the
// statistics now exist as cvc::mol::dock_results, and writing the file is
// write_pose_row over what is already in that struct.
//
// The types are libcvc's (cvc/mol/dock.h, T4), not a second set of F2Dock's
// own: cvc::mol::dock_pose was written from this very writer, so the fields
// line up, and a host, arimol and pycvc all already know them.
//
// THE STRUCT HOLDS WHAT THE FILE CARRIES, with two qualifications.
//
// The scores the table scales are divided by the run's functionScaleFactor,
// which dock_statistics::score_scale records -- but vdw, clashes, pgsol,
// pgsolh and del_disp_e are printed raw and stored raw, as the table has
// always printed them. Multiplying those five by score_scale recovers nothing.
//
// And the file's header and footer carry statistics this writer never sees:
// the input parameter block, the second protein's centers, and the computation
// and total times. Those are the caller's to fill, so read_dock_results
// returns more of dock_statistics than a collecting run fills in.

#ifndef F2DOCK_RESULTS_H
#define F2DOCK_RESULTS_H

#include <cstdio>

#include <cvc/mol/dock.h>

namespace f2dock {

// Writes one row of the legacy pose table: the scores, then the twelve
// transform values, then the conformation and RMSD, in the widths the engine
// has always used. `breakDownScores` picks the 32-column layout (each of the
// six real/imaginary components of its own) over the 29-column one.
//
// No newline is written after the row: the next row opens with one, exactly as
// the hand-written fprintf pair did, so the file ends without a trailing
// newline as it always has.
void write_pose_row(FILE *fp, const cvc::mol::dock_pose &pose,
                    bool breakDownScores);

} // namespace f2dock

#endif // F2DOCK_RESULTS_H
