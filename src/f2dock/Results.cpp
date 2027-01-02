/*
  Copyright 2026 The University of Texas at Austin

  This file is part of F2Dock.

  F2Dock is free software; you can redistribute it and/or
  modify it under the terms of the GNU Lesser General Public
  License version 2.1 as published by the Free Software Foundation.
*/

#include "f2dock/Results.h"

#include <cstddef>

namespace f2dock {

void write_pose_row(FILE *fp, const cvc::mol::dock_pose &pose,
                    bool breakDownScores) {
  if (fp == nullptr)
    return;

  // The two layouts the table has always had. The widths, the order and the
  // leading newline are the hand-written fprintf pair's, character for
  // character: the integration goldens compare these bytes.
  if (!breakDownScores) {
    // 29 columns. The third score column carries the total imaginary value,
    // not the skin-core real one, even though the header calls it `scr` --
    // which is what the file has always said, so it is what is read back.
    fprintf(fp,
            "\n%6d %16.5lf %16.5lf %16.5lf %16.5lf %16.5lf %20.5lf "
            "%20.5lf %20.5lf %20.5lf %16.5lf %10d %20.5lf %20.5lf "
            "%20.5lf ",
            pose.rank, pose.score, pose.shape, pose.ssr, pose.ccr, pose.scr,
            pose.elec, pose.hbond, pose.hydrophobicity,
            pose.simple_complementarity, pose.vdw, pose.clashes, pose.pgsol,
            pose.pgsolh, pose.del_disp_e);
  } else {
    // 32 columns: each of the three real and three imaginary components.
    fprintf(fp,
            "\n%6d %16.5lf %16.5lf %16.5lf %16.5lf %16.5lf %16.5lf "
            "%16.5lf %16.5lf %20.5lf %20.5lf %20.5lf %20.5lf "
            "%16.5lf %10d %20.5lf %20.5lf %20.5lf ",
            pose.rank, pose.score, pose.shape, pose.ssr, pose.ccr, pose.scr,
            pose.ssi, pose.cci, pose.sci, pose.elec, pose.hbond,
            pose.hydrophobicity, pose.simple_complementarity, pose.vdw,
            pose.clashes, pose.pgsol, pose.pgsolh, pose.del_disp_e);
  }

  // mat1 .. mat12, row major: three of the rotation and a translation per row.
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 4; j++)
      fprintf(fp, "%9.3f ",
              pose.transform[static_cast<std::size_t>(4 * i + j)]);

  fprintf(fp, "%2d %9.2f", pose.conformation, pose.rmsd);
}

} // namespace f2dock
