## Copyright (C) 2014(-2026) Reinhard <octave-user@a1.net>
##
## This program is free software; you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation; either version 3 of the License, or
## (at your option) any later version.
##
## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program; If not, see <http://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftypefn {Function File} [@var{mat_ass}] = mbdyn_post_load_fem_data(@var{filename})
## @var{mat_ass} @dots{} Finite element matrices
##
## Load data from a FEM input file for MBDyn's model element.
## @end deftypefn

function mat_ass = mbdyn_post_load_fem_data(filename)
  if (nargin ~= 1 || ~ischar(filename) || nargout > 1)
    print_usage();
  endif

  fd = -1;
  NODES = int32(0);
  MODES = int32(0);
  mat_ass = struct();

  unwind_protect
    [fd, msg] = fopen(filename, "rt");

    if (fd == -1)
      error("failed to open file \"%s\": %s", filename, msg);
    endif

    while (true)
      line = fgetl(fd);

      if (~ischar(line))
        break;
      endif

      switch (line)
        case "** RECORD GROUP 1, HEADER"
          line = fgetl(fd);

          if (~ischar(line))
            break;
          endif

          [REV, NODES, MODES, COUNT] = fscanf(fd, "%s %d %d %d %d %d", "C");
        case "** RECORD GROUP 9, MODAL MASS MATRIX"
          mat_ass.Mred = fem_read_matrix(fd, MODES, MODES);
        case "** RECORD GROUP 10, MODAL STIFFNESS MATRIX"
          mat_ass.Kred = fem_read_matrix(fd, MODES, MODES);
        case "** RECORD GROUP 13, MODAL DAMPING MATRIX"
          mat_ass.Dred = fem_read_matrix(fd, MODES, MODES);
        case "** RECORD GROUP 12, RIGID BODY INERTIA MATRIX"
          mat_ass.dm = fem_read_matrix(fd, 1, 1);
          Xgc = fem_read_matrix(fd, 1, 3).';
          Jgc = fem_read_matrix(fd, 3, 3);
          mat_ass.S = Xgc * mat_ass.dm;
          mat_ass.J = Jgc - (skew(Xgc) * skew(Xgc)) * mat_ass.dm;
        case "** RECORD GROUP 14, INVARIANT 3"
          mat_ass.Inv3 = fem_read_matrix(fd, 3, MODES);
      endswitch
    endwhile
  unwind_protect_cleanup
    if (fd ~= -1)
      fclose(fd);
    endif
  end_unwind_protect
endfunction

function A = fem_read_matrix(fd, NR, NC)
  A = fscanf(fd, "%g", [NR, NC]);
endfunction
