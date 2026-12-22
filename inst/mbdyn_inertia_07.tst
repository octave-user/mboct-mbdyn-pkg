%!test
%! try
%!   pkg load mbdyn_util_oct;
%!   pkg load mboct-fem-pkg;
%!   filename = "";
%!                                 %unwind_protect
%!   filename = tempname();
%!   if (ispc())
%!     filename(filename == "\\") = "/";
%!   endif
%!   SI_unit_meter = 1e-3;
%!   SI_unit_second = 1e-3;
%!   SI_unit_kilogram = 1e-3;
%!   SI_unit_newton = SI_unit_kilogram * SI_unit_meter / SI_unit_second^2;
%!   SI_unit_pascal = SI_unit_newton / SI_unit_meter^2;
%!   SI_unit_rad = 1;
%!   Zeta = -70 * pi / 180;
%!   Psi = 30 * pi / 180;
%!   gn = 9.81 / (SI_unit_meter / SI_unit_second^2);
%!   g = gn * [cos(Zeta) * cos(Psi); cos(Zeta) * sin(Psi); sin(Zeta)];
%!   a = 50e-3 / SI_unit_meter;
%!   b = 10e-3 / SI_unit_meter;
%!   c = 2e-3 / SI_unit_meter;
%!   d = 0e-3 / SI_unit_meter;
%!   d1 = 8e-3 / SI_unit_meter;
%!   l1 = 9e-3 / SI_unit_meter;
%!   cgx = 5e-3 / SI_unit_meter;
%!   cgy = 2e-3 / SI_unit_meter;
%!   cgz = 3e-3 / SI_unit_meter;
%!   h = 2e-3 / SI_unit_meter;
%!   rho = 2700 / (SI_unit_kilogram / SI_unit_meter^3);
%!   m1 = rho * a * b * c;
%!   J1 = diag(m1 * [b^2 + c^2, a^2 + c^2, a^2 + b^2] / 12);
%!   m2 = -d1^2 * pi / 4 * c * rho;
%!   J2 = diag(m2 * [repmat((3 * (d1 / 2)^2 + c^2) / 12, 1, 2), (d1 / 2)^2 / 2]);
%!   cg2 = [l1; 0; 0];
%!   m3 = 1.5e-3 / SI_unit_kilogram;
%!   J3 = diag([1e-8, 2e-8, 3e-8]) / (SI_unit_kilogram * SI_unit_meter^2);
%!   cg3 = [l1; 0; 0];
%!   m4 = m3;
%!   J4 = J3;
%!   cg4 = [-l1; 0; 0];
%!   m = m1 + 2 * m2 + m3 + m4;
%!   Jcg = J1 + 2 * (J2 - m2 * skew(cg2)^2) + J3 - m3 * skew(cg3)^2 + J4 - m4 * skew(cg4)^2;
%!   X0 = [3e-3; 7e-3; 5e-3] / SI_unit_meter;
%!   N = 5000;
%!   t1 = 0.01 / SI_unit_second;
%!   t2 = 10 / SI_unit_second;
%!   V0 = zeros(3, 1);
%!   W0 = zeros(3, 1);
%!   cg = [cgx; cgy; cgz];
%!   alpha = [10; 20; 30] * pi / 180;
%!   R0 = euler123_to_rotation_matrix(alpha);
%!   V0cg = cross(W0, R0 * cg) + V0;
%!   S = m * cg;
%!   J = Jcg - skew(cg) * skew(cg) * m;
%!   Wkin = 0.5 * (V0cg.' * m * V0cg + W0.' * R0 * Jcg * R0.' * W0);
%!   Wpot = -g.' * (m * X0 + R0 * S);
%!   tolm = 1e-4;
%!   tolWabs = 2e-4;
%!   tolWrel = 1e-6;
%!   tolWmbd = 5e-3;
%!   options.interactive = false;
%!   options.plot = false;
%!   options.verbose = false;
%!   options.number_of_threads = mbdyn_solver_num_threads_default();
%!   if (options.plot)
%!     close all;
%!   endif
%!   fd = -1;
%!   filename_geo = [filename, "_gmsh.geo"];
%!   unwind_protect
%!     [fd, msg] = fopen(filename_geo, "w");
%!     if (fd == -1)
%!       error("failed to open file \"%s\"", filename_geo);
%!     endif
%!     fprintf(fd, "a = %.16e;\n", a);
%!     fprintf(fd, "b = %.16e;\n", b);
%!     fprintf(fd, "c = %.16e;\n", c);
%!     fprintf(fd, "h = %.16e;\n", h);
%!     fprintf(fd, "cgx = %.16e;\n", cgx);
%!     fprintf(fd, "cgy = %.16e;\n", cgy);
%!     fprintf(fd, "cgz = %.16e;\n", cgz);
%!     fprintf(fd, "l1 = %.16e;\n", l1);
%!     fprintf(fd, "d1 = %.16e;\n", d1);
%!     fputs(fd, "SetFactory(\"OpenCASCADE\");\n");
%!     fputs(fd, "Point(1)  = {cgx - 0.5 * a, cgy - 0.5 * b, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(2)  = {cgx - 0.5 * a, cgy + 0.5 * b, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(3)  = {cgx + 0.5 * a, cgy + 0.5 * b, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(4)  = {cgx + 0.5 * a, cgy - 0.5 * b, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(5)  = {cgx + l1,            cgy,            cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(6)  = {cgx - l1,            cgy,            cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(7)  = {cgx + l1,            cgy - 0.5 * d1, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(8)  = {cgx + l1 + 0.5 * d1, cgy,            cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(9)  = {cgx + l1,            cgy + 0.5 * d1, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(10) = {cgx + l1 - 0.5 * d1, cgy,            cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(11) = {cgx - l1,            cgy - 0.5 * d1, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(12) = {cgx - l1 + 0.5 * d1, cgy,            cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(13) = {cgx - l1,            cgy + 0.5 * d1, cgz - 0.5 * c};\n");
%!     fputs(fd, "Point(14) = {cgx - l1 - 0.5 * d1, cgy,            cgz - 0.5 * c};\n");
%!     fputs(fd, "Line(1) = {1, 2};\n");
%!     fputs(fd, "Line(2) = {2, 3};\n");
%!     fputs(fd, "Line(3) = {3, 4};\n");
%!     fputs(fd, "Line(4) = {4, 1};\n");
%!     fputs(fd, "Circle(5) = {7, 5, 8};\n");
%!     fputs(fd, "Circle(6) = {8, 5, 9};\n");
%!     fputs(fd, "Circle(7) = {9, 5, 10};\n");
%!     fputs(fd, "Circle(8) = {10, 5, 7};\n");
%!     fputs(fd, "Circle(9) = {11, 6, 12};\n");
%!     fputs(fd, "Circle(10) = {12, 6, 13};\n");
%!     fputs(fd, "Circle(11) = {13, 6, 14};\n");
%!     fputs(fd, "Circle(12) = {14, 6, 11};\n");
%!     fputs(fd, "Curve Loop(1) = {1, 2, 3, 4};\n");
%!     fputs(fd, "Curve Loop(2) = {5, 6, 7, 8};\n");
%!     fputs(fd, "Curve Loop(3) = {9, 10, 11, 12};\n");
%!     fputs(fd, "Plane Surface(1) = {1, 2, 3};\n");
%!     fputs(fd, "v1 = Extrude{0,0,c}{Surface{1};};\n");
%!     fputs(fd, "Physical Volume(1) = {v1[1]};\n");
%!     fputs(fd, "Physical Surface(1) = {v1[2]};\n");
%!     fputs(fd, "Physical Surface(2) = {v1[4]};\n");
%!     fputs(fd, "Physical Surface(3) = {7, 8, 9, 6};\n");
%!     fputs(fd, "Physical Surface(4) = {11, 12, 13, 10};\n");
%!     fputs(fd, "MeshSize{PointsOf{Volume{v1[1]};}} = h;\n");
%!     fputs(fd, "Mesh.SecondOrderIncomplete = 1;\n");
%!     fputs(fd, "Mesh.ElementOrder = 2;\n");
%!   unwind_protect_cleanup
%!     if (fd ~= -1)
%!       fclose(fd);
%!     endif
%!     fd = -1;
%!   end_unwind_protect
%!   if (options.interactive)
%!     pid = spawn("gmsh", {filename_geo});
%!     status = spawn_wait(pid);
%!     return
%!   endif
%!   pid = spawn("gmsh", {"-format", "msh2", ...
%!                        "-3", ...
%!                        filename_geo, ...
%!                        "-o", [filename, ".msh"]});
%!   status = spawn_wait(pid);
%!   if (status ~= 0)
%!     warning("gmsh failed with status %d", status);
%!   endif
%!   opt_msh.elem_type = {"tet10", "tria6"};
%!   mesh = fem_pre_mesh_reorder(fem_pre_mesh_import([filename, ".msh"], "gmsh", opt_msh));
%!   mesh.material_data.E = 700e6 / SI_unit_pascal;
%!   mesh.material_data.nu = 0.3;
%!   mesh.material_data.rho = rho;
%!   mesh.material_data.beta = 1e-6 / SI_unit_second;
%!   mesh.materials.tet10 = zeros(rows(mesh.elements.tet10), 1, "int32");
%!   grp_idx_beam = find([[mesh.groups.tet10].id] == 1);
%!   grp_idx_clamp = find([[mesh.groups.tria6].id] == 1);
%!   mesh.materials.tet10(mesh.groups.tet10(grp_idx_beam).elements) = 1;
%!   cms_opt.number_of_threads = options.number_of_threads;
%!   cms_opt.nodes.modal.number = rows(mesh.nodes) + 3;
%!   cms_opt.nodes.modal.name = "node_id_modal";
%!   cms_opt.nodes.interfaces(1).number = rows(mesh.nodes) + 1;
%!   cms_opt.nodes.interfaces(1).name = "node_id_interface1";
%!   cms_opt.nodes.interfaces(2).number = rows(mesh.nodes) + 2;
%!   cms_opt.nodes.interfaces(2).name = "node_id_interface2";
%!   mesh.nodes(cms_opt.nodes.modal.number, 1:3) = [0, 0, 0];
%!   mesh.nodes(cms_opt.nodes.interfaces(1).number, 1:3) = [ l1 + cgx, cgy, cgz];
%!   mesh.nodes(cms_opt.nodes.interfaces(2).number, 1:3) = [-l1 + cgx, cgy, cgz];
%!   mesh.elements.rbe3 = fem_pre_mesh_rbe3_from_surf(mesh, ...
%!                                                    [3, 4, 1], ...
%!                                                    [cms_opt.nodes.interfaces(1).number, ...
%!                                                     cms_opt.nodes.interfaces(2).number, ...
%!                                                     cms_opt.nodes.modal.number], ...
%!                                                    "tria6");
%!   mesh.elements.bodies(1).nodes = cms_opt.nodes.interfaces(1).number;
%!   mesh.elements.bodies(1).m = m3;
%!   mesh.elements.bodies(1).J = J3;
%!   mesh.elements.bodies(1).lcg = cg + cg3 - mesh.nodes(mesh.elements.bodies(1).nodes, 1:3).';
%!   mesh.elements.bodies(2).nodes = cms_opt.nodes.interfaces(2).number;
%!   mesh.elements.bodies(2).m = m4;
%!   mesh.elements.bodies(2).J = J4;
%!   mesh.elements.bodies(2).lcg = cg + cg4 - mesh.nodes(mesh.elements.bodies(2).nodes, 1:3).';
%!   cms_opt.refine_max_iter = 30;
%!   cms_opt.pre_scaling = false;
%!   cms_opt.solver = "pardiso";
%!   cms_opt.modes.number = 40;
%!   cms_opt.tolerance_tau = -1;
%!   cms_opt.element.name = "elem_id_modal";
%!   cms_opt.create_binary = true;
%!   cms_opt.use_binary = true;
%!   cms_opt.update_binary = true;
%!   cms_opt.invariants = true;
%!   load_case_dof.locked_dof = false(size(mesh.nodes));
%!   bearing_surf(1).group_idx = 3;
%!   bearing_surf(1).group_id_interface = 103;
%!   bearing_surf(1).material_id_interface = int32(2);
%!   bearing_surf(1).name = "bearing1";
%!   bearing_surf(1).bearing = "elem_id_bearing1";
%!   bearing_surf(1).options.reference_pressure = 1e6;
%!   bearing_surf(1).options.number_of_nodes_x = 10;
%!   bearing_surf(1).options.number_of_nodes_z = 5;
%!   bearing_surf(1).options.number_of_modes = 5;
%!   bearing_surf(1).options.bearing_type = "shell";
%!   bearing_surf(1).options.matrix_type = "modal substruct total";
%!   bearing_surf(1).options.interpolate_interface = false;
%!   bearing_surf(1).options.bearing_model = "EHD/FE";
%!   bearing_surf(1).r = 0.5 * d1;
%!   bearing_surf(1).w = c;
%!   bearing_surf(1).X0 = mesh.nodes(cms_opt.nodes.interfaces(1).number, 1:3).';
%!   bearing_surf(1).R = eye(3);
%!   bearing_surf(1).relative_tolerance = 0;
%!   bearing_surf(1).absolute_tolerance = 1e-3 * 0.5 * d1;
%!   bearing_surf(1).master_node_no = cms_opt.nodes.interfaces(1).number;
%!   bearing_surf(2).group_idx = 4;
%!   bearing_surf(2).group_id_interface = 104;
%!   bearing_surf(2).material_id_interface = int32(2);
%!   bearing_surf(2).name = "bearing2";
%!   bearing_surf(2).bearing = "elem_id_bearing2";
%!   bearing_surf(2).options.reference_pressure = 1e6;
%!   bearing_surf(2).options.number_of_nodes_x = 10;
%!   bearing_surf(2).options.number_of_nodes_z = 5;
%!   bearing_surf(2).options.number_of_modes = 5;
%!   bearing_surf(2).options.bearing_type = "shell";
%!   bearing_surf(2).options.matrix_type = "modal substruct total";
%!   bearing_surf(2).options.interpolate_interface = false;
%!   bearing_surf(2).options.bearing_model = "EHD/FE";
%!   bearing_surf(2).r = 0.5 * d1;
%!   bearing_surf(2).w = c;
%!   bearing_surf(2).X0 = mesh.nodes(cms_opt.nodes.interfaces(2).number, 1:3).';
%!   bearing_surf(2).R = eye(3);
%!   bearing_surf(2).relative_tolerance = 0;
%!   bearing_surf(2).absolute_tolerance = 1e-3 * 0.5 * d1;
%!   bearing_surf(2).master_node_no = cms_opt.nodes.interfaces(1).number;
%!   [cms_data.mesh, ...
%!    cms_data.mat_ass, ...
%!    cms_data.dof_map, ...
%!    cms_data.cms_opt, ...
%!    comp_mat, ...
%!    bearing_surf, ...
%!    cms_data.sol_eig, ...
%!    cms_data.cond_info] = fem_ehd_pre_comp_mat_linear_mesh(mesh, load_case_dof, cms_opt, bearing_surf);
%!   fem_ehd_pre_comp_mat_linear_mesh_cond_rpt(cms_data.cond_info);
%!   fem_cms_export(filename, cms_data.mesh, cms_data.dof_map, cms_data.mat_ass, cms_data.cms_opt);
%!   mesh.elements.joints(1).nodes = cms_opt.nodes.interfaces(1).number;
%!   mesh.elements.joints(1).C = eye(6);
%!   load_case_stat_dof.locked_dof = false(size(mesh.nodes));
%!   dof_map = fem_ass_dof_map(mesh, load_case_stat_dof);
%!   load_case_stat.g = R0.' * g;
%!   [mat_ass.M, ...
%!    mat_ass.D, ...
%!    mat_ass.K, ...
%!    mat_ass.R, ...
%!    mat_ass.mat_info, ...
%!    mat_ass.mesh_info] = fem_ass_matrix(mesh, ...
%!                                        dof_map, ...
%!                                        [FEM_MAT_MASS, ...
%!                                         FEM_MAT_DAMPING, ...
%!                                         FEM_MAT_STIFFNESS, ...
%!                                         FEM_VEC_LOAD_CONSISTENT], ...
%!                                        load_case_stat);
%!   sol_stat = fem_sol_static(mesh, dof_map, mat_ass);
%!   [sol_stat.Wpot, ...
%!    sol_stat.Wtau] = fem_ass_matrix(mesh, ...
%!                                    dof_map, ...
%!                                    [FEM_SCA_POTENTIAL_ENERGY_RE, ...
%!                                     FEM_SCA_STRAIN_ENERGY_RE], ...
%!                                    load_case_stat, ...
%!                                    sol_stat);
%!   sol_stat.Wpot += Wpot;
%!   sol_tran.t = linspace(0, t1, N + 2);
%!   dt = sol_tran.t(2) - sol_tran.t(1);
%!   opt_tran.pre_scaling = true;
%!   opt_tran.refine_max_iter = int32(100);
%!   sol_tran.def = sol_tran.vel = sol_tran.acc = zeros(rows(mesh.nodes), columns(mesh.nodes), numel(sol_tran.t));
%!   sol_tran.Pdiss = zeros(1, numel(sol_tran.t) - 1);
%!   U = Udot = zeros(dof_map.totdof, 1);
%!   [tran_data, Uddot, res_err] = fem_sol_transient_init2(dof_map, mat_ass, dt, opt_tran, U, Udot, mat_ass.R);
%!   for i=1:numel(sol_tran.t)
%!     fprintf(stderr, "Step(%d): %g\n", i, res_err);
%!     sol_tran.def(:, :, i) = fem_post_def_nodal(mesh, dof_map, U);
%!     sol_tran.vel(:, :, i) = fem_post_def_nodal(mesh, dof_map, Udot);
%!     sol_tran.acc(:, :, i) = fem_post_def_nodal(mesh, dof_map, Uddot);
%!     if (i < numel(sol_tran.t))
%!       Udot_i = 0.5 * Udot;
%!       [U, Udot, Uddot, res_err] = fem_sol_transient_step(U, Udot, Uddot, mat_ass.R, tran_data);
%!       Udot_i += 0.5 * Udot;
%!       sol_tran.Pdiss(i) = Udot_i.' * mat_ass.D * Udot_i;
%!     endif
%!   endfor
%!   sol_tran.Wdiss = [0, cumsum(sol_tran.Pdiss * dt)];
%!   [sol_tran.Wkin, ...
%!    sol_tran.Wpot] = fem_ass_matrix(mesh, ...
%!                                    dof_map, ...
%!                                    [FEM_SCA_KINETIC_ENERGY_RE, ...
%!                                     FEM_SCA_POTENTIAL_ENERGY_RE], ...
%!                                    repmat(load_case_stat, 1, numel(sol_tran.t)), ...
%!                                    sol_tran);
%!   sol_tran.Wtot = sol_tran.Wkin + sol_tran.Wpot + sol_tran.Wdiss;
%!   for j=1:2
%!   unwind_protect
%!     filename_mbdyn = sprintf("%s_%d.mbdyn", filename, j);
%!     [fd, msg] = fopen(filename_mbdyn, "w");
%!     if (fd == -1)
%!       error("failed to open file \"%s\": %s", filename_mbdyn, msg);
%!     endif
%!     switch (j)
%!     case 1
%!     fprintf(fd, "set: integer N = %d;\n", N);
%!     fprintf(fd, "set: real t1 = %.16e;\n", t1);
%!     case 2
%!     fprintf(fd, "set: real t2 = %.16e;\n", t2)
%!     endswitch
%!     fprintf(fd, "set: real a = %.16e;\n", a);
%!     fprintf(fd, "set: real b = %.16e;\n", b);
%!     fprintf(fd, "set: real c = %.16e;\n", c);
%!     fprintf(fd, "set: real d = %.16e;\n", d);
%!     fprintf(fd, "set: real l1 = %.16e;\n", l1);
%!     for i=1:3
%!       fprintf(fd, "set: real alpha%d = %.16e;\n", i, alpha(i));
%!     endfor
%!     for i=1:3
%!       fprintf(fd, "set: real X0%d = %.16e;\n", i, X0(i));
%!     endfor
%!     for i=1:3
%!       fprintf(fd, "set: real cg%s = %.16e;\n", {"x","y","z"}{i}, cg(i));
%!     endfor
%!     for i=1:3
%!       fprintf(fd, "set: real V0%s = %.16e;\n", {"x", "y", "z"}{i}, V0(i));
%!     endfor
%!     for i=1:3
%!       fprintf(fd, "set: real W0%s = %.16e;\n", {"x", "y", "z"}{i}, W0(i));
%!     endfor
%!     for i=1:3
%!       fprintf(fd, "set: real g%s = %.16e;\n", {"x", "y", "z"}{i}, g(i));
%!     endfor
%!     fputs(fd, "set: integer ref_id_ground = 1001;\n");
%!     fputs(fd, "set: integer ref_id_modal = 1002;\n");
%!     fputs(fd, "set: integer ref_id_interface1 = 1003;\n");
%!     fputs(fd, "set: integer ref_id_interface2 = 1004;\n");
%!     fputs(fd, "set: integer node_id_modal = 2001;\n");
%!     fputs(fd, "set: integer node_id_cg = 2002;\n");
%!     fputs(fd, "set: integer node_id_interface1 = 2003;\n");
%!     fputs(fd, "set: integer node_id_interface2 = 2004;\n");
%!     fputs(fd, "set: integer elem_id_modal = 3001;\n");
%!     fputs(fd, "set: integer elem_id_ground = 3002;\n");
%!     fputs(fd, "begin: data;\n");
%!     fputs(fd, "        problem: initial value;\n");
%!     fputs(fd, "end: data;\n");
%!     fputs(fd, "begin: initial value;\n");
%!     fputs(fd, "        initial time: 0;\n");
%!     switch (j)
%!     case 1
%!     fputs(fd, "        final time: t1;\n");
%!     fputs(fd, "        time step: t1 / N;\n");
%!     fputs(fd, "        method: ms2, 0.6;\n");
%!     case 2
%!     fputs(fd, "        final time: t2;\n");
%!     fputs(fd, "        time step: t2 / 100;\n");
%!     fputs(fd, "        method: implicit euler;\n");
%!     endswitch
%!     fputs(fd, "        tolerance: 1e-5, test, norm, 1e-5, test, norm;\n");
%!     fputs(fd, "        max iterations: 1000;\n");
%!     fputs(fd, "        derivatives max iterations: 50;\n");
%!     fputs(fd, "        derivatives coefficient: 1e-8, auto;\n");
%!     fputs(fd, "        derivatives tolerance: 1e-5, 1e-5;\n");
%!     fputs(fd, "        output: iterations, solver condition number, stat, yes;\n");
%!     fputs(fd, "        linear solver: umfpack, grad, scale, iterative, always, max iterations, 100;\n");
%!     fputs(fd, "        nonlinear solver: nox, modified, 100,\n");
%!     fputs(fd, "             keep jacobian matrix,\n");
%!     fputs(fd, "             inner iterations before assembly, 6,\n");
%!     fputs(fd, "             jacobian operator, newton krylov,\n");
%!     fputs(fd, "             solver, line search based,\n");
%!     fputs(fd, "             line search method, backtrack,\n");
%!     fputs(fd, "             recovery step type, constant,\n");
%!     fputs(fd, "             recovery step, 1e-6,\n");
%!     fputs(fd, "             verbose, yes,\n");
%!     fputs(fd, "             forcing term, type 2,\n");
%!     fputs(fd, "             direction, newton,\n");
%!     fputs(fd, "             weighted rms absolute tolerance, 0*1e-3,\n");
%!     fputs(fd, "             weighted rms relative tolerance, 0*1e-3,\n");
%!     fputs(fd, "             linear solver, gmres,\n");
%!     fputs(fd, "             linear solver max iterations, 300,\n");
%!     fputs(fd, "             minimum step, 1e-12,\n");
%!     fputs(fd, "             krylov subspace size, 300;\n");
%!     fputs(fd, "        enforce constraint equations: constraint violations;\n");
%!     fputs(fd, "        threads: disable;\n");
%!     fputs(fd, "end: initial value;\n");
%!     fputs(fd, "begin: control data;\n");
%!     switch (j)
%!     case 1
%!       #fputs(fd, "       output meter: closest next, 0., forever, t1 / 1000.;\n");
%!     case 2
%!       fputs(fd, "     skip initial joint assembly;\n");
%!     endswitch
%!     fputs(fd, "       default output: all, gravity;\n");
%!     fputs(fd, "       default orientation: euler123;\n");
%!     fputs(fd, "       use automatic differentiation;\n");
%!     fputs(fd, "       default orientation: euler123;\n");
%!     fputs(fd, "       output precision: 16;\n");
%!     fputs(fd, "       max iterations: 0;\n");
%!     fputs(fd, "       structural nodes: 4;\n");
%!     fputs(fd, "       joints: 2;\n");
%!     fputs(fd, "       gravity;\n");
%!     switch (j)
%!     case 1
%!       fputs(fd, "make restart file: at end, format, binary;\n");
%!     case 2
%!       fprintf(fd, "load restart file: \"%s.0.rst\";\n", options_mbd.output_file);
%!     endswitch
%!     fputs(fd, "end: control data;\n");
%!     fputs(fd, "reference: ref_id_ground,\n");
%!     fputs(fd, "        reference, global, null,\n");
%!     fputs(fd, "        reference, global, eye,\n");
%!     fputs(fd, "        reference, global, null,\n");
%!     fputs(fd, "        reference, global, null;\n");
%!     fputs(fd, "reference: ref_id_modal,\n");
%!     fputs(fd, "        reference, ref_id_ground, X01, X02, X03,\n");
%!     fputs(fd, "        reference, ref_id_ground, euler123, alpha1, alpha2, alpha3,\n");
%!     fputs(fd, "        reference, ref_id_ground, V0x, V0y, V0z,\n");
%!     fputs(fd, "        reference, ref_id_ground, W0x, W0y, W0z;\n");
%!     fputs(fd, "reference: ref_id_interface1,\n");
%!     fputs(fd, "        reference, ref_id_modal, cgx + l1,  cgy, cgz,\n");
%!     fputs(fd, "        reference, ref_id_modal, eye,\n");
%!     fputs(fd, "        reference, ref_id_modal, null,\n");
%!     fputs(fd, "        reference, ref_id_modal, null;\n");
%!     fputs(fd, "reference: ref_id_interface2,\n");
%!     fputs(fd, "        reference, ref_id_modal, cgx - l1,  cgy, cgz,\n");
%!     fputs(fd, "        reference, ref_id_modal, eye,\n");
%!     fputs(fd, "        reference, ref_id_modal, null,\n");
%!     fputs(fd, "        reference, ref_id_modal, null;\n");
%!     fputs(fd, "begin: nodes;\n");
%!     fputs(fd, "        structural: node_id_modal, modal,\n");
%!     fputs(fd, "                reference, ref_id_modal, null,\n");
%!     fputs(fd, "                reference, ref_id_modal, eye,\n");
%!     fputs(fd, "                reference, ref_id_modal, null,\n");
%!     fputs(fd, "                reference, ref_id_modal, null, accelerations, yes;\n");
%!     fputs(fd, "        structural: node_id_cg, dummy, node_id_modal, offset,\n");
%!     fputs(fd, "                reference, ref_id_modal, cgx, cgy, cgz,\n");
%!     fputs(fd, "                reference, ref_id_modal, eye;\n");
%!     fputs(fd, "        structural: node_id_interface1, static,\n");
%!     fputs(fd, "                reference, ref_id_interface1, null,\n");
%!     fputs(fd, "                reference, ref_id_interface1, eye,\n");
%!     fputs(fd, "                reference, ref_id_interface1, null,\n");
%!     fputs(fd, "                reference, ref_id_interface1, null;\n");
%!     fputs(fd, "        structural: node_id_interface2, static,\n");
%!     fputs(fd, "                reference, ref_id_interface2, null,\n");
%!     fputs(fd, "                reference, ref_id_interface2, eye,\n");
%!     fputs(fd, "                reference, ref_id_interface2, null,\n");
%!     fputs(fd, "                reference, ref_id_interface2, null;\n");
%!     fputs(fd, "end: nodes;\n");
%!     fputs(fd, "begin: elements;\n");
%!     fprintf(fd, "        include: \"%s.elm\";\n", filename);
%!     fputs(fd, "        joint: elem_id_ground, clamp, node_id_interface1, node, node;\n");
%!     fputs(fd, "        gravity: uniform, component, gx, gy, gz;\n");
%!     fputs(fd, "end: elements;\n");
%!   unwind_protect_cleanup
%!     if (fd ~= -1)
%!       fclose(fd);
%!     endif
%!     fd = -1;
%!   end_unwind_protect
%!   options_mbd.output_file = sprintf("%s_%d_mbd", filename, j);
%!   if (options.verbose)
%!     shell(sprintf("cat %s | nl", filename_mbdyn));
%!   endif
%!   res(j).info = mbdyn_solver_run(filename_mbdyn, options_mbd);
%!   [res(j).t, ...
%!    res(j).trajectory, ...
%!    res(j).deformation, ...
%!    res(j).velocity, ...
%!    res(j).acceleration, ...
%!    res(j).node_id] = mbdyn_post_load_output_struct(options_mbd.output_file);
%!   res(j).log_dat = mbdyn_post_load_log(options_mbd.output_file);
%!   res(j).bodies = mbdyn_post_load_log_body(options_mbd.output_file);
%!   res(j).sol_dyn = fem_post_cms_sol_import(options_mbd.output_file, cms_data);
%!   res(j).sol_dyn = fem_post_cms_energy(res(j).sol_dyn, cms_data);
%!   options_cms.scale_type = "least square";
%!   res(j).sol_tot = fem_post_cms_expand(res(j).sol_dyn, cms_data, 1:numel(res(j).t), options_cms);
%!   if (j > 1)
%!     res(j).sol_dyn.bodies.Wdiss += res(j - 1).sol_dyn.bodies.Wdiss(end);
%!   endif
%!   res(j).Wtot = res(j).sol_dyn.bodies.Wkin + res(j).sol_dyn.bodies.Wpot + res(j).sol_dyn.bodies.Wdiss;
%!   endfor
%!   node_idx = [cms_data.cms_opt.nodes.modal.number, ...
%!               cms_data.cms_opt.nodes.interfaces(2).number];
%!   if (options.plot)
%!     for k=1:4
%!     for j=1:3
%!       figure("visible", "off");
%!       hold on;
%!       for i=1:numel(res)
%!         plot(res(i).t * SI_unit_second, res(i).trajectory{k}(:, j) * SI_unit_meter, sprintf("-;res%d X%d;", i, j));
%!       endfor
%!       xlabel("t [s]");
%!       ylabel("X [m]");
%!       grid on;
%!       grid minor on;
%!       title(sprintf("trajectory node %d, dof %d", k, j));
%!     endfor
%!     for j=1:3
%!       figure("visible", "off");
%!       hold on;
%!       for i=1:numel(res)
%!         plot(res(i).t * SI_unit_second, res(i).trajectory{k}(:, j + 3) * 180/pi, sprintf("-;res%d alpha%d;", i, j));
%!       endfor
%!       xlabel("t [s]");
%!       ylabel("alpha [deg]");
%!       grid on;
%!       grid minor on;
%!       title(sprintf("rotation node %d, dof %d", k, j));
%!     endfor
%!     for j=1:3
%!       figure("visible", "off");
%!       hold on;
%!       for i=1:numel(res)
%!         plot(res(i).t * SI_unit_second, res(i).velocity{k}(:, j) * SI_unit_meter / SI_unit_second, sprintf("-;res%d V%d;", i, j));
%!       endfor
%!       xlabel("t [s]");
%!       ylabel("V [m/s]");
%!       grid on;
%!       grid minor on;
%!       title(sprintf("velocity node %d, dof %d", k, j));
%!     endfor
%!     for j=1:3
%!       figure("visible", "off");
%!       hold on;
%!       for i=1:numel(res)
%!         plot(res(i).t * SI_unit_second, res(i).velocity{k}(:, j + 3) * SI_unit_second^-1, sprintf("-;res%d W%d;", i, j));
%!       endfor
%!       xlabel("t [s]");
%!       ylabel("W [rad/s]");
%!       grid on;
%!       grid minor on;
%!       title(sprintf("angular velocity node %d, dof %d", k, j));
%!     endfor
%!     if (k == 1)
%!     for j=1:3
%!       figure("visible", "off");
%!       hold on;
%!       for i=1:numel(res)
%!         plot(res(i).t * SI_unit_second, res(i).acceleration{k}(:, j) * SI_unit_meter / SI_unit_second^2, sprintf("-;res%d A%d;", i, j));
%!       endfor
%!       xlabel("t [s]");
%!       ylabel("A [m/s^2]");
%!       grid on;
%!       grid minor on;
%!       title(sprintf("acceleration node %d, dof %d", k, j));
%!     endfor
%!     for j=1:3
%!       figure("visible", "off");
%!       hold on;
%!       for i=1:numel(res)
%!         plot(res(i).t * SI_unit_second, res(i).acceleration{k}(:, j + 3) * SI_unit_second^-2, sprintf("-;res%d WP%d;", i, j));
%!       endfor
%!       xlabel("t [s]");
%!       ylabel("WP [rad/s^2]");
%!       grid on;
%!       grid minor on;
%!       title(sprintf("angular acceleration node %d, dof %d", k, j));
%!     endfor
%!     endif
%!     endfor
%!     for i=1:numel(node_idx)
%!       Umbd = R0.' * reshape(res(1).sol_tot.bodies.def(node_idx(i), 1:3, :), 3, numel(res(1).t));
%!       Umbd -= Umbd(:, 1);
%!       Ufem = reshape(sol_tran.def(node_idx(i), 1:3, :), 3, numel(sol_tran.t));
%!       for j=1:3
%!         figure("visible", "off");
%!         hold on;
%!         plot(res(1).t * SI_unit_second, Umbd(j, :) * SI_unit_meter, "-;MBDyn;r");
%!         plot(sol_tran.t * SI_unit_second, Ufem(j, :) * SI_unit_meter, "-;FEM;k");
%!         xlabel("t [s]");
%!         ylabel("U [m]");
%!         grid minor on;
%!         title(sprintf("%s displacement of node %d", {"x","y","z"}{j}, node_idx(i)));
%!       endfor
%!     endfor
%!     figure("visible", "off");
%!     hold on;
%!     plot(res(1).t * SI_unit_second, res(1).sol_dyn.bodies.Wkin * SI_unit_newton * SI_unit_meter, "-;Wkin MBDyn;r");
%!     plot(res(1).t * SI_unit_second, (res(1).sol_dyn.bodies.Wpot - res(1).sol_dyn.bodies.Wpot(1)) * SI_unit_newton * SI_unit_meter, "-;Wpot MBDyn;b");
%!     plot(res(1).t * SI_unit_second, res(1).sol_dyn.bodies.Wdiss * SI_unit_newton * SI_unit_meter, "-;Wdiss MBDyn;g");
%!     plot(res(1).t * SI_unit_second, (res(1).Wtot - res(1).Wtot(1)) * SI_unit_newton * SI_unit_meter, "-;Wtot MBDyn;k");
%!     plot(sol_tran.t * SI_unit_second, sol_tran.Wkin * SI_unit_newton * SI_unit_meter, "--;Wkin FEM;r");
%!     plot(sol_tran.t * SI_unit_second, sol_tran.Wpot * SI_unit_newton * SI_unit_meter, "--;Wpot FEM;b");
%!     plot(sol_tran.t * SI_unit_second, sol_tran.Wdiss * SI_unit_newton * SI_unit_meter, "--;Wdiss FEM;g");
%!     plot(sol_tran.t * SI_unit_second, sol_tran.Wtot * SI_unit_newton * SI_unit_meter, "--;Wtot FEM;k");
%!     xlabel("t [s]");
%!     ylabel("W [J]");
%!     grid minor on;
%!     title("energy balance");
%!     figure_list();
%!   endif
%!   assert(cms_data.mat_ass.dm, m, m * tolm);
%!   assert(cms_data.mat_ass.J, J, norm(J) * tolm);
%!   assert(cms_data.mat_ass.S, S, norm(S) * tolm);
%!   for j=1:numel(res)
%!     assert(res(j).bodies.dm, m, tolm * m);
%!     assert(res(j).bodies.J, J, tolm * norm(J));
%!     assert(res(j).bodies.Xgc, cg, tolm * norm(cg));
%!   endfor
%!   assert(res(1).sol_dyn.bodies.Wpot(1), Wpot, tolWabs * abs(Wpot));
%!   assert(res(2).sol_dyn.bodies.Wpot(end), sol_stat.Wpot, tolWabs * abs(Wpot));
%!   assert(max(abs(res(1).Wtot - (Wkin + Wpot))) < tolWabs * abs(Wkin + Wpot));
%!   assert(max(abs(res(1).Wtot - res(1).Wtot(1))) < tolWrel * max(res(1).sol_dyn.bodies.Wkin));
%!   assert(max(abs(interp1(res(1).sol_dyn.t, res(1).sol_dyn.bodies.Wkin, sol_tran.t) - sol_tran.Wkin)) < tolWmbd * max(sol_tran.Wkin));
%!   assert(max(abs(interp1(res(1).sol_dyn.t, res(1).sol_dyn.bodies.Wpot, sol_tran.t) - (sol_tran.Wpot + Wpot))) < tolWmbd * max(abs(sol_tran.Wpot + Wpot)));
%!   assert(max(abs(interp1(res(1).sol_dyn.t, res(1).sol_dyn.bodies.Wdiss, sol_tran.t) - sol_tran.Wdiss)) < tolWmbd * max(sol_tran.Wdiss));
%!   for i=1:numel(node_idx)
%!     Umbd = R0.' * reshape(res(1).sol_tot.bodies.def(node_idx(i), 1:3, :), 3, numel(res(1).t));
%!     Umbd -= Umbd(:, 1);
%!     Ufem = reshape(sol_tran.def(node_idx(i), 1:3, :), 3, numel(sol_tran.t));
%!     for j=1:3
%!       assert_simple(interp1(res(1).sol_dyn.t, Umbd(j, :), sol_tran.t), Ufem(j, :), tolWmbd * max(abs(Ufem(:))));
%!     endfor
%!   endfor
%!   if (~isempty(filename))
%!     fn = dir([filename, "*"]);
%!     for i=1:numel(fn)
%!       if (0 ~= unlink(fullfile(fn(i).folder, fn(i).name)))
%!         warning("failed to remove file \"%s\"", fn(i).name);
%!       endif
%!     endfor
%!   endif
%!                                 %end_unwind_protect
%! catch
%!   gtest_error = lasterror();
%!   gtest_fail(gtest_error, evalin("caller", "__file"));
%!   rethrow(gtest_error);
%! end_try_catch
