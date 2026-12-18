%!test
%! try
%!   pkg load mbdyn_util_oct;
%!   pkg load mboct-fem-pkg;
%!   filename = "";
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
%!   gamma = 30 * pi / 180 / SI_unit_rad;
%!   omega = 1000. * pi / 30. / (SI_unit_rad / SI_unit_second);
%!   t1 = 4 * pi / abs(omega);
%!   E = 210000e6 / SI_unit_pascal;
%!   nu = 0.3;
%!   rho = 7850 / (SI_unit_kilogram / SI_unit_meter^3);
%!   d = 10e-3 / SI_unit_meter;
%!   l = 100e-3 / SI_unit_meter;
%!   D1 = 200e-3 / SI_unit_meter;
%!   h1 = 10e-3 / SI_unit_meter;
%!   m1 = D1^2 * pi / 4 * h1 * rho;
%!   J1 = m1 * diag([(D1/2)^2/2, repmat((3 * (D1/2)^2 + h1^2) / 12, 1, 2)]);
%!   D2 = 150e-3 / SI_unit_meter;
%!   h2 = 10e-3 / SI_unit_meter;
%!   m2 = D2^2 * pi / 4 * h2 * rho;
%!   J2 = m2 * diag([(D2/2)^2/2, repmat((3 * (D2/2)^2 + h2^2) / 12, 1, 2)]);
%!   g = [0; 0; -9.81] / (SI_unit_meter / SI_unit_second^2);
%!   dx = d * pi / 4;
%!   tolWrel = 1e-3;
%!   tolrbd = 1e-4;
%!   tolmom = 1e-6;
%!   options.interactive = false;
%!   options.plot = true;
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
%!     fprintf(fd, "d = %.16e;\n", d);
%!     fprintf(fd, "l = %.16e;\n", l);
%!     fprintf(fd, "dx = %.16e;\n", dx);
%!     fputs(fd, "SetFactory(\"OpenCASCADE\");\n");
%!     fputs(fd, "Point(1)  = {0, 0, 0};\n");
%!     fputs(fd, "Point(2)  = {l, 0, 0};\n");
%!     fputs(fd, "Point(3)  = {l, 0, 0.5 * d};\n");
%!     fputs(fd, "Point(4)  = {0, 0, 0.5 * d};\n");
%!     fputs(fd, "Line(1) = {1, 2};\n");
%!     fputs(fd, "Line(2) = {2, 3};\n");
%!     fputs(fd, "Line(3) = {3, 4};\n");
%!     fputs(fd, "Line(4) = {4, 1};\n");
%!     fputs(fd, "Transfinite Curve(1) = Max(1, Round(l / dx)) + 1;\n");
%!     fputs(fd, "Transfinite Curve(2) = Max(1, Round(0.5 * d / dx)) + 1;\n");
%!     fputs(fd, "Transfinite Curve(3) = Max(1, Round(l / dx)) + 1;\n");
%!     fputs(fd, "Transfinite Curve(4) = Max(1, Round(0.5 * d / dx)) + 1;\n");
%!     fputs(fd, "Transfinite Surface(1) = {};\n");
%!     fputs(fd, "Curve Loop(1) = {1, 2, 3, 4};\n");
%!     fputs(fd, "Plane Surface(1) = {1};\n");
%!     fputs(fd, "v1 = Extrude{{1, 0, 0}, {0, 0, 0}, Pi}{Surface{1};Layers{Round(d/2*Pi/dx)};Recombine;};\n");
%!     fputs(fd, "Recombine Surface{1,v1[0]};\n");
%!     fputs(fd, "v2 = Extrude{{1, 0, 0}, {0, 0, 0}, Pi}{Surface{v1[0]};Layers{Round(d/2*Pi/dx)};Recombine;};\n");
%!     fputs(fd, "Recombine Surface{v1[0],v2[0]};\n");
%!     fputs(fd, "Physical Volume(\"beam\", 1) = {v1[1], v2[1]};\n");
%!     fputs(fd, "Physical Surface(\"drive\", 1) = {8, 4};\n");
%!     fputs(fd, "Physical Surface(\"disk\", 2) = {6, 2};\n");
%!     fputs(fd, "Mesh.SecondOrderIncomplete = 1;\n");
%!     fputs(fd, "Mesh.ElementOrder = 2;\n");
%!     fputs(fd, "Mesh 3;\n");
%!     fputs(fd, "Coherence Mesh;\n");
%!     fputs(fd, "Mesh.Format = 1;\n");
%!     fprintf(fd, "Save \"%s.msh\";\n", filename);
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
%!   pid = spawn("gmsh", {"-format", "msh2", "-0", filename_geo});
%!   status = spawn_wait(pid);
%!   if (status ~= 0)
%!     warning("gmsh failed with status %d", status);
%!   endif
%!   opt_msh.elem_type = {"penta15", "tria6"};
%!   mesh = fem_pre_mesh_reorder(fem_pre_mesh_import([filename, ".msh"], "gmsh", opt_msh));
%!   mesh.material_data.E = E;
%!   mesh.material_data.nu = nu;
%!   mesh.material_data.rho = rho;
%!   mesh.material_data.beta = 1e-2 / SI_unit_second; ## FIXME: this test requires a very high damping in order to pass
%!   mesh.materials.penta15 = zeros(rows(mesh.elements.penta15), 1, "int32");
%!   grp_idx_beam = find([[mesh.groups.penta15].id] == 1);
%!   grp_idx_drive = find([[mesh.groups.tria6].id] == 1);
%!   grp_idx_disk = find([[mesh.groups.tria6].id] == 2);
%!   mesh.materials.penta15(mesh.groups.penta15(grp_idx_beam).elements) = 1;
%!   cms_opt.number_of_threads = options.number_of_threads;
%!   cms_opt.nodes.modal.number = rows(mesh.nodes) + 2;
%!   cms_opt.nodes.modal.name = "node_id_drive";
%!   cms_opt.nodes.interfaces(1).number = rows(mesh.nodes) + 1;
%!   cms_opt.nodes.interfaces(1).name = "node_id_disk";
%!   mesh.nodes(cms_opt.nodes.modal.number, 1:3) = [0, 0, 0];
%!   mesh.nodes(cms_opt.nodes.interfaces(1).number, 1:3) = [l, 0, 0];
%!   mesh.elements.rbe3(1) = fem_pre_mesh_rbe3_from_surf(mesh, 2, cms_opt.nodes.interfaces(1).number, "tria6");
%!   cms_opt.refine_max_iter = 30;
%!   cms_opt.pre_scaling = false;
%!   cms_opt.solver = "pardiso";
%!   cms_opt.modes.number = 0;
%!   cms_opt.tolerance_tau = -1;
%!   cms_opt.element.name = "elem_id_rotor";
%!   cms_opt.create_binary = true;
%!   cms_opt.use_binary = true;
%!   cms_opt.update_binary = true;
%!   cms_opt.invariants = true;
%!   load_case_dof.locked_dof = false(size(mesh.nodes));
%!   load_case_dof.locked_dof(cms_opt.nodes.modal.number, :) = true;
%!   load_case_dof.locked_dof(mesh.groups.tria6(grp_idx_drive).nodes, :) = true;
%!   for k=1:2
%!     switch (k)
%!       case 2
%!         mesh.elements.bodies(1).nodes = cms_opt.nodes.modal.number;
%!         mesh.elements.bodies(1).m = m1;
%!         mesh.elements.bodies(1).J = J1;
%!         mesh.elements.bodies(1).lcg = zeros(3, 1);
%!         mesh.elements.bodies(2).nodes = cms_opt.nodes.interfaces(1).number;
%!         mesh.elements.bodies(2).m = m2;
%!         mesh.elements.bodies(2).J = J2;
%!         mesh.elements.bodies(2).lcg = zeros(3, 1);
%!     endswitch
%!     [cms_data(k).mesh, ...
%!      cms_data(k).mat_ass, ...
%!      cms_data(k).dof_map, ...
%!      cms_data(k).sol_eig, ...
%!      cms_data(k).cms_opt] = fem_cms_create(mesh, load_case_dof, cms_opt);
%!     fem_cms_export(sprintf("%s_%d", filename, k), cms_data(k).mesh, cms_data(k).dof_map, cms_data(k).mat_ass, cms_data(k).cms_opt);
%!     if (~cms_opt.invariants)
%!       [cms_data(k).mat_ass.dm, ...
%!        cms_data(k).mat_ass.S, ...
%!        cms_data(k).mat_ass.Inv3] = fem_ass_matrix(cms_data(k).mesh, ...
%!                                                   cms_data(k).dof_map, ...
%!                                                   [FEM_SCA_TOT_MASS, ...
%!                                                    FEM_VEC_INERTIA_M1, ...
%!                                                    FEM_MAT_INERTIA_INV3], ...
%!                                                   load_case_dof, ...
%!                                                   cms_data(k).sol_eig);
%!     endif
%!     unwind_protect
%!       filename_mbdyn = sprintf("%s_%d.mbdyn", filename, k);
%!       [fd, msg] = fopen(filename_mbdyn, "w");
%!       if (fd == -1)
%!         error("failed to open file \"%s\": %s", filename_mbdyn, msg);
%!       endif
%!       fprintf(fd, "set: real t1 = %g;\n", t1);
%!       for i=1:3
%!         fprintf(fd, "set: real g%s = %.16e;\n", {"x","y","z"}{i}, g(i));
%!       endfor
%!       fprintf(fd, "set: real l = %.16e;\n", l);
%!       fprintf(fd, "set: real gamma = %g;\n", gamma);
%!       fprintf(fd, "set: real omega = %g;\n", omega);
%!       switch (k)
%!         case 1
%!           fprintf(fd, "set: real m1 = %.16e;\n", m1);
%!           for i=1:3
%!             fprintf(fd, "set: real J1%s = %.16e;\n", {"xx","yy","zz"}{i}, J1(i, i));
%!           endfor
%!           fprintf(fd, "set: real m2 = %.16e;\n", m2);
%!           for i=1:3
%!             fprintf(fd, "set: real J2%s = %.16e;\n", {"xx","yy","zz"}{i}, J2(i, i));
%!           endfor
%!       endswitch
%!       fputs(fd, "set: integer ref_id_ground = 1000;\n");
%!       fputs(fd, "set: integer ref_id_drive = 1001;\n");
%!       fputs(fd, "set: integer ref_id_disk = 1002;\n");
%!       fputs(fd, "set: integer node_id_drive = 2001;\n");
%!       fputs(fd, "set: integer node_id_disk = 2002;\n");
%!       fputs(fd, "set: integer elem_id_rotor = 3001;\n");
%!       fputs(fd, "set: integer elem_id_drive = 3002;\n");
%!       switch (k)
%!         case 1
%!           fputs(fd, "set: integer body_id_disk1 = 3003;\n");
%!           fputs(fd, "set: integer body_id_disk2 = 3004;\n");
%!           fputs(fd, "set: integer drive_id_disk_Wkin = 4001;\n");
%!           fputs(fd, "set: integer drive_id_disk_Wpot = 4002;\n");
%!       endswitch
%!       fputs(fd, "set: integer elem_id_inertia = 3005;\n");
%!       fputs(fd, "set: integer drive_id_beta = 4100;\n");
%!       fputs(fd, "set: integer drive_id_gamma = 4200;\n");
%!       fputs(fd, "begin: data;\n");
%!       fputs(fd, "        problem: initial value;\n");
%!       fputs(fd, "end: data;\n");
%!       fputs(fd, "begin: initial value;\n");
%!       fputs(fd, "        initial time: 0;\n");
%!       fputs(fd, "        final time: t1;\n");
%!       fputs(fd, "        time step: t1 / 5000;\n");
%!       fputs(fd, "        method: ms2, 0.6;\n");
%!       fputs(fd, "        tolerance: 1e-8, test, norm, 1e-8, test, norm;\n");
%!       fputs(fd, "        max iterations: 1000;\n");
%!       fputs(fd, "        derivatives max iterations: 50;\n");
%!       fputs(fd, "        derivatives coefficient: 1e-8, auto;\n");
%!       fputs(fd, "        derivatives tolerance: 1e-7, 1e-7;\n");
%!       fputs(fd, "        output: iterations, solver condition number, stat, yes;\n");
%!       fputs(fd, "        linear solver: umfpack, grad, scale, iterative, always, max iterations, 100;\n");
%!       fputs(fd, "        nonlinear solver: nox, modified, 100,\n");
%!       fputs(fd, "             keep jacobian matrix,\n");
%!       fputs(fd, "             inner iterations before assembly, 6,\n");
%!       fputs(fd, "             jacobian operator, newton krylov,\n");
%!       fputs(fd, "             solver, line search based,\n");
%!       fputs(fd, "             line search method, backtrack,\n");
%!       fputs(fd, "             recovery step type, constant,\n");
%!       fputs(fd, "             recovery step, 1e-6,\n");
%!       fputs(fd, "             verbose, yes,\n");
%!       fputs(fd, "             forcing term, type 2,\n");
%!       fputs(fd, "             direction, newton,\n");
%!       fputs(fd, "             weighted rms absolute tolerance, 0*1e-3,\n");
%!       fputs(fd, "             weighted rms relative tolerance, 0*1e-3,\n");
%!       fputs(fd, "             linear solver, gmres,\n");
%!       fputs(fd, "             linear solver max iterations, 300,\n");
%!       fputs(fd, "             minimum step, 1e-12,\n");
%!       fputs(fd, "             krylov subspace size, 300;\n");
%!       fputs(fd, "        enforce constraint equations: constraint violations;\n");
%!       fputs(fd, "        threads: disable;\n");
%!       fputs(fd, "end: initial value;\n");
%!       fputs(fd, "begin: control data;\n");
%!       fputs(fd, "       skip initial joint assembly;\n");
%!       fputs(fd, "       output meter: closest next, 0., forever, t1 / 1000.;\n");
%!       fputs(fd, "       default output: all, gravity;\n");
%!       fputs(fd, "       default orientation: euler123;\n");
%!       fputs(fd, "       use automatic differentiation;\n");
%!       fputs(fd, "       default orientation: euler123;\n");
%!       fputs(fd, "       output precision: 16;\n");
%!       fputs(fd, "       max iterations: 0;\n");
%!       fputs(fd, "       structural nodes: 2;\n");
%!       fputs(fd, "       joints: 2;\n");
%!       switch (k)
%!         case 1
%!           fputs(fd, "     rigid bodies: 2;\n");
%!       endswitch
%!       fputs(fd, "       inertia: 1;\n");
%!       fputs(fd, "       gravity;\n");
%!       fputs(fd, "end: control data;\n");
%!       fputs(fd, "reference: ref_id_ground,\n");
%!       fputs(fd, "        reference, global, null,\n");
%!       fputs(fd, "        reference, global, eye,\n");
%!       fputs(fd, "        reference, global, null,\n");
%!       fputs(fd, "        reference, global, omega, 0., 0.;\n");
%!       fputs(fd, "reference: ref_id_drive,\n");
%!       fputs(fd, "        reference, ref_id_ground, null,\n");
%!       fputs(fd, "        reference, ref_id_ground, euler123, 0., gamma, 0.,\n");
%!       fputs(fd, "        reference, ref_id_ground, null,\n");
%!       fputs(fd, "        reference, ref_id_ground, null;\n");
%!       fputs(fd, "reference: ref_id_disk,\n");
%!       fputs(fd, "        reference, ref_id_drive, l,  0., 0.,\n");
%!       fputs(fd, "        reference, ref_id_drive, eye,\n");
%!       fputs(fd, "        reference, ref_id_drive, null,\n");
%!       fputs(fd, "        reference, ref_id_drive, null;\n");
%!       fputs(fd, "begin: nodes;\n");
%!       fputs(fd, "        structural: node_id_drive, modal,\n");
%!       fputs(fd, "                reference, ref_id_drive, null,\n");
%!       fputs(fd, "                reference, ref_id_drive, eye,\n");
%!       fputs(fd, "                reference, ref_id_drive, null,\n");
%!       fputs(fd, "                reference, ref_id_drive, null, accelerations, yes;\n");
%!       switch (k)
%!         case 1
%!           fputs(fd, "        structural: node_id_disk, dynamic,\n");
%!         case 2
%!           fputs(fd, "        structural: node_id_disk, static,\n");
%!       endswitch
%!       fputs(fd, "                reference, ref_id_disk, null,\n");
%!       fputs(fd, "                reference, ref_id_disk, eye,\n");
%!       fputs(fd, "                reference, ref_id_disk, null,\n");
%!       fputs(fd, "                reference, ref_id_disk, null;\n");
%!       fputs(fd, "end: nodes;\n");
%!       fputs(fd, "begin: elements;\n");
%!       fprintf(fd, "        include: \"%s_%d.elm\";\n", filename, k);
%!       switch (k)
%!         case 1
%!           fputs(fd, "        body: body_id_disk1, node_id_drive,\n");
%!           fputs(fd, "              m1, reference, ref_id_drive, null,\n");
%!           fputs(fd, "              diag, J1xx, J1yy, J1zz,\n");
%!           fputs(fd, "              orientation, reference, ref_id_drive, eye;\n");
%!           fputs(fd, "        body: body_id_disk2, node_id_disk,\n");
%!           fputs(fd, "              m2, reference, ref_id_disk, null,\n");
%!           fputs(fd, "              diag, J2xx, J2yy, J2zz,\n");
%!           fputs(fd, "              orientation, reference, ref_id_disk, eye;\n");
%!           fputs(fd, "        drive caller: drive_id_disk_Wkin, array, 2,\n");
%!           fputs(fd, "                      element, body_id_disk1, body, string, \"E\", direct,\n");
%!           fputs(fd, "                      element, body_id_disk2, body, string, \"E\", direct,\n");
%!           fputs(fd, "                      output, yes;\n");
%!           fputs(fd, "        drive caller: drive_id_disk_Wpot, array, 2,\n");
%!           fputs(fd, "                      element, body_id_disk1, body, string, \"V\", direct,\n");
%!           fputs(fd, "                      element, body_id_disk2, body, string, \"V\", direct,\n");
%!           fputs(fd, "                      output, yes;\n");
%!       endswitch
%!       fputs(fd, "        joint: elem_id_drive, total pin joint, node_id_drive,\n");
%!       fputs(fd, "		position, reference, ref_id_ground, null,\n");
%!       fputs(fd, "		position orientation, reference, ref_id_ground, eye,\n");
%!       fputs(fd, "              rotation orientation, reference, ref_id_ground, eye,\n");
%!       fputs(fd, "		position, reference, ref_id_ground, null,\n");
%!       fputs(fd, "              position orientation, reference, ref_id_ground, eye,\n");
%!       fputs(fd, "              rotation orientation, reference, ref_id_ground, eye,\n");
%!       fputs(fd, "              position constraint,\n");
%!       fputs(fd, "              inactive, inactive, inactive, null,\n");
%!       fputs(fd, "              orientation constraint,\n");
%!       fputs(fd, "              inactive,\n");
%!       fputs(fd, "              inactive,\n");
%!       fputs(fd, "              inactive,\n");
%!       fputs(fd, "              null;\n");
%!       fputs(fd, "        inertia: elem_id_inertia, name, \"bodies1\", position, reference, ref_id_ground, null, orientation, reference, ref_id_ground, eye, body, all, joint, all, output, always, output, both;\n");
%!       fputs(fd, "        drive caller: drive_id_beta + 1, element, elem_id_inertia, inertia, string, \"beta[1]\", direct, output, yes;\n");
%!       fputs(fd, "        drive caller: drive_id_beta + 2, element, elem_id_inertia, inertia, string, \"beta[2]\", direct, output, yes;\n");
%!       fputs(fd, "        drive caller: drive_id_beta + 3, element, elem_id_inertia, inertia, string, \"beta[3]\", direct, output, yes;\n");
%!       fputs(fd, "        drive caller: drive_id_gamma + 1, element, elem_id_inertia, inertia, string, \"gamma[1]\", direct, output, yes;\n");
%!       fputs(fd, "        drive caller: drive_id_gamma + 2, element, elem_id_inertia, inertia, string, \"gamma[2]\", direct, output, yes;\n");
%!       fputs(fd, "        drive caller: drive_id_gamma + 3, element, elem_id_inertia, inertia, string, \"gamma[3]\", direct, output, yes;\n");
%!       fputs(fd, "        gravity: uniform, component, gx, gy, gz;\n");
%!       fputs(fd, "end: elements;\n");
%!     unwind_protect_cleanup
%!       if (fd ~= -1)
%!         fclose(fd);
%!       endif
%!       fd = -1;
%!     end_unwind_protect
%!     options_mbd.f_pedantic = false;
%!     options_mbd.output_file = sprintf("%s_%d_mbd", filename, k);
%!     if (options.verbose)
%!       shell(sprintf("cat %s | nl", filename_mbdyn));
%!     endif
%!     res(k).info = mbdyn_solver_run(filename_mbdyn, options_mbd);
%!     [res(k).t, ...
%!      res(k).trajectory, ...
%!      res(k).deformation, ...
%!      res(k).velocity, ...
%!      res(k).acceleration, ...
%!      res(k).node_id] = mbdyn_post_load_output_struct(options_mbd.output_file);
%!     res(k).log_dat = mbdyn_post_load_log(options_mbd.output_file);
%!     [res(k).drive_id, res(k).drive_data] = mbdyn_post_load_output_drv(options_mbd.output_file);
%!     res(k).beta = zeros(3, numel(res(k).t));
%!     for i=1:3
%!       res(k).beta(i, :) = res(k).drive_data{res(k).drive_id == res(k).log_dat.vars.drive_id_beta + i};
%!     endfor
%!     res(k).gamma = zeros(3, numel(res(k).t));
%!     for i=1:3
%!       res(k).gamma(i, :) = res(k).drive_data{res(k).drive_id == res(k).log_dat.vars.drive_id_gamma + i};
%!     endfor
%!     res(k).bodies = mbdyn_post_load_log_body(options_mbd.output_file);
%!     res(k).sol_dyn = fem_post_cms_sol_import(options_mbd.output_file, cms_data(k));
%!     res(k).sol_dyn = fem_post_cms_energy(res(k).sol_dyn, cms_data(k));
%!     options_cms.scale_type = "least square";
%!     res(k).sol_tot = fem_post_cms_expand(res(k).sol_dyn, cms_data(k), 1:numel(res(k).t), options_cms);
%!     switch (k)
%!       case 1
%!         [res(k).drive_id, res(k).drive_data] = mbdyn_post_load_output_drv(options_mbd.output_file);
%!         res(k).sol_dyn.bodies.Wkin += res(k).drive_data{res(k).drive_id == res(k).log_dat.vars.drive_id_disk_Wkin}.';
%!         res(k).sol_dyn.bodies.Wpot += res(k).drive_data{res(k).drive_id == res(k).log_dat.vars.drive_id_disk_Wpot}.';
%!     endswitch
%!     res(k).Wtot = res(k).sol_dyn.bodies.Wkin + res(k).sol_dyn.bodies.Wpot + res(k).sol_dyn.bodies.Wdiss;
%!   endfor
%!   if (options.plot)
%!     for k=1:2
%!       for j=1:3
%!         figure("visible", "off");
%!         hold on;
%!         for i=1:numel(res)
%!           plot(res(i).t * SI_unit_second, res(i).trajectory{k}(:, j) * SI_unit_meter, sprintf("-;res%d X%d;", i, j));
%!         endfor
%!         xlabel("t [s]");
%!         ylabel("X [m]");
%!         grid on;
%!         grid minor on;
%!         title(sprintf("trajectory node %d, dof %d", k, j));
%!       endfor
%!       for j=1:3
%!         figure("visible", "off");
%!         hold on;
%!         for i=1:numel(res)
%!           plot(res(i).t * SI_unit_second, res(i).trajectory{k}(:, j + 3) * 180/pi, sprintf("-;res%d alpha%d;", i, j));
%!         endfor
%!         xlabel("t [s]");
%!         ylabel("alpha [deg]");
%!         grid on;
%!         grid minor on;
%!         title(sprintf("rotation node %d, dof %d", k, j));
%!       endfor
%!       for j=1:3
%!         figure("visible", "off");
%!         hold on;
%!         for i=1:numel(res)
%!           plot(res(i).t * SI_unit_second, res(i).velocity{k}(:, j) * SI_unit_meter / SI_unit_second, sprintf("-;res%d V%d;", i, j));
%!         endfor
%!         xlabel("t [s]");
%!         ylabel("V [m/s]");
%!         grid on;
%!         grid minor on;
%!         title(sprintf("velocity node %d, dof %d", k, j));
%!       endfor
%!       for j=1:3
%!         figure("visible", "off");
%!         hold on;
%!         for i=1:numel(res)
%!           plot(res(i).t * SI_unit_second, res(i).velocity{k}(:, j + 3) * SI_unit_second^-1, sprintf("-;res%d W%d;", i, j));
%!         endfor
%!         xlabel("t [s]");
%!         ylabel("W [rad/s]");
%!         grid on;
%!         grid minor on;
%!         title(sprintf("angular velocity node %d, dof %d", k, j));
%!       endfor
%!       if (k == 1)
%!         for j=1:3
%!           figure("visible", "off");
%!           hold on;
%!           for i=1:numel(res)
%!             plot(res(i).t * SI_unit_second, res(i).acceleration{k}(:, j) * SI_unit_meter / SI_unit_second^2, sprintf("-;res%d A%d;", i, j));
%!           endfor
%!           xlabel("t [s]");
%!           ylabel("A [m/s^2]");
%!           grid on;
%!           grid minor on;
%!           title(sprintf("acceleration node %d, dof %d", k, j));
%!         endfor
%!         for j=1:3
%!           figure("visible", "off");
%!           hold on;
%!           for i=1:numel(res)
%!             plot(res(i).t * SI_unit_second, res(i).acceleration{k}(:, j + 3) * SI_unit_second^-2, sprintf("-;res%d WP%d;", i, j));
%!           endfor
%!           xlabel("t [s]");
%!           ylabel("WP [rad/s^2]");
%!           grid on;
%!           grid minor on;
%!           title(sprintf("angular acceleration node %d, dof %d", k, j));
%!         endfor
%!       endif
%!     endfor
%!     figure("visible", "off");
%!     hold on;
%!     for i=1:numel(res)
%!       plot(res(i).t * SI_unit_second, res(i).sol_dyn.bodies.Wkin * SI_unit_newton * SI_unit_meter, "-;Wkin;r");
%!       plot(res(i).t * SI_unit_second, res(i).sol_dyn.bodies.Wpot * SI_unit_newton * SI_unit_meter, "-;Wpot;b");
%!       plot(res(i).t * SI_unit_second, res(i).sol_dyn.bodies.Wdiss * SI_unit_newton * SI_unit_meter, "-;Wdiss;g");
%!       plot(res(i).t * SI_unit_second, res(i).Wtot * SI_unit_newton * SI_unit_meter, "-;Wtot;k");
%!     endfor
%!     xlabel("t [s]");
%!     ylabel("W [J]");
%!     grid minor on;
%!     title("energy balance");
%!     figure_list();
%!   endif
%!   for j=1:2
%!     assert(max(norm(res(1).trajectory{j} - res(2).trajectory{j}, "rows")) < tolrbd * max(norm(res(1).trajectory{j}, "rows")));
%!     assert(max(norm(res(1).velocity{j} - res(2).velocity{j}, "rows")) < tolrbd * max(norm(res(1).velocity{j}, "rows")));
%!   endfor
%!   assert(max(norm(res(1).acceleration{1}(ceil(0.1*end):end, :) - res(2).acceleration{1}(ceil(0.1*end):end, :), "rows")) < tolrbd * max(norm(res(1).acceleration{1}, "rows")));
%!   assert(max(norm(res(1).beta - res(2).beta, "cols")) < tolrbd * max(norm(res(1).beta, "cols")));
%!   assert(max(norm(res(1).gamma - res(2).gamma, "cols")) < tolrbd * max(norm(res(1).gamma, "cols")));
%!   for j=1:numel(res)
%!     dbeta = sum([res(j).bodies.dm]) * res(j).t.' .* g;
%!     assert(max(norm(res(j).beta - (res(j).beta(:, 1) + dbeta), "cols")) / norm((res(j).beta(:, 1) + dbeta)) < tolmom);
%!     assert(max(norm(res(j).gamma - res(j).gamma(:, 1), "cols")) / norm(res(j).gamma(:, 1)) < tolmom);
%!   endfor
%!   assert(max(abs(res(1).sol_dyn.bodies.Wkin - res(2).sol_dyn.bodies.Wkin)) < tolWrel * res(1).sol_dyn.bodies.Wkin(1));
%!   assert(max(abs(res(1).sol_dyn.bodies.Wpot - res(2).sol_dyn.bodies.Wpot)) < tolWrel * res(1).sol_dyn.bodies.Wkin(1));
%!   for k=1:numel(res)
%!     assert(max(abs(res(k).Wtot - res(k).Wtot(1))) < tolWrel * res(k).sol_dyn.bodies.Wkin(1));
%!   endfor
%!   if (~isempty(filename))
%!     fn = dir([filename, "*"]);
%!     for i=1:numel(fn)
%!       if (0 ~= unlink(fullfile(fn(i).folder, fn(i).name)))
%!         warning("failed to remove file \"%s\"", fn(i).name);
%!       endif
%!     endfor
%!   endif
%! catch
%!   gtest_error = lasterror();
%!   gtest_fail(gtest_error, evalin("caller", "__file"));
%!   rethrow(gtest_error);
%! end_try_catch
