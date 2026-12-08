%% Run and plot compactified-2CK DMFT results
clear;
J2_by_J1 = [1.0];
J1_vals = repelem(0.3, numel(J2_by_J1));
i = 1;
Lambda = 3;
Nkeep = 1100;
T_vals = [1e-08; 1e-9; 1e-10; 1e-11; 1e-12; 1e-13; 1e-14]';
for T = T_vals
	[parameters, results] = C2CK_Bethe(struct(...
		'T', T, 'Lambda', Lambda, 'Nkeep', Nkeep, 'nz', 1,...
		'Ndmft', 30, 'Broyden', 4, 'amix', 1.0,...
		'J2_by_J1', J2_by_J1, 'J1_vals', J1_vals, ...
		'xscale', 'linear', 'prefix', 'thermal-', 'recalc', false ...
		));
	results(1).dispname = sprintf("$T=%.0e$", T);
	temp_results(i) = results;
	i = i + 1;
end
parameters.globaltitle = sprintf("$J_1 = %.3g,~J_2 = %.3g,~N_K = %d,~\\Lambda = %g$", J1_vals(1), J2_by_J1(1) * J1_vals(1), Nkeep, Lambda);
parameters.xvals = log10(T_vals);
parameters.xlabel = '$\log T$';

plotter(temp_results, parameters, false);
