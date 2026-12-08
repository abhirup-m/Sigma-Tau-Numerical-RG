%% Run and plot compactified-2CK DMFT results
clear;
close all;

%% Parameters
% parameters = struct();
%
% parameters.T = 1e-7;
% parameters.Lambda = 2.0;
% parameters.Nkeep = 1000;
% parameters.nz = 1;
% parameters.Ndmft = 30;
% parameters.mixer = "Broyden";
% parameters.mixer_str = 2;
% parameters.J1_vals = 0.22:0.02:0.4;
% parameters.J2_by_J1 = 1.0;

% [parameters, results] = C2CK_Bethe(struct(...
% 	'T', 1e-7, 'Lambda', 2, 'Nkeep', 1000, 'nz', 1,...
% 	'Ndmft', 30, 'mixer', 'Broyden', 'mixer_str', 2,...
% 	'J2_by_J1', 1, 'J1_vals', 0.07:0.02:0.07 ...
% 	));
[parameters, results] = C2CK_Bethe(struct(...
	'T', 1e-7, 'Lambda', 2, 'Nkeep', 1000, 'nz', 1,...
	'Ndmft', 30, 'mixer', 'Broyden', 'mixer_str', 2,...
	'J2_by_J1', 1, 'J1_vals', 0.02:0.02:0.02 ...
	));

% plotter(results, parameters);
