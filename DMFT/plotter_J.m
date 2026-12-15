function plotter_J(results, parameters, plotFlow)
	prefix = 'C2CK-Bethe';
	if isfield(parameters, 'prefix')
		prefix = parameters.prefix;
	end
	if ~isfield(parameters, 'globaltitle')
		parameters.globaltitle = sprintf("$T = %.0e,~N_K = %d,~\\Lambda = %g$", parameters.T, parameters.Nkeep, parameters.Lambda);
	end
	if ~isfield(parameters, 'xlabel')
		parameters.xlabel = '$J_2 / J_1$';
	end
	if ~isfield(parameters, 'xvals')
		parameters.xvals = parameters.J2_by_J1;
	end
	flows_combined = string([]);
	dynamics_combined = string([]);

	figs = gobjects(1, 9);
	tiles = gobjects(1, numel(figs));
	axs = gobjects(numel(figs), 2);
	for i = 1:numel(figs)
		figs(i) = figure( ...
			'Color','white', ...
			'Units','pixels', ...
			'Position',[100 100 1200 400]);

		tiles(i) = tiledlayout(figs(i), 1, 2, ...
			'Padding','compact', ...
			'TileSpacing','compact');
		nexttile(tiles(i));
		hold on;
		nexttile(tiles(i));
		hold on;

		sgtitle(tiles(i), parameters.globaltitle, 'Interpreter','latex');
		axs(i, :) = findobj(tiles(i), 'Type', 'Axes');
		set(axs(i, :), ...
			'FontSize',13, ...
			'LineWidth',1.1, ...
			'TickDir','out', ...
			'TickLabelInterpreter','latex', ...
			'XMinorTick','on', ...
			'YMinorTick','on', ...
			'XScale', 'log', ...
			'YScale', 'log', ...
			'Layer','top');
		xlim(axs(i, :), [max([parameters.T, 1e-12]), 10.]);
		if i == 3
			set(axs(i, :), 'YScale', 'linear')
		end
		if i == 7 || i == 8
			set(axs(i, :), 'YScale', 'log', 'XScale', 'log')
			xlim(axs(i, :), [max([parameters.T, 1e-8]), 1e-5]);
		end
		for j = 1:2
			legend(axs(i, j), 'Interpreter', 'latex', 'Location','best','BackgroundAlpha', 0.5);
			xlabel(axs(i, j), '$\omega$','Interpreter','latex');
			grid(axs(i, j), 'on');
		end
	end

	Sf_s0 = zeros(1, numel(parameters.J2_by_J1));
	Sf_tau0 = zeros(1, numel(parameters.J2_by_J1));
	Sf_Tot0 = zeros(1, numel(parameters.J2_by_J1));
	chi_Sf_static = zeros(1, numel(parameters.J2_by_J1));
	chi_s0_static = zeros(1, numel(parameters.J2_by_J1));
	chi_tau0_static = zeros(1, numel(parameters.J2_by_J1));
	chi_SfTot0_static = zeros(1, numel(parameters.J2_by_J1));

	for iJ = 1:numel(results)
		res_i = results(iJ);
		if ~res_i.iscvg
			warning( ...
				'Skipping J1=%g because its DMFT loop did not converge.', ...
				J1);
			continue;
		end

		Sf_s0(iJ) = real(res_i.Sf_s0);
		Sf_tau0(iJ) = real(res_i.Sf_tau0);
		Sf_Tot0(iJ) = real(res_i.SfTot0);
		chi_Sf_static(iJ) = real(res_i.chi_Sf_static);
		chi_s0_static(iJ) = real(res_i.chi_s0_static);
		chi_tau0_static(iJ) = real(res_i.chi_tau0_static);
		chi_SfTot0_static(iJ) = real(res_i.chi_SfTot0_static);

		if plotFlow
			plotE(...
				res_i.nrgdataz{1},...
				'Emax',3, ...
				'title', res_i.title, ...
				'FontSize', 11, ...
				'gcf', {'Units','centimeters','Position',[2 2 12 14]}, ...
				'dE',1e-4 ...
				);
			hflow = gcf;
			ax = gca;
			ax.Title.Interpreter = 'latex';

			flows_combined(iJ) = sprintf(...
				'%s-flow-%s.pdf', ...
				prefix, res_i.paramID...
				);
			exportgraphics( ...
				hflow, ...
				flows_combined(iJ), ...
				'ContentType','vector', ...
				'BackgroundColor','white');
			close(hflow);
		end
		ocont = res_i.ocont;

		%% Local lattice spectral function
		A = -imag(res_i.G)/pi;
		A_down = -imag(res_i.G_down)/pi;
		A_anom = -imag(res_i.G_down_down)/pi;

		plot(axs(1, 1), ocont, A(:, 1), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(1, 1), '$A_{s}$','Interpreter','latex');
		plot(axs(1, 2), ocont, A(:, 2), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(1, 2), '$A_{v}$','Interpreter','latex');

		plot(axs(2, 1), ocont, -imag(res_i.SE(:, 1)), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(2, 1), '$\Sigma^{\prime\prime}_{s}$','Interpreter','latex');
		plot(axs(2, 2), ocont, -imag(res_i.SE(:, 2)), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(2, 2), '$\Sigma^{\prime\prime}_{v}$','Interpreter','latex');

		plot(axs(3, 1), ocont, A_down, 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(3, 1), '$A_{0,\downarrow}$','Interpreter','latex');
		plot(axs(3, 2), ocont, A_anom, 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(3, 2), '$\tilde A_{0,\downarrow}$','Interpreter','latex');

		plot(axs(4, 1), ocont, res_i.RhoV2(:, 1), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(4, 1), '$(\rho V^2)_s$','Interpreter','latex');
		plot(axs(4, 2), ocont, res_i.RhoV2(:, 2), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(4, 2), '$(\rho V^2)_v$','Interpreter','latex');

		plot(axs(5, 1), ocont, res_i.chi_s0, 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(5, 1), '$\chi_{s_0}$','Interpreter','latex');
		plot(axs(5, 2), ocont, res_i.chi_tau0, 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(5, 2), '$\chi_{\tau_0}$','Interpreter','latex');

		plot(axs(6, 1), ocont, real(res_i.SE(:, 1)), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(6, 1), '$\Sigma^\prime_{s}$','Interpreter','latex');
		plot(axs(6, 2), ocont, real(res_i.SE(:, 2)), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(6, 2), '$\Sigma^\prime_{v}$','Interpreter','latex');

		plot(axs(7, 1), ocont, gradient(-imag(res_i.SE(:, 1)), ocont), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(7, 1), '$d\Sigma^{\prime\prime}_{s}/d\omega$','Interpreter','latex');
		plot(axs(7, 2), ocont, gradient(-imag(res_i.SE(:, 2)), ocont), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(7, 2), '$d\Sigma^{\prime\prime}_{v}/d\omega$','Interpreter','latex');

		plot(axs(8, 1), ocont, -gradient(real(res_i.SE(:, 1)), ocont), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(8, 1), '$-d\Sigma^\prime_{s}/d\omega$','Interpreter','latex');
		plot(axs(8, 2), ocont, -gradient(real(res_i.SE(:, 2)), ocont), 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(8, 2), '$-d\Sigma^\prime_{v}/d\omega$','Interpreter','latex');

		plot(axs(9, 1), ocont, res_i.T_up, 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(9, 1), '$T_\uparrow$','Interpreter','latex');
		plot(axs(9, 2), ocont, res_i.T_down, 'LineWidth',1.7, 'DisplayName', res_i.title);
		ylabel(axs(9, 2), '$T_\downarrow$','Interpreter','latex');

	end

	names = {"maj_SF", "maj_iSE", "c_SF", "RhoV2", "Chi", "maj_rSE", "diffiSE", "diffrSE", "Tmatrix"};
	for f = 1:numel(names)
		exportgraphics(...
			tiles(f), ...
			sprintf( ...
				'%s-%s-Lambda=%g-Nkeep=%d.pdf', ...
				prefix, names{f}, parameters.Lambda, parameters.Nkeep), ...
			'ContentType','vector', ...
			'BackgroundColor','white');
	end
	close all;


	fig = figure( ...
		'Color','white', ...
		'Units','pixels', ...
		'Position',[100 100 1200 400]);

	tiles = tiledlayout(fig, 1, 2, ...
		'Padding','compact', ...
		'TileSpacing','compact');
	axs(1) = nexttile(tiles);
	hold(axs(1), 'on');

	axs(2) = nexttile(tiles);
	hold(axs(2), 'on');

	sgtitle(tiles, parameters.globaltitle, 'Interpreter','latex');
	axs = findobj(tiles, 'Type', 'Axes');
	set(axs, ...
		'FontSize',13, ...
		'LineWidth',1.1, ...
		'TickDir','out', ...
		'TickLabelInterpreter','latex', ...
		'XMinorTick','on', ...
		'YMinorTick','on', ...
		'Layer','top');
	for j = 1:2
		legend(axs(j), 'Interpreter', 'latex', 'Location','best','BackgroundAlpha', 0.5);
		xlabel(axs(j), '$J_2 / J_1$','Interpreter','latex');
		grid(axs(j), 'on');
	end
	plot(axs(1), parameters.J2_by_J1, [Sf_s0(:), Sf_tau0(:), Sf_Tot0(:)]);
	legend(axs(1), {'$\langle S_f \cdot s_0\rangle$', '$\langle S_f \cdot \tau_0\rangle$', '$\langle S_f \cdot (s_0 + \tau_0)\rangle$'});

	plot(axs(2), parameters.J2_by_J1, [chi_Sf_static(:), chi_s0_static(:), chi_SfTot0_static(:)]);
	legend(axs(2), {'$\chi^{\prime}_{S_f}(0)$', '$\chi^{\prime}_{s_0}(0)$', '$\chi^{\prime}_{S_f \cdot (s_0 + \tau_0)}(0)$'});
	set(axs(2), 'YScale', 'log');

	exportgraphics(...
		tiles, ...
		sprintf( ...
			'%s-static-Lambda=%g-Nkeep=%d.pdf', ...
			prefix, parameters.Lambda, parameters.Nkeep), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close all;
end
