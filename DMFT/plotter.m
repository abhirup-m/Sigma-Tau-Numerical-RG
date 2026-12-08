function plotter(results, parameters, plotFlow)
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

	figs = gobjects(1, 3);
	for i = 1:3
		figs(i) = figure( ...
			'Color','white', ...
			'Units','pixels', ...
			'Position',[100 100 1200 400]);

		tiles(i) = tiledlayout(figs(i), 1, 2, ...
			'Padding','compact', ...
			'TileSpacing','compact');

		sgtitle(tiles(i), parameters.globaltitle, 'Interpreter','latex');
		set(findobj(tiles(i), 'Type', 'Axes'), ...
			'FontSize',13, ...
			'LineWidth',1.1, ...
			'TickDir','out', ...
			'TickLabelInterpreter','latex', ...
			'XMinorTick','on', ...
			'YMinorTick','on', ...
			'Layer','top');
		legend(findobj(tiles(i), 'Interpreter', 'latex', 'Location','best','BackgroundAlpha', 0.5);
		xlabel(findobj(tiles(i),'$\omega$','Interpreter','latex');
		grid(findobj(tiles(i),'on');
	end

	peak_area = [];

	for iJ = 1:numel(results)
		res_i = results(iJ);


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

		fig_iJ = figure( ...
			'Color','white', ...
			'Units','pixels', ...
			'Position',[100 100 1100 1100]);

		layout_iJ = tiledlayout(fig_iJ, 3, 3, ...
			'Padding','compact', ...
			'TileSpacing','compact');

		allAxes_iJ = {nexttile(layout_iJ,1)};
		sgtitle(layout_iJ, res_i.title, 'Interpreter','latex');
		for i = 1:9
			if i > 1
				allAxes_iJ{i} = nexttile(layout_iJ,i);
			end
			hold(allAxes_iJ{i},'on');
			grid(allAxes_iJ{i},'on');
			set(allAxes_iJ{i}, ...
				'FontSize',13, ...
				'LineWidth',1.1, ...
				'TickDir','out', ...
				'TickLabelInterpreter','latex', ...
				'XMinorTick','on', ...
				'YMinorTick','on', ...
				'Layer','top');
			legend(allAxes_iJ{i}, 'Interpreter', 'latex', 'Location','best');
			xlabel(allAxes_iJ{i},'$\omega$','Interpreter','latex');
		end

		if ~res_i.iscvg
			warning( ...
				'Skipping J1=%g because its DMFT loop did not converge.', ...
				J1);
		end
		ocont = res_i.ocont;

		%% Local lattice spectral function
		A = -imag(res_i.G)/pi;
		Accdag = -imag(res_i.G_ccdag)/pi;
		Acc = -imag(res_i.G_cc)/pi;

		plot(allAxes_iJ{1}, ocont, A(:, 1), '-o', 'LineWidth',1.7, 'DisplayName', "$\gamma_0$");
		plot(allAxes_iJ{1}, ocont, A(:, 2), '-.', 'LineWidth',1.7, 'DisplayName', "$\gamma_1$");
		% plot(allAxes_iJ{1}, ocont, res_i.M_down_plus, '-o', 'LineWidth',1.7, 'DisplayName', "$c_{0,\downarrow} + c_{0,\downarrow}^\dagger$");
		% plot(allAxes_iJ{1}, ocont, res_i.M_down_minus, '-.', 'LineWidth',1.7, 'DisplayName', "$c_{0,\downarrow} - c_{0,\downarrow}^\dagger$");
		set(allAxes_iJ{1},'XScale','log','YScale', 'log');
		ylim(allAxes_iJ{1}, [1e-4, Inf]);
		xlim(allAxes_iJ{1}, [max([res_i.parameters.T, 1e-12]), 10.]);
		ylabel(allAxes_iJ{1},'$A_{c,\sigma}(\omega)$','Interpreter','latex');

		% A(A(:, 2) < 1e-10, 2) = 1e-10;
		plot(allAxes{1}, ocont, A(:, 1), 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		set(allAxes{1},'XScale','log', 'YScale', 'log');
		ylabel(allAxes{1},'$A_{\Psi_0}(\omega)$','Interpreter','latex');
		xlim(allAxes{1}, [max([res_i.parameters.T, 1e-12]), 1e-3]);

		plot(allAxes{2}, ocont, A(:, 2), 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		set(allAxes{2},'XScale','log', 'YScale', 'log');
		ylabel(allAxes{2},'$A_{\Psi_1}(\omega)$','Interpreter','latex');
		xlim(allAxes{2}, [max([res_i.parameters.T, 1e-12]), 1e-3]);

		% ocont_pos = ocont(ocont > 0);
		% A_pos = A(ocont > 0, 2);
		% [~, pklocs, ~, ~] = findpeaks(A_pos);
		% [~, vallocs, ~, ~] = findpeaks(-A_pos);
		% display(sprintf("Peak = %g, valley = %g", ocont_pos(pklocs(1)), ocont_pos(vallocs(1))));
		% peak_area(iJ) = trapz(ocont_pos(pklocs(1):vallocs(2)), A_pos(pklocs(1):vallocs(1)));

		% % Smooth only for locating extrema. Integrate the unsmoothed spectrum.
		% y_Smooth = smoothdata(A_pos,'sgolay',21);
		% xlog = log10(ocont_pos);
		%
		% % The zero-frequency peak is an endpoint peak.
		% % Locate its representative maximum within the lowest frequency decade.
		% ilow = find(xlog <= xlog(1) + 1);
		% [~,j] = max(y_Smooth(ilow));
		% ipeak = ilow(j);
		%
		% % Ignore very small numerical minima:
		% minProminence = 1e-11 * range(y_Smooth);
		% display(minProminence);
		%
		% % Work in log-frequency so MinPeakDistance means decades.
		% [~,valleyLog,~,p] = findpeaks( ...
		% 	-y_Smooth, xlog, ...
		% 	'MinPeakProminence',minProminence, ...
		% 	'MinPeakDistance',0.5 ...
		% 	);
		%
		% display(valleyLog)
		% display(p)
		% [~,ivalley] = min(abs(xlog-valleyLog(1)));
		%
		% % Excess area above the value at the separating valley.
		% background = y_Smooth(ivalley);
		% peak_area(iJ) = trapz(ocont_pos(1:ivalley), A_pos(1:ivalley)-background);
		% display(ocont_pos(ivalley))

		plot(allAxes_iJ{2}, ocont, -imag(res_i.SE(:, 1)), 'LineWidth',1.7, 'DisplayName',"$\sigma=\uparrow$");
		plot(allAxes_iJ{2}, ocont, -imag(res_i.SE(:, 2)), 'LineWidth',1.7, 'DisplayName', "$\sigma=\downarrow$");
		set(allAxes_iJ{2},'XScale','log','YScale', 'log');
		xlim(allAxes_iJ{2}, [max([res_i.parameters.T / 10, 1e-12]), 10.]);
		ylabel(allAxes_iJ{2},'$\Sigma^{\prime\prime}_{c,\sigma}(\omega)$','Interpreter','latex');

		plot(allAxes{5}, ocont, real(res_i.SE(:, 1)), 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		set(allAxes{5},'XScale','log'); % , 'YScale', 'log');
		xlim(allAxes{5}, [max([res_i.parameters.T, 1e-12]), 1e-3]);
		ylabel(allAxes{5},'$\Sigma^\prime_{\Psi_0}(\omega)$','Interpreter','latex');

		plot(allAxes{3}, ocont, Accdag, 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		set(allAxes{3},'XScale', 'log'); % , 'YScale', 'log');
		xlim(allAxes{3}, [max([res_i.parameters.T, 1e-12]), 1e-3]);
		ylabel(allAxes{3},'$A_{c,c^\dagger}(\omega)$','Interpreter','latex');

		plot(allAxes{4}, ocont, Acc, 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		set(allAxes{4},'XScale', 'log'); % , 'YScale', 'log');
		xlim(allAxes{4}, [max([res_i.parameters.T, 1e-12]), 1e-3]);
		ylabel(allAxes{4},'$A_{c,c}(\omega)$','Interpreter','latex');

		ocont = res_i.ocontChi;
		loglog(allAxes_iJ{3}, ocont, res_i.chi_Sf, '-s', 'LineWidth',1.7, 'DisplayName', '$\hat O = S^z_f$');
		loglog(allAxes_iJ{3}, ocont, res_i.chi_s0, '-o', 'LineWidth',1.7, 'DisplayName', '$\hat O = S^z_0$');
		loglog(allAxes_iJ{3}, ocont, res_i.chi_tau0, '-x', 'LineWidth',1.7, 'DisplayName', '$\hat O = \tau^z_0$');
		loglog(allAxes_iJ{3}, ocont, res_i.chi_SfTot0, '-.', 'LineWidth',1.7, 'DisplayName', '$\hat O = S^z_f + \frac{J2}{J1} \tau_0^z$');
		loglog(allAxes_iJ{3}, ocont, res_i.chi_Sf_minus_s0, '--', 'LineWidth',1.7, 'DisplayName', '$\hat O = S^z_f - S^z_0$');
		loglog(allAxes_iJ{3}, ocont, res_i.chi_Sf_minus_C0, 'LineWidth',1.7, 'DisplayName', '$\hat O = S^z_f - \tau_0^z$');
		ylabel(allAxes_iJ{3},'$\chi^{\prime\prime}_{\hat O}(\omega)$','Interpreter','latex');
		xlim(allAxes_iJ{3}, [max([res_i.parameters.T / 10, 1e-12]), 10.]);
		set(allAxes_iJ{3},'XScale','log','YScale','log', 'XMinorGrid', 'off', 'YMinorGrid', 'off');

		chi_Sf = res_i.chi_Sf;
		chi_Sf(chi_Sf < 1e-15) = 1e-15;
		plot(allAxes{6}, ocont, -imag(res_i.SE(:, 1)), 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		set(allAxes{6},'XScale','log','YScale','log');
		xlim(allAxes{6}, [max([res_i.parameters.T, 1e-12]), 1e-3]);
		ylabel(allAxes{6},'$\Sigma^{\prime\prime}_{\Psi_0}$','Interpreter','latex');

		x = log(ocont(ocont > 0));
		y = log(res_i.chi_tau0(ocont > 0));
		dx = gradient(x);
		d2y = gradient(gradient(y) ./ dx);
		d2logchidlogomega2 = d2y ./ dx;
		% plot(allAxes{4}, x, real(d2logchidlogomega2), 'LineWidth',1.7, 'DisplayName', res_i.dispname);
		% xlim(allAxes{4}, [-10, -2]);
		% ylabel(allAxes{4},'$d^2\log\chi^{\prime\prime}_{S_f^z}/d(\log\omega)^2$','Interpreter','latex');

		semilogx(allAxes_iJ{4}, ocont(ocont > 0), res_i.RhoV2(ocont > 0, 1), '-o', 'LineWidth',1.7, 'DisplayName', "$\sigma=\uparrow$");
		semilogx(allAxes_iJ{4}, ocont(ocont > 0), res_i.RhoV2(ocont > 0, 2), '-x', 'LineWidth',1.7, 'DisplayName', "$\sigma=\downarrow$");
		semilogx(allAxes_iJ{4}, -ocont(ocont < 0), res_i.RhoV2(ocont < 0, 1), '-.', 'LineWidth',1.7, 'DisplayName', "$\sigma=\uparrow$");
		semilogx(allAxes_iJ{4}, -ocont(ocont < 0), res_i.RhoV2(ocont < 0, 2), '--', 'LineWidth',1.7, 'DisplayName', "$\sigma=\downarrow$");
		ylim(allAxes_iJ{4}, [1e-5, Inf]);
		ylabel(allAxes_iJ{4},'$(\rho V^2)_\sigma(\omega)$','Interpreter','latex');
		set(allAxes_iJ{4},'XScale', 'log', 'YScale', 'log');

		f = res_i.ff{1};
		g = res_i.gg{1};
		f = reshape(f,size(f,1),[]);
		g = reshape(g,size(g,1),[]);
		n = (1:size(f,1)).';
		scaleFactor = parameters.Lambda.^(n/2);
		fScaled = scaleFactor .* f;
		gScaled = scaleFactor .* g;

		plot(allAxes_iJ{5},n,abs(f),'o-','LineWidth',1.7, 'DisplayName', "$|f_n|$");
		plot(allAxes_iJ{5},n,abs(fScaled),'x-','LineWidth',1.7, 'DisplayName', "$\Lambda^{n/2}|f_n|$");
		xlabel(allAxes_iJ{5},'Wilson site $n$','Interpreter','latex');
		ylabel(allAxes_iJ{5},'$f_n$','Interpreter','latex');

		plot(allAxes_iJ{6},n,real(g),'o-','LineWidth',1.7, 'DisplayName', "$|g_n|$");
		plot(allAxes_iJ{6},n,real(gScaled),'x-','LineWidth',1.7, 'DisplayName', "$\Lambda^{n/2}\mathrm{Re} g_n$");
		xlabel(allAxes_iJ{6},'Wilson site $n$','Interpreter','latex');
		ylabel(allAxes_iJ{6},'$g_n$','Interpreter','latex');

		% plot(allAxes_iJ{7},res_i.SentExc / log(2),'LineWidth',1.7, 'DisplayName', "excess");
		% plot(allAxes_iJ{7},res_i.SentTotal / log(2),'LineWidth',1.7, 'DisplayName', "total");
		% xlabel(allAxes_iJ{7},'NRG step','Interpreter','latex');
		% ylabel(allAxes_iJ{7},'thermal entropy','Interpreter','latex');

		dynamics_combined(iJ) = sprintf( ...
			'%s-dynamics-%s.pdf', ...
			prefix, res_i.paramID ...
			);
		exportgraphics(...
			layout_iJ, ...
			dynamics_combined(iJ), ...
			'ContentType','vector', ...
			'BackgroundColor','white');
		close(fig_iJ);
	end

	exportgraphics(...
		layout, ...
		sprintf( ...
			'%s-overlapped-Lambda=%g-Nkeep=%d.pdf', ...
			prefix, parameters.Lambda, parameters.Nkeep), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close(fig);

	fig = figure( ...
		'Color','white', ...
		'Units','pixels', ...
		'Position',[100 100 1850 820]);

	layout = tiledlayout(fig, 2, 2, ...
		'Padding','compact', ...
		'TileSpacing','compact');

	allAxes = {nexttile(layout,1)};

	sgtitle(layout, parameters.globaltitle, 'Interpreter','latex');
	for i = 1:4
		if i > 1
			allAxes{i} = nexttile(layout,i);
		end
		hold(allAxes{i},'on');
		grid(allAxes{i},'on');
		set(allAxes{i}, ...
			'FontSize',13, ...
			'LineWidth',1.1, ...
			'TickDir','out', ...
			'TickLabelInterpreter','latex', ...
			'XMinorTick','on', ...
			'YMinorTick','on', ...
			'Layer','top');
		legend(allAxes{i}, 'Interpreter', 'latex', 'Location','best');
		xlabel(allAxes{i}, parameters.xlabel, 'Interpreter','latex');
	end

	statics = zeros(12, numel(results));
	for i = 1:numel(results)
		ri = results(i);
		statics(:, i) = [ri.A0, ri.SE0, ri.chiStatic', ri.Sf_s0, ri.Sf_tau0];
	end
	plot(allAxes{1}, parameters.xvals, statics(1, :), 'LineWidth',1.7, 'DisplayName', '$\sigma = \uparrow$');
	plot(allAxes{1}, parameters.xvals, statics(2, :), '-o', 'LineWidth',1.7, 'DisplayName', '$\sigma = \downarrow$');
	ylabel(allAxes{1}, '$A_\sigma(\omega \to 0)$','Interpreter','latex');
	set(allAxes{1}, 'YScale','log');

	plot(allAxes{2}, parameters.xvals, statics(3, :), '-x', 'LineWidth',1.7, 'DisplayName', '$\sigma = \uparrow$');
	plot(allAxes{2}, parameters.xvals, statics(4, :), '-.', 'LineWidth',1.7, 'DisplayName', '$\sigma = \downarrow$');
	ylabel(allAxes{2}, '$-\Sigma^{\prime\prime}_\sigma(\omega \to 0)$','Interpreter','latex');
	set(allAxes{2}, 'YScale','log');

	% chiStatic = [results(:).chiStatic];
	plot(allAxes{3}, parameters.xvals, statics(5, :), 'LineWidth',1.7, 'DisplayName', '$\hat O = S_f^z$');
	plot(allAxes{3}, parameters.xvals, statics(6, :), '-s', 'LineWidth',1.7, 'DisplayName', '$\hat O = S_0^z$');
	plot(allAxes{3}, parameters.xvals, statics(7, :), '-o', 'LineWidth',1.7, 'DisplayName', '$\hat O = \tau_0^z$');
	plot(allAxes{3}, parameters.xvals, statics(8, :), '-x', 'LineWidth',1.7, 'DisplayName', '$\hat O = S_0^z + \tau_0^z$');
	plot(allAxes{3}, parameters.xvals, statics(9, :), '-.', 'LineWidth',1.7, 'DisplayName', '$\hat O = S_0^z - s_0^z$');
	plot(allAxes{3}, parameters.xvals, statics(10, :), '--', 'LineWidth',1.7, 'DisplayName', '$\hat O = S_0^z - \tau_0^z$');
	ylabel(allAxes{3}, '$T \chi_0(\hat O)$','Interpreter','latex');
	set(allAxes{3}, 'YScale','log');

	ylabel(allAxes{4}, '$\langle \hat O \rangle$','Interpreter','latex');
	plot(allAxes{4}, parameters.xvals, statics(11, :), 'LineWidth',1.7, 'DisplayName', '$\hat O = \mathbf S_f\cdot\mathbf S_0$');
	plot(allAxes{4}, parameters.xvals, statics(12, :), '--', 'LineWidth',1.7, 'DisplayName', '$\hat O = \mathbf S_f\cdot\mathbf \tau_0$');
	ylabel(allAxes{4}, '$\langle \hat O \rangle$','Interpreter','latex');

	for a = 1:numel(allAxes)
		set(allAxes{a},'XScale', parameters.xscale);
	end

	exportgraphics(...
		layout,...
		sprintf( ...
			'%sstatics-Lambda=%g-Nkeep=%d.pdf', ...
			prefix, ...
			parameters.Lambda, ...
			parameters.Nkeep), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close all;
	system(sprintf("pdfunite %s %sdynamics-Lambda=%g-Nkeep=%d.pdf",...
		join(dynamics_combined),...
		prefix, ...
		parameters.Lambda, ...
		parameters.Nkeep...
	));
	if plotFlow
		system(sprintf("pdfunite %s %sflows-Lambda=%g-Nkeep=%d.pdf",...
			join(flows_combined),...
			prefix, ...
			parameters.Lambda, ...
			parameters.Nkeep...
		));
	end
end
