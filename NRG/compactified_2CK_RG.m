clear

num_threads_SL(10); % to use multiple cores
Lambda = 3;
T = 1e-11;
Nkeep = 400;
RhoV2 = 1.;

J1 = 0.1;
for J2_by_J1 = [1.0, 0.5, 0.0]
	J2 = J2_by_J1 * J1;
	model = sigmaTau(RhoV2, T, J1, J2, Lambda);
	nrgdata = sprintf(...
		'./_data/C2CK/RhoV2=%g-T=%g-Nkeep=%d-Lambda=%g', ...
		RhoV2, T,Nkeep,Lambda);
	NRG_SL(nrgdata, model.H0_K00, model.A0, Lambda, model.ff{1}(2:end), model.FF, model.ZF, 'Nkeep', Nkeep);
    getRhoFDM(nrgdata,T,'-v');
	plotE( ...
		nrgdata, ...
		'title', sprintf( ...
			'$J_2 / J_1 = %g, T = %g, \\Lambda = %g, N_\\mathrm{keep} = %d$', ...
			J2 / J1, T, Lambda, Nkeep), ...
		'Emax',3);
	hflow = gcf;
	ax = gca;
	ax.Title.Interpreter = 'latex';
	ax.Title.FontSize = 16;
	exportgraphics( ...
		hflow, ...
		sprintf( ...
			'compact-2CK-NRG-J1=%g-J2=%g-Lambda=%g-Nkeep=%d-T=%g.pdf', ...
			J1,J2,Lambda,Nkeep,T), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close(hflow);

	ops = [model.Fs_up; model.Fs_up_dag; model.Fs_dn; model.Fs_dn_dag];
	labels = {"c_\uparrow"; "c^\dagger_\uparrow"; "c_\downarrow"; "c^\dagger_\downarrow"};
	labelsDag = {"c^\dagger_\uparrow"; "c_\uparrow"; "c^\dagger_\downarrow"; "c_\downarrow"};
	desc = strings(16, 1);
	opsLeft = QSpace(16,1);
	opsRight = QSpace(16, 1);
	i = 1;
	for l = 1:numel(ops)
		for r = 1:numel(ops)
			opsLeft(i) = ops(l);
			opsRight(i) = ops(r);
			desc(i) = labels{l} + "||" + labelsDag{r};
			i = i + 1;
		end
	end

    [odisc,Adiscs,sigmak,Aw0] = getAdisc(nrgdata,opsLeft,opsRight,model.ZF,'Z_L00',model.ZL);

	fig = figure( ...
		'Color','white', ...
		'Units','pixels', ...
		'Position',[100 100 1200 1200]);

	layout = tiledlayout(fig, 4, 4, ...
		'Padding','compact', ...
		'TileSpacing','compact');

	Acont = {};
	for i = 1:numel(Adiscs)
		[ocont, Acont{i}] = getAcont(odisc, Adiscs{i}, sigmak, T/5);
		ax = nexttile(layout,i);
		set(ax, ...
			'TickDir','out', ...
			'TickLabelInterpreter','latex', ...
			'XMinorTick','on', ...
			'YMinorTick','on', ...
			'Layer','top');
		plot(ax, ocont(ocont > 0), Acont{i}(ocont > 0), 'LineWidth', 2);
		hold on;
		plot(ax, -ocont(ocont < 0), Acont{i}(ocont < 0), '--', 'LineWidth', 2);
		xlim(ax, [1e-12, 10])
		set(ax,'XScale', 'log');
		xlabel(ax, '$\omega$','Interpreter','latex');
		ylabel(ax, sprintf("$ \\langle \\langle %s \\rangle \\rangle $", desc(i)),'Interpreter','latex');
		ax.FontSize = 16;
	end
	exportgraphics(...
		layout, ...
		sprintf("C2CK-All-SF-%g-%g-%e-%g-%d.pdf", J2_by_J1, J1, T, Lambda, Nkeep), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close all;

	%% 1: -+, 2: --, 5: ++, 6: +-
	%% 11: -+, 12: --, 15: ++, 16: +-
	M = {};
	% diagonal Majorana correlators
	M{1} = 0.5 * (Acont{1} + Acont{5} + Acont{2} + Acont{6}); % u++
	M{5} = 0.5 * (Acont{11} + Acont{15} + Acont{12} + Acont{16}); % d++
	M{2} = 0.5 * (Acont{1} - Acont{5} - Acont{2} + Acont{6}); % u--
	M{6} = 0.5 * (Acont{11} - Acont{15} - Acont{12} + Acont{16}); % d--

	% offdiagonal Majorana correlators
	M{3} = 0.5i * (Acont{1} + Acont{5} - Acont{2} - Acont{6}); % u+-
	M{7} = 0.5i * (Acont{11} + Acont{15} - Acont{12} - Acont{16}); % d+-
	M{4} = 0.5i * (-Acont{1} + Acont{5} - Acont{2} + Acont{6}); % u-+
	M{8} = 0.5i * (-Acont{11} + Acont{15} - Acont{12} + Acont{16}); % d-+
	desc = {"u++", "u--", "u+-", "u-+", "d++", "d--", "d+-", "d-+"};
	

	fig = figure( ...
		'Color','white', ...
		'Units','pixels', ...
		'Position',[100 100 1000 1000]);

	layout = tiledlayout(fig, 2, 2, ...
		'Padding','compact', ...
		'TileSpacing','compact');

	for i = 1:4
		ax = nexttile(layout, i);
		set(ax, ...
			'TickDir','out', ...
			'TickLabelInterpreter','latex', ...
			'XMinorTick','on', ...
			'YMinorTick','on', ...
			'Layer','top');
		plot(ax, ocont, M{2 * i - 1}, 'DisplayName', desc{2 * i - 1}, 'LineWidth', 2);
		hold on;
		plot(ax, ocont, M{2 * i}, '--', 'DisplayName', desc{2 * i}, 'LineWidth', 2);
		hold off;
		xlim(ax, [1e-12, 10]);
		ylim(ax, [1e-10, Inf]);
		set(ax,'XScale', 'log');
		xlabel(ax, '$\omega$','Interpreter','latex');
		ylabel(ax, sprintf("$ \\langle \\langle %s \\rangle \\rangle $", desc{2 * i - 1}),'Interpreter','latex');
		legend(ax, 'Interpreter', 'latex', 'Location','best','BackgroundAlpha', 0.5);
		ax.FontSize = 16;
	end
	exportgraphics(...
		layout, ...
		sprintf("C2CK-M-SF-%g-%g-%e-%g-%d.pdf", J2_by_J1, J1, T, Lambda, Nkeep), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close all;
end
