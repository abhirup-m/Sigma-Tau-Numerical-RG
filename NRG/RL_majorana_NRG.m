function model = RL_majorana_NRG_bench(V, nkeep, Lambda, PG, T, majorana_vals)
	num_threads_SL(10); % to use multiple cores

	model = RL_majorana(V);
	Rhoin = [];
	nz = 1;
	D = 1;
	delta = [0, 0];
	nrgdata = './_data/RL_majorana/RL_majorana';
	ocont = getAcont(0,0,0,0);
	RhoV2 = zeros(numel(ocont), 2);
	inside = abs(ocont) <= D;
	for i = 1:2
		if PG(i)
			delta(i) = D/100;
		end
		inside = (delta(i) <= abs(ocont)) & (abs(ocont) <= D);
		RhoV2(inside, i) = V(i)^2 / (D - delta(i));
	end
	eta = T / 5;
	Gexact = ExactHardGap(ocont, eta, D, delta, V, PG);
	eta_disc = 1e-14;
	Adisc = {};
	Acont = {};
	for j = 1:numel(majorana_vals)
		[ocont,SE,nrgdataz,~] = impSE(...
		   model.Hmu, model.HU, model.A0, model.maj, ...
		   model.Zs, RhoV2, T, Lambda, nz, nkeep, ...
		   nrgdata, 'Z_L00', model.ZL, 'Majorana', majorana_vals(j), ...
		   'NRG_SL', {'deps', 1e-12},...
		   ... 'NRG_SL', {'FNfac', 1.0, 'Etrunc', [], 'ETRUNC', []},...
		   'doZLD',{'Majorana', @preserve } ...
		   );
		SFops = [model.FL; model.maj(1); model.maj(2)];
		[odisc,Adisc{j},sigmak,Aw0] = getAdisc(nrgdataz{1},SFops,SFops,model.Zs,'Z_L00', model.ZL, 'w0', true);
		Gexact_disc = ExactHardGap(odisc, 1e-14, D, delta, V, PG);
		odisc_extended = [odisc(1)^2 / odisc(2), odisc', odisc(end)^2 / odisc(end-1)]';
		domega = sqrt(odisc) .* (sqrt(odisc_extended(3:end)) - sqrt(odisc_extended(1:end-2)));
		% h = median(diff(log(odisc(odisc > 0))));
		Acont{j} = zeros(numel(ocont), 3);
		eta = T/5;
		for i = 1:numel(SFops)
			[ocont,Acont{j}(:, i)] = getAcont(odisc, Adisc{j}{i}, sigmak, eta, 'alphaz', 1/nz, 'ocont', ocont, 'Lfun', 'L');
		end
		% display(Acont{j}((ocont > 10^(-10)) & (ocont < 10^(-9.5)), 1))
		% display(-imag(Gexact((ocont > 10^(-10)) & (ocont < 10^(-9.5)), 1)) / pi)
		% display(Acont{j}((ocont > 10^(-10)) & (ocont < 10^(-9.5)), 1) + imag(Gexact((ocont > 10^(-10)) & (ocont < 10^(-9.5)), 1)) / pi)

		% for j = 2:3
		% 	W = sum(Adisc{j}, 2);
		% 	ids = find(W ~= 0);
		% 	for k = ids(:).'
		% 		dw = ocont - odisc(k);
		% 		Acont(:,j) = Acont(:,j) + W(k)*(eta/pi) ./ (dw.^2 + eta^2);
		% 	end
		% end
	end
	save(sprintf('RL_majorana_NRG-%g-%g-%.1e-%d-%g-%d-%d.mat', V(1), V(2), T, nkeep, Lambda, PG(1), PG(2)))
	figs = figure( ...
		'Color','white', ...
		'Units','pixels', ...
		'Position',[100 100 1000 550]);

	t = tiledlayout(figs, 3, 3, ...
		'Padding','compact', ...
		'TileSpacing','compact');
	ylabels = {...
		{'$A^\mathrm{disc}_{f,f^\dagger}(\omega) / \Delta|\omega|$', '$A^\mathrm{disc}_{a_0, a_0}(\omega) / \Delta|\omega|$', '$A^\mathrm{disc}_{b_0, b_0}(\omega) / \Delta|\omega|$'}, ...
		{'$A_{f,f^\dagger}(\omega)$', '$A_{a_0, a_0}(\omega)$', '$A_{b_0, b_0}(\omega)$'}, ...
		{'$|A_{f,f^\dagger} - A^\mathrm{exact}_{f,f^\dagger}| / A^\mathrm{exact}_{f,f^\dagger}$', '$|A_{a_0, a_0} - A^\mathrm{exact}_{a_0, a_0}| / A^\mathrm{exact}_{a_0, a_0}$', '$|A_{b_0, b_0} - A^\mathrm{exact}_{b_0, b_0}| / A^\mathrm{exact}_{b_0, b_0}$'}, ...
		};
	labels = {"$t_2/t_1=1$", "$t_2/t_1=1.4$", "$t_2/t_1=2$", "dimerised"};
	styles = {"-", "-.", "--", ":"};
	for j = 1:3 % loop over disc vs cont vs error
		for i = 1:numel(SFops) % loop over {Af, Aa, Ab}
			ax = nexttile(t);
			set(ax, ...
				'FontSize',14, ...
				'LineWidth',1.1, ...
				'TickDir','out', ...
				'TickLabelInterpreter','latex', ...
				'XMinorTick','on', ...
				'YMinorTick','on', ...
				'Layer','top');
			hold on;
			msk = odisc > 0;
			switch j
				case 1
					for k = 1:numel(majorana_vals) % loop over approaches (types 2,3,4)
						plot(ax, odisc(msk), sum(real(Adisc{k}{i}(msk, :)), 2) ./ domega(msk), styles{k}, 'LineWidth', 2, 'DisplayName', labels{k});
						% p.Color(4) = 1.0 / k;
					end
					plot(ax, odisc(msk), -imag(Gexact_disc(msk, i)) / pi, "--", 'LineWidth', 2, 'DisplayName', 'Exact');
					ylim(gca, [1e-10, inf]);
				case 2
					for k = 1:numel(majorana_vals) % loop over approaches (types 2,3,4)
						plot(ax, ocont, real(Acont{k}(:, i)), styles{k}, 'LineWidth',2, 'DisplayName', labels{k});
						% p.Color(4) = 1.0 / k;
					end
					plot(ax, ocont, -imag(Gexact(:, i)) / pi, '--', 'LineWidth', 2, 'DisplayName', 'Exact');
					ylim(gca, [1e-10, inf]);
				case 3
					for k = 1:numel(majorana_vals) % loop over approaches (types 2,3,4)
						plot(ax, ocont, abs(real(Acont{k}(:, i)) + imag(Gexact(:, i)) / pi) ./ abs(imag(Gexact(:, i)) / pi) , styles{k}, 'LineWidth', 2, 'DisplayName', labels{k});
						% p.Color(4) = 1.0 / k;
					end
					ylim(gca, [1e-5, inf]);
			end
			set(gca, 'XScale', 'log');
			set(gca, 'YScale', 'log');
			xlim(gca, [1e-10, 2]);
			xlabel(gca, '$\omega$', 'Interpreter', 'latex');
			ylabel(gca, ylabels{j}{i}, 'Interpreter', 'latex');
			legend(gca, 'Location', 'best', 'Interpreter', 'latex');
		end
		sgtitle(sprintf('$T=%g, Nk=%g, \\Lambda=%g, \\mathrm{PG}_a=%d, \\mathrm{PG}_b=%d$', T, nkeep, Lambda, PG(1), PG(2)), 'Interpreter', 'latex')
	end
	exportgraphics(t, sprintf("Gffdag-%d-%.1e-%f-%d-%d.pdf",nkeep,T,Lambda,PG(1),PG(2)));
end

function oks = preserve(oks)
	msk = oks(:, 1) ~= oks(:, 2);
	oks(msk, 1:2) = false;
end

function Gexact = ExactPseudogap(ocont, eta, D, V, PG)
	w = ocont(:);
    z = w + 1i*eta;

    % Bare, normalized bath endpoint Green's functions.
    L = log(z + D) - log(z - D);
	g = zeros(numel(z), 2);
	Delta = zeros(numel(z), 2);
	for i = 1:2
		if PG(i)
			g(:, i) = (3/(2*D^3)) * (z.^2 .* L - 2*D*z);
		else
			g(:, i) = L / (2*D);
		end
	end
    % Both the impurity and bath spectra use these same denominators.
    Delta(:, 1) = 2*V(1)^2 * g(:, 1);
    Delta(:, 2) = 2*V(2)^2 * g(:, 2);

    GA = 1 ./ (z - Delta(:, 1));
    GB = 1 ./ (z - Delta(:, 2));

    Gffdag = 0.5 * (GA + GB);
    Gaa    = z .* g(:, 1) .* GA;
    Gbb    = z .* g(:, 2) .* GB;

    Gexact = [Gffdag, Gaa, Gbb];
end

function Gexact = ExactHardGap(ocont, T, D, delta, V, PG)

	eta = T;
    z = ocont(:) + 1i*eta;

	g = zeros(numel(z), 2);
	for i = 1:2
		if PG(i)
			g(:, i) = (log(z + D) - log(z + delta(i)) ...
				+ log(z - delta(i)) - log(z - D)) / (2*(D - delta(i)));
		else
			g(:, i) = (log(z + D) - log(z - D)) / (2*D);
		end
	end
    GA = 1 ./ (z - 2*V(1)^2*g(:, 1));
    GB = 1 ./ (z - 2*V(2)^2*g(:, 2));

    Gexact = [0.5*(GA + GB), z.*g(:, 1).*GA, z.*g(:, 2).*GB];
end

% Tvals = [1e-6;];
Tvals = [1e-6; 1e-10;];
for iT = 1:numel(Tvals)
	% RL_majorana_NRG_bench([0.1, 0.1], [false, false], Tvals(iT), 2);
	% RL_majorana_NRG_bench([0.1, 0.1], [true, true], Tvals(iT), 2);
	RL_majorana_NRG_bench([0.1, 0.1], 1000, 2, [false, true], Tvals(iT), 2:5);
	RL_majorana_NRG_bench([0.1, 0.1], 1000, 3, [false, true], Tvals(iT), 2:5);
	% RL_majorana_NRG_bench([0.1, 0.1], [false, true], Tvals(iT), 3);
	% RL_majorana_NRG_bench([0.1, 0.1], [false, true], Tvals(iT), 4);
end
