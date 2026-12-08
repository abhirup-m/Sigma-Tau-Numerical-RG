clear

num_threads_SL(3); % to use multiple cores
Lambda = 3;
T = 1e-10;
Nkeep = 500;
data_prefix = 'C2CK';
RhoV2 = 1.;

J1 = 0.1;
for J2_by_J1 = [0.0 1.0] % [1.0, 0.9999]
	J2 = J2_by_J1 * J1;
	model = sigmaTau(RhoV2, T, J1, J2, Lambda);
	nrgdata = sprintf(...
		'./_data/C2CK/RhoV2=%g-T=%g-Nkeep=%d-Lambda=%g', ...
		RhoV2,T,Nkeep,Lambda);

	Hmu = 0 * model.H0_K00;
	HU = model.H0_K00;

	Gdep = [1, 2; 3, 4];
	Fdep = [1, 2; 3, 4];
	[ocont,SE,nrgdataz,ImSEle] = impSE(Hmu,HU,model.A0,model.Fs,model.Zs,model.RhoV2in,T,Lambda,1,Nkeep,nrgdata,'Gdep',Gdep,'Fdep',Fdep);

	semilogx(ocont, -imag(SE(:, 1, 1)), '-o', 'DisplayName', 'Sigma_11');
	hold on
	loglog(ocont, -imag(SE(:, 1, 2)), '-.', 'DisplayName', 'Sigma_12');
	loglog(ocont, -imag(SE(:, 2, 1)), '-x', 'DisplayName', 'Sigma_21');
	loglog(ocont, -imag(SE(:, 2, 2)), '-*', 'DisplayName', 'Sigma_22');
	hold off
	legend()
	hflow = gcf;
	ax = gca;
	xlim(ax, [-1e-3, 1e-3])
	ax.Title.Interpreter = 'latex';
	ax.Title.FontSize = 16;
	exportgraphics( ...
		hflow, ...
		sprintf( ...
			'compact-2CK-Sigma_0-J1=%g-J2=%g-Lambda=%g-Nkeep=%d-T=%g.pdf', ...
			J1,J2,Lambda,Nkeep,T), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close(hflow);
end

	% [ocont, ChiCont] = getAcont(odisc, Adisc{3}, log(Lambda), T/5);
	% loglog(ocont,ChiCont);
	% hflow = gcf;
	% ax = gca;
	% ax.Title.Interpreter = 'latex';
	% ax.Title.FontSize = 16;
	% exportgraphics( ...
	% 	hflow, ...
	% 	sprintf( ...
	% 		'compact-2CK-Chi-J1=%g-J2=%g-Lambda=%g-Nkeep=%d-T=%g.pdf', ...
	% 		J1,J2,Lambda,Nkeep,T), ...
	% 	'ContentType','vector', ...
	% 	'BackgroundColor','white');
	% close(hflow);

