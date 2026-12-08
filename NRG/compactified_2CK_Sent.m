clear

num_threads_SL(6); % to use multiple cores
Lambda = 3;
T = 1e-10;
Nkeep = 400;
data_prefix = 'C2CK';
RhoV2 = 1.;

modelDecoup = sigmaTau(RhoV2, T, 0., 0., Lambda);
nrgdataBath = sprintf( ...
	'./_data/C2CKbath/RhoV2=%g-T=%g-Nkeep=%d-Lambda=%g', ...
	RhoV2, T,Nkeep,Lambda);
NRG_SL(nrgdataBath, modelDecoup.H0_K00, modelDecoup.A0, Lambda, ...
	   modelDecoup.ff{1}(2:end), modelDecoup.FF, modelDecoup.ZF, 'Nkeep', Nkeep);

[Temps,~,~,SentDecoupled] = getTDconv( ...
	nrgdataBath,'useT');

J1 = 0.1
for J2_by_J1 = [1.0, 0.99]
	J2 = J2_by_J1 * J1;
	model = sigmaTau(RhoV2, T, J1, J2, Lambda);
	nrgdata = sprintf(...
		'./_data/C2CK/RhoV2=%g-T=%g-Nkeep=%d-Lambda=%g', ...
		RhoV2, T,Nkeep,Lambda);
	NRG_SL(nrgdata, model.H0_K00, model.A0, Lambda, model.ff{1}(2:end), model.FF, model.ZF, 'Nkeep', Nkeep);

	[Temps,~,~,Sent] = getTDconv(nrgdata,'useT');

	SentImp = Sent - SentDecoupled + log(2);
	semilogx(Temps,SentImp);
	hflow = gcf;
	ax = gca;
	ax.Title.Interpreter = 'latex';
	ax.Title.FontSize = 16;
	exportgraphics( ...
		hflow, ...
		sprintf( ...
			'compact-2CK-Sent-J1=%g-J2=%g-Lambda=%g-Nkeep=%d-T=%g.pdf', ...
			J1,J2,Lambda,Nkeep,T), ...
		'ContentType','vector', ...
		'BackgroundColor','white');
	close(hflow);
end
