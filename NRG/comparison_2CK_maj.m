% Example: NRG calculation of spin-1/2 1-channel Kondo

clear

num_threads_SL(10); % to use multiple cores

% Hamiltonian parameter
NC = 1;
J = 0.2;
T = 1e-10;

% NRG parameter
Lambda = 3;
nz = 1;
Nkeep = 500;

TwoCK = sigmaTau_2C(1.0, T, [J, J], Lambda);
[ocont,~,nrgdataz,~] = impSE(TwoCK.Hmu, TwoCK.HU_maj, TwoCK.A0, TwoCK.Psi,...
   TwoCK.Zs, TwoCK.RhoV2in, T, Lambda, nz, Nkeep, './_data/comparison-2CKM/',...
   'Majorana', 'Z_L00', TwoCK.ZL ...
   );

op = [TwoCK.Psi(1, 1);TwoCK.Psi(1, 2);TwoCK.Psi(2, 1);TwoCK.Psi(2, 2)];
[odisc,Adisc,sigmak,Aw0] = getAdisc(nrgdataz{1},op,op,TwoCK.ZF,'Z_L00',TwoCK.ZL,'w0',true);
Acont_maj = zeros(2, 4, numel(ocont));
for i = 1:2
	for j = 1:2
		[ocont, Acont_maj(i, j, :)] = getAcont(odisc, mean(cell2mat(reshape(Adisc(i * j, :),[1 1 nz])),3), sigmak, T/5, 'alphaz', 1/nz);
	end
end

[ocont,~,nrgdataz,~] = impSE(TwoCK.Hmu, TwoCK.HU, TwoCK.A0, TwoCK.Fs, TwoCK.Zs, TwoCK.RhoV2in, T, Lambda, nz, Nkeep, './_data/comparison-2CK/', 'Z_L00', TwoCK.ZL);
op = [TwoCK.Fs(1, 1); TwoCK.Fs(1, 2); TwoCK.Fs(2, 1); TwoCK.Fs(2, 2)];
[odisc,Adisc,sigmak,Aw0] = getAdisc(nrgdataz{1},op,op,TwoCK.ZF,'Z_L00',TwoCK.ZL,'w0',true);
Acont = zeros(2, 2, numel(ocont));
for i = 1:2
	for j = 1:2
		[ocont, Acont(i, j, :)] = getAcont(odisc, mean(cell2mat(reshape(Adisc(i * j, :),[1 1 nz])),3), sigmak, T/5, 'alphaz', 1/nz);
	end
end

error1 = squeeze(abs(Acont(1, 1, :) - 0.5 * (Acont_maj(1, 1, :) + Acont_maj(1, 2, :))) ./ Acont(1, 1, :));
% error1(Acont(1, 1, :) < max(Acont(1, 1, :)) * 1e-10) = NaN;
error2 = squeeze(abs(Acont(2, 1, :) - 0.5 * (Acont_maj(2, 1, :) + Acont_maj(2, 2, :))) ./ Acont(1, 1, :));
% error2(Acont_s < max(Acont_s) * 1e-10) = NaN;

plot(ocont, real(error1), 'DisplayName', '$(A_c - A_m) / A_c$');
hold on;
plot(ocont, squeeze(Acont(1, 1, :)), 'DisplayName', '$A_c$');
plot(ocont, squeeze(Acont(2, 1, :)), '--', 'DisplayName', '$A_s$');
plot(ocont, real(error2), '--', 'DisplayName', '$(A_s - A_v) / A_s$');
set(gca, 'YScale', 'log')
xlim([-2, 2]);
legend('Interpreter', 'latex');
title(sprintf('$ \\Lambda=%g, N_\\mathrm{keep}=%d, J=%g, T=%0.2e $', Lambda, Nkeep, J, T), 'Interpreter', 'latex')
exportgraphics( ...
	gcf, ...
	sprintf('comparison_2CK-%g-%d-%g-%0.2e.pdf',Lambda, Nkeep, J, T), ...
	'ContentType','vector', ...
	'BackgroundColor','white');
close all;
