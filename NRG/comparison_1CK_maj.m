% Example: NRG calculation of spin-1/2 1-channel Kondo

clear

num_threads_SL(10); % to use multiple cores

% Hamiltonian parameter
NC = 1;
J = 0.2;
T = 1e-1;

% NRG parameter
Lambda = 4;
nz = 1;
Nkeep = 2000;

J1 = J;
J2 = 0;
C2CK = sigmaTau_1C(1.0, T, J1, J2, Lambda);
[ocont,~,nrgdataz,~] = impSE(C2CK.Hmu, C2CK.HU_maj, C2CK.A0, C2CK.Psi,...
   C2CK.Zs, C2CK.RhoV2in, T, Lambda, nz, Nkeep, './_data/comparison-C2CK/', 'Majorana' ...
   );

op = C2CK.Psi(1:2);
[odisc,Adisc,sigmak,Aw0] = getAdisc(nrgdataz{1},op,op,C2CK.ZF,'Z_L00',C2CK.ZL,'w0',true);
[ocont, Acont_s] = getAcont(odisc, mean(cell2mat(reshape(Adisc(1, :),[1 1 nz])),3), sigmak, T/5, 'alphaz', 1/nz);
[ocont, Acont_v] = getAcont(odisc, mean(cell2mat(reshape(Adisc(2, :),[1 1 nz])),3), sigmak, T/5, 'alphaz', 1/nz);
Acont_0_Maj = 0.5 * (Acont_s + Acont_v);

% Adiscs = cell(numel(Op),nz);
% Aconts = cell(1,size(Adiscs,1));
% Aw0 = zeros(size(Adiscs)); % static susceptibilities

[ocont,~,nrgdataz,~] = impSE(C2CK.Hmu, C2CK.HU, C2CK.A0, C2CK.Fs, C2CK.Zs, C2CK.RhoV2in, T, Lambda, nz, Nkeep, './_data/comparison-1CK/');
op = C2CK.Fs;
[odisc,Adisc,sigmak,Aw0] = getAdisc(nrgdataz{1},op,op,C2CK.ZF,'Z_L00',C2CK.ZL,'w0',true);
[ocont, Acont_0_c] = getAcont(odisc, mean(cell2mat(reshape(Adisc(1, :),[1 1 nz])),3), sigmak, T/5, 'alphaz', 1/nz);

error1 = abs(Acont_0_c - Acont_0_Maj) ./ Acont_0_c;
error1(Acont_0_c < max(Acont_0_c) * 1e-10) = NaN;
error2 = abs(Acont_s - Acont_v) ./ Acont_s;
error2(Acont_s < max(Acont_s) * 1e-10) = NaN;

plot(ocont, real(error1), 'DisplayName', '$(A_c - A_m) / A_c$');
hold on;
plot(ocont, real(Acont_0_c), 'DisplayName', '$A_c$');
plot(ocont, real(Acont_s), '--', 'DisplayName', '$A_s$');
plot(ocont, real(error2), '--', 'DisplayName', '$(A_s - A_v) / A_s$');
set(gca, 'YScale', 'log')
xlim([-2, 2]);
legend('Interpreter', 'latex');
title(sprintf('$ \\Lambda=%g, N_\\mathrm{keep}=%d, J=%g, T=%0.2e $', Lambda, Nkeep, J, T), 'Interpreter', 'latex')
exportgraphics( ...
	gcf, ...
	sprintf('comparison_1CK-%g-%d-%g-%0.2e.pdf',Lambda, Nkeep, J, T), ...
	'ContentType','vector', ...
	'BackgroundColor','white');
close all;
