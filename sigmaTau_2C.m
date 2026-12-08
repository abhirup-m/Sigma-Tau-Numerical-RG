%% Numerical RG implementation of the sigma-tau model:
%% H = H_KE + J1 S_f.sigma_0 + J2 S_f.tau_0
function model = sigmaTau_2C(RhoV2,T,J,Lambda)
	D = 1;
	ozin = [-D; D];

	ocont = getAcont(0,0,0,0); % frequency grid on which the hybridization function is evaluated
	if numel(RhoV2) == 1
		RhoV2in = zeros(numel(ocont),1);
		RhoV2in(abs(ocont) <= D) = RhoV2;
	else
		RhoV2in = RhoV2;
	end

	[FF,ZF,SF,IF] = getLocalSpace('FermionS','Z2charge');
	[FL,ZL,SL,IL] = setItag('L00','op',FF,ZF,SF,IF.E);

	[FF,ZF,SF,IF] = getLocalSpace('FermionS','Z2charge', 'NC', 2);
	[Fs,Zs,Ss,Is] = setItag('s00','op',FF,ZF,SF,IF.E);

	%% Physical-spin operators: [S+/sqrt(2), S-/sqrt(2), Sz]
	Sf = QSpace(1,3);
	Sf(1) = quadOp(FL(1),FL(2),'*')/sqrt(2);
	Sf(2) = quadOp(FL(2),FL(1),'*')/sqrt(2);
	Sf(3) = makeIrop((quadOp(FL(1),FL(1),[]) ...
		- quadOp(FL(2),FL(2),[])))/2;
	Sf = setItag('L00','op',Sf);

	S0 = QSpace(2,3);
	for i = 1:2
		S0(i, 1) = quadOp(Fs(i, 1),Fs(i, 2),'*')/sqrt(2);
		S0(i, 2) = quadOp(Fs(i, 2),Fs(i, 1),'*')/sqrt(2);
		S0(i, 3) = makeIrop((quadOp(Fs(i, 1),Fs(i, 1),[]) ...
			- quadOp(Fs(i, 2),Fs(i, 2),[])))/2;
	end
	S0 = setItag('s00','op',S0);

	iOdd = find(IL.Q{1}(:,1) == 1);
	IL = getsub(IL,iOdd);
	ZL = getsub(ZL,iOdd);

	A0 = getIdentity(IL,2,Is,2,'K00*',[1 3 2]);
	% factor of 2 ensures Hamiltonian is Sf.sigma0 and not Sf.s0
	H0 = 2 * J(1) * (...
		contract(Sf(1),'!2*',S0(1, 1), [2 1 3 4])...
		+ contract(Sf(2),'!2*',S0(1, 2), [2 1 3 4])...
		+ contract(Sf(3),'!2*',S0(1, 3), [2 1 3 4])) ...
		+ 2 * J(2) * (...
		contract(Sf(1),'!2*',S0(2, 1), [2 1 3 4])...
		+ contract(Sf(2),'!2*',S0(2, 2), [2 1 3 4])...
		+ contract(Sf(3),'!2*',S0(2, 3), [2 1 3 4]));

	N = ceil(-2*log(T/10)/log(Lambda)) + 5;
	ff = doZLD(ocont,RhoV2in,Lambda,N,1);

	model = struct();
	% NRG inputs
	model.H0 = H0;
	model.H0_K00 = contract(A0,'!2*',{H0,'!13',A0}) + 1e-40*getIdentity(A0,2);
	model.HU = model.H0_K00;
	model.Hmu = 0 * model.H0_K00;
	model.A0 = A0;
	model.A0Bath = getIdentity(setItag('L00',getvac(Is)),2, Is,2, 'K00*',[1 3 2]);
	model.H0Bath = 0*getIdentity(model.A0Bath,2);
	model.FF = FF;
	model.ZF = ZF;
	model.ff = ff;
	model.chainHopping = ff{1}(2:end);

	% Spectral-function inputs
	model.ZL = ZL;

	% Useful local operators
	model.Sf = Sf;
	model.S0 = S0;
	model.Sf_K00 = QSpace(size(Sf));
	model.S0_K00 = QSpace(size(S0));
	for alpha = 1:3
		model.Sf_K00(alpha) = contract(A0,'!2*',{Sf(alpha),'!1',A0});
		model.S0_K00(alpha) = contract(A0,'!2*',{S0(alpha),'!1',A0});
	end
	model.Fs = Fs;
	model.Fs_up = Fs(:, 1);
	model.Fs_up_dag = Fs(:, 1)';
	model.Fs_dn = Fs(:, 2);
	model.Fs_dn_dag = Fs(:, 2)';
	for i = 1:2
		model.Fs_up_dag(i).info.itags{end} = model.Fs_up(i).info.itags{end};
		model.Fs_dn_dag(i).info.itags{end} = model.Fs_dn(i).info.itags{end};
	end
	model.Zs = Zs;
	model.identity = getIdentity(A0,2);

	% defining Majorana operators
	model.Psi = QSpace(2,4);
	for i = 1:2
		model.Psi(i, 1) =  1i*(model.Fs_dn(i)-model.Fs_dn_dag(i))/sqrt(2);% scalar Psi_0
		model.Psi(i, 2) =  (model.Fs_up(i)+model.Fs_up_dag(i))/sqrt(2);% vector Psi_1
		model.Psi(i, 3) =  1i*(model.Fs_up(i)-model.Fs_up_dag(i))/sqrt(2);% vector Psi_2
		model.Psi(i, 4) =  -(model.Fs_dn(i)+model.Fs_dn_dag(i))/sqrt(2);% vector Psi_3
	end
	model.Psi = setItag('s00','op',model.Psi);

	% Constructing Majorana form of Hamiltonian
	% Sf xyz
	model.SfCart = QSpace(1,3);
	model.SfCart(1) =  (Sf(1) + Sf(2)) / sqrt(2);       % S_f^x
	model.SfCart(2) = -1i * (Sf(1) - Sf(2)) / sqrt(2);  % S_f^y
	model.SfCart(3) =  Sf(3);                            % S_f^z
	model.SfCart = setItag('L00','op',model.SfCart);

	PsiProd = @(i, a, b) quadOp(model.Psi(i, a), model.Psi(i, b),'*');
	S0_maj = QSpace(2,3);
	for i = 1:2
		% S_0^x = (-i/2) * (psi_x psi_0 + psi_y psi_z)
		S0_maj(i, 1) = -1i * J(i) * (PsiProd(i, 2, 1) + PsiProd(i, 3, 4)) / 2;
		% S_0^y = (-i/2) * (-psi_x psi_0 + psi_y psi_z)
		S0_maj(i, 2) = -1i * J(i) * (PsiProd(i, 4, 2) + PsiProd(i, 3, 1)) / 2;
		% S_0^z = (-i/2) * (psi_x psi_y + psi_z psi_0)
		S0_maj(i, 3) = -1i * J(i) * (PsiProd(i, 2, 3) + PsiProd(i, 4, 1)) / 2;
	end
	S0_maj = setItag('s00','op',S0_maj);

	% Impurity-site interaction, before projection into the fused space.
	model.H0_maj = 0 * contract(model.SfCart(1),'!2*',S0_maj(1),[2 1 3 4]);
	for i = 1:2
		for j = 1:3
			model.H0_maj = model.H0_maj + 2 * contract(model.SfCart(j),'!2*',S0_maj(i, j),[2 1 3 4]);
		end
	end
	model.H0_maj_K00 = contract(A0,'!2*',...
		{model.H0_maj,'!13',A0}) ...
		+ 1e-40*getIdentity(A0,2);
	model.HU_maj = model.H0_maj_K00;

	% Run information
	model.N = N;
	model.RhoV2in = RhoV2in;

	display(norm(model.H0_maj - model.H0));
end
