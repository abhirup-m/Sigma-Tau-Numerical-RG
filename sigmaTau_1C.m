%% Numerical RG implementation of the sigma-tau model:
%% H = H_KE + J1 S_f.sigma_0 + J2 S_f.tau_0
function model = sigmaTau_1C(RhoV2,T,J1,J2,Lambda)
	D = 1;
	ozin = [-D; D];

	ocont = getAcont(0,0,0,0); % frequency grid on which the hybridization function is evaluated
	if numel(RhoV2) == 1
		RhoV2in = zeros(numel(ocont),1);
		RhoV2in(abs(ocont) <= D) = RhoV2;
	else
		RhoV2in = RhoV2;
	end

	% % % % U(1) charge * SU(2) spin
	% Define operators
	% [FF,ZF,SF,IF] = getLocalSpace('FermionS','Z2charge');
	[FF,ZF,SF,IF] = getLocalSpace('FermionS','Z2charge');
	% request a spinful-fermion(FermionS) local Hilbert space with abelian U(1) and non-Abelian SU(2) formed from NC channels
	% FF: annihilator (spinor), ZF: fermionic parity (for anticommutation),
	% SF: spin operator, f^dagger_alpha sigma_alpha,beta f_beta., IF: identity and other metadata


	[Fs,Zs,Ss,Is] = setItag('s00','op',FF,ZF,SF,IF.E);
	% operators Fs, Zs etc are now set to act on the `s00` bath zeroth site space.
	[FL,ZL,SL,IL] = setItag('L00','op',FF,ZF,SF,IF.E);
	% these operators instead are now set to act on the `L00` or impurity space. Only the spin SF 
	% is retagged into SL, because the full spinor is not needed for the Kondo model.

	%% Physical-spin operators: [S+/sqrt(2), S-/sqrt(2), Sz]

	Sf = QSpace(1,3);
	Sf(1) = quadOp(FL(1),FL(2),'*')/sqrt(2);
	Sf(2) = quadOp(FL(2),FL(1),'*')/sqrt(2);
	Sf(3) = makeIrop((quadOp(FL(1),FL(1),[]) ...
		- quadOp(FL(2),FL(2),[])))/2;
	Sf = setItag('L00','op',Sf);

	S0 = QSpace(1,3);
	S0(1) = quadOp(Fs(1),Fs(2),'*')/sqrt(2);
	S0(2) = quadOp(Fs(2),Fs(1),'*')/sqrt(2);
	S0(3) = makeIrop((quadOp(Fs(1),Fs(1),[]) ...
		- quadOp(Fs(2),Fs(2),[])))/2;
	S0 = setItag('s00','op',S0);

	%% Charge-isospin operators: [C+/sqrt(2), C-/sqrt(2), Cz]

	C0 = QSpace(1,3);

	% C+ = c_up^dagger c_down^dagger
	C0(1) = quadOp(Fs(1),Fs(2)','*')/sqrt(2);

	% C- = c_down c_up
	C0(2) = quadOp(Fs(2)',Fs(1),'*')/sqrt(2);

	% Cz = (n_up + n_down - 1)/2
	C0(3) = makeIrop((quadOp(Fs(1),Fs(1),[]) ...
		+ quadOp(Fs(2),Fs(2),[])...
		- Is))/2;

	C0 = setItag('s00','op',C0);

	iOdd = find(IL.Q{1}(:,1) == 1);
	IL = getsub(IL,iOdd);
	ZL = getsub(ZL,iOdd);

	A0 = getIdentity(IL,2,Is,2,'K00*',[1 3 2]);
	% factor of 2 ensures Hamiltonian is Sf.sigma0 and not Sf.s0
	HSS = (2*J1) * (...
		contract(Sf(1),'!2*',S0(1), [2 1 3 4])...
		+ contract(Sf(2),'!2*',S0(2), [2 1 3 4])...
		+ contract(Sf(3),'!2*',S0(3), [2 1 3 4])...
	);

	N = ceil(-2*log(T/10)/log(Lambda)) + 5;
	% ff = doZLD(ocont,RhoV2in,Lambda,N,1);

	% same significance of 2J
	HSC = (2*J2) * (...
		contract(Sf(1),'!2*',C0(1),[2 1 3 4])...
		+ contract(Sf(2),'!2*',C0(2),[2 1 3 4])...
		+ contract(Sf(3),'!2*',C0(3),[2 1 3 4])...
	);

	H0 = HSS + HSC;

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
	% model.ff = ff;
	% model.chainHopping = ff{1}(2:end);

	% Spectral-function inputs
	model.ZL = ZL;

	% Useful local operators
	model.Sf = Sf;
	model.S0 = S0;
	model.C0 = C0;
	model.Sf_K00 = QSpace(size(Sf));
	model.S0_K00 = QSpace(size(S0));
	model.C0_K00 = QSpace(size(C0));
	for alpha = 1:3
		model.Sf_K00(alpha) = contract(A0,'!2*',{Sf(alpha),'!1',A0});
		model.S0_K00(alpha) = contract(A0,'!2*',{S0(alpha),'!1',A0});
		model.C0_K00(alpha) = contract(A0,'!2*',{C0(alpha),'!1',A0});
	end
	model.Fs = Fs;
	model.Fs_up = Fs(1);
	model.Fs_up_dag = Fs(1)';
	model.Fs_up_dag.info.itags{end} = model.Fs_up.info.itags{end};
	model.Fs_dn = Fs(2);
	model.Fs_dn_dag = Fs(2)';
	model.Fs_dn_dag.info.itags{end} = model.Fs_dn.info.itags{end};
	model.Nambu = QSpace(4, 1);
	model.Nambu(1) = model.Fs_up;
	model.Nambu(2) = model.Fs_dn;
	model.Nambu(3) = model.Fs_dn_dag;
	model.Nambu(4) = model.Fs_up_dag;
	model.Zs = Zs;
	model.identity = getIdentity(A0,2);

	% defining Majorana operators
	% Paper's Eq. (8): order is [Psi_0, Psi_1, Psi_2, Psi_3].
	model.Psi = QSpace(1,4);
	model.Psi(1) =  1i * (model.Fs_dn - model.Fs_dn_dag) / sqrt(2);  % scalar Psi_0
	model.Psi(2) =       (model.Fs_up + model.Fs_up_dag) / sqrt(2);  % vector Psi_1
	model.Psi(3) =  1i * (model.Fs_up - model.Fs_up_dag) / sqrt(2);  % vector Psi_2
	model.Psi(4) =      -(model.Fs_dn + model.Fs_dn_dag) / sqrt(2);  % vector Psi_3
	model.Psi = setItag('s00','op',model.Psi);

	% Sf xyz
	model.SfCart = QSpace(1,3);
	model.SfCart(1) =  (Sf(1) + Sf(2)) / sqrt(2);       % S_f^x
	model.SfCart(2) = -1i * (Sf(1) - Sf(2)) / sqrt(2);  % S_f^y
	model.SfCart(3) =  Sf(3);                            % S_f^z
	model.SfCart = setItag('L00','op',model.SfCart);

	% Majorana Hamiltonian
	Jbar = (J1 + J2) / 2;
	Abar = (J1 - J2) / 2;

	PsiProd = @(a,b) quadOp(model.Psi(a), model.Psi(b),'*');

	% B(k) is the kth Cartesian component of
	% i [ Jbar (Psi x Psi) + 2 Abar Psi_0 Psi ].
	B = QSpace(1,3);
	B(1) = 1i * ( ...
		  - Jbar * (PsiProd(3,4) - PsiProd(4,3)) ...
		+ 2*Abar * PsiProd(1,2) );

	B(2) = 1i * ( ...
		  - Jbar * (PsiProd(4,2) - PsiProd(2,4)) ...
		+ 2*Abar * PsiProd(1,3) );

	B(3) = 1i * ( ...
		  - Jbar * (PsiProd(2,3) - PsiProd(3,2)) ...
		+ 2*Abar * PsiProd(1,4) );

	B = setItag('s00','op',B);

	% Impurity-site interaction, before projection into the fused space.
	model.H0_maj = ...
		  contract(model.SfCart(1),'!2*',B(1),[2 1 3 4]) ...
		+ contract(model.SfCart(2),'!2*',B(2),[2 1 3 4]) ...
		+ contract(model.SfCart(3),'!2*',B(3),[2 1 3 4]);
	model.H0_maj_K00 = contract(A0,'!2*',...
		{model.H0_maj,'!13',A0}) ...
		+ 1e-40*getIdentity(A0,2);
	model.HU_maj = model.H0_maj_K00;
	model.Gdep = [ ...
		1  0  0  0;
		0  2  4  0;
		0  5  3  0;
		0  0  0  1;
		];
	model.Fdep = reshape(1:16,4,4);

	% Run information
	model.N = N;
	model.RhoV2in = RhoV2in;
	model.RhoV2in_Fs = repmat(RhoV2in(:),1,2);

	N_nambu = numel(model.Nambu);
	model.RhoV2in_Nambu = zeros(numel(RhoV2in), N_nambu, N_nambu);
	for a = 1:N_nambu
		model.RhoV2in_Nambu(:,a,a) = RhoV2in(:);  % up electron
	end

	N_Psi = numel(model.Psi);
	model.RhoV2in_Psi = zeros(numel(RhoV2in), N_Psi, N_Psi);
	for a = 1:N_Psi
		model.RhoV2in_Psi(:,a,a) = RhoV2in(:);  % up electron
	end

end
