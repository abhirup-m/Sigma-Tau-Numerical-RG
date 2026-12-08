%% Numerical RG implementation of the 2CK model:
%% H = H_KE + J1 S_f.sigma_1 + J2 S_f.sigma_2
function model = sigmaTau(RhoV2,T,J1,J2,Lambda)
	D = 1;
	ozin = [-D; D];

	ocont = getAcont(0,0,0,0); % frequency grid on which the hybridization function is evaluated
    RhoV2in = zeros(numel(ocont),1);
    RhoV2in(abs(ocont) <= D) = RhoV2;


	[FF,ZF,SF,IF] = getLocalSpace('FermionS','Z2charge');
	[FL,ZL,SL,IL] = setItag('L00','op',FF,ZF,SF,IF.E);

	Sf = QSpace(1,3);
	Sf(1) = quadOp(FL(1),FL(2),'*')/sqrt(2);
	Sf(2) = quadOp(FL(2),FL(1),'*')/sqrt(2);
	Sf(3) = makeIrop((quadOp(FL(1),FL(1),[]) ...
		- quadOp(FL(2),FL(2),[])))/2;
	Sf = setItag('L00','op',Sf);

	[FF,ZF,SF,IF] = getLocalSpace('FermionS','Z2charge', 'NC', 2);
	[Fs,Zs,Ss,Is] = setItag('s00','op',FF,ZF,SF,IF.E);
	S0 = QSpace(2,3);
	for i = 1:2
		S0(i, 1) = quadOp(Fs(i, 1),Fs(i, 2),'*')/sqrt(2);
		S0(i, 2) = quadOp(Fs(i, 2),Fs(i, 1),'*')/sqrt(2);
		S0(i, 3) = makeIrop((quadOp(Fs(i, 1),Fs(i, 1),[]) ...
			- quadOp(Fs(i, 2),Fs(i, 2),[])))/2;
	end
	S0 = setItag('s00','op', S0);

	iOdd = find(IL.Q{1}(:,1) == 1);
	IL = getsub(IL,iOdd);
	ZL = getsub(ZL,iOdd);

	A0 = getIdentity(IL,2,Is,2,'K00*',[1 3 2]);
	H0 = (...
		(2 * J1) * (...
		contract(Sf(1),'!2*',S0(1, 1), [2 1 3 4])...
		+ contract(Sf(2),'!2*',S0(1, 2), [2 1 3 4])...
		+ contract(Sf(3),'!2*',S0(1, 3), [2 1 3 4]))...
		+ (2 * J2) * (...
		contract(Sf(1),'!2*',S0(2, 1), [2 1 3 4])...
		+ contract(Sf(2),'!2*',S0(2, 2), [2 1 3 4])...
		+ contract(Sf(3),'!2*',S0(2, 3), [2 1 3 4]))...
	);

	N = ceil(-2*log(T/10)/log(Lambda)) + 5;
	ff = doZLD(ocont,RhoV2in,Lambda,N,1);

	model = struct();
	% NRG inputs
	model.H0 = H0;
	model.H0_K00 = contract(A0,'!2*',{H0,'!13',A0}) + 1e-40*getIdentity(A0,2);
	model.FF = FF;
	model.ZF = ZF;
	model.A0 = A0;
	model.ff = ff;
	model.chainHopping = ff{1}(2:end);

	% Spectral-function inputs
	model.ZL = ZL;

	% Useful local operators
	model.Sf = Sf;
	model.S0 = S0;
	model.Fs = Fs;
	model.Zs = Zs;
	model.identity = getIdentity(A0,2);

	% Run information
	model.N = N;
	model.RhoV2in = RhoV2in;
end
