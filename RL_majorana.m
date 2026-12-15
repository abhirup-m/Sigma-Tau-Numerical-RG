%% QSpace definition of a generalised spinless resonant level model 
%% that allows for inequivalent majorana modes of a single bath:
%% H = sum_k [Ek n_k + A_k (f^dag - f) a_k + i B_k (f^dag + f) b_k];
%% f is the impurity and a_k,b_k are Majorana fermions derived from
%% c_k = (a_k + i b_k) / sqrt 2. Setting A_k = B_k reduces it to the usual 
%% resonant level model. Created primarly for benchmarking, as 
%% the model is analytically solvable.

function model = RL_majorana(V)
	model = struct();

	[FF,ZF,IF] = getLocalSpace('Fermion','Z2charge');
	[model.FL,model.ZL,IL] = setItag('L00','op',FF,ZF,IF.E);
	[model.Fs,model.Zs,Is] = setItag('s00','op',FF,ZF,IF.E);

	model.A0 = getIdentity(IL,2,Is,2,'K00*',[1 3 2]);

	oj = getIdentity(model.FL, 3, '-0');
	model.FL_dag = permute(contract(model.FL, '!1', oj), '213*');
	model.FL_dag.info.itags{3} = 'op*';
	oj = getIdentity(model.Fs, 3, '-0');
	model.Fs_dag = permute(contract(model.Fs, '!1', oj), '213*');
	model.Fs_dag.info.itags{3} = 'op*';

	% defining Majorana operators
	% c_k = (a_k + i b_k) / sqrt 2
	model.maj = QSpace(1,2);
	model.maj(1) = (model.Fs + model.Fs_dag) / sqrt(2);
	model.maj(2) = -1i * (model.Fs - model.Fs_dag) / sqrt(2);
	model.maj = setItag('s00','op',model.maj(:));

	f = contract(model.A0, '!2*', {model.FL, '!1', {model.Zs, '!1', model.A0}}, [1 3 2]);
	a = contract(model.A0, '!2*', {model.maj(1), '!1', model.A0}, [1 3 2]);
	b = contract(model.A0, '!2*', {model.maj(2), '!1', model.A0}, [1 3 2]);
	T0 = V(1) * quadOp(f, a, []) + 1i * V(2) * quadOp(f, b, []);
	model.Hmu = T0 + T0';
	model.HU  = 0 * model.Hmu;
	model.H0  = model.Hmu + model.HU;
	% model.Gdep = [1, 2, 2, 2];
	% model.Fdep = [1, 2, 3, 4];
end
