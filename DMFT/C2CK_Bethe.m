function [parameters, results] = C2CK_Bethe(parameters)
	%% DMFT for the compactified two-channel Kondo model on the Bethe Lattice to study an extended Kondo lattice variant
	%% H = H_KE + J1 S_f.sigma_0 + J2 S_f.tau_0
	%% The impurity complex is nominally formed by Sf(L00) and c_0(s00), with the retarded self-energy
	%% associated with <<c_0, c^dagger_0>> being used for the self-consistency loop.
	num_threads_SL(10); % set this in the beginning; otherwise an error message occurs due to missing multithreading environment

	parameters.J2_vals = parameters.J2_by_J1 .* parameters.J1_vals;

	template = struct();
	results = repmat( ...
		template,1,numel(parameters.J1_vals));

	ocont = getAcont(0,0,0,0); % logarithmic frequency grid
	rho0 = Bethe(ocont, 0);
	Rhoin0 = reshape(repmat(rho0, 4, 4), numel(ocont), 4, 4);
	Rhoin = Rhoin0;

	for i = 1:numel(parameters.J1_vals)
		J1 = parameters.J1_vals(i);
		J2 = parameters.J2_vals(i);


		paramID = strjoin(getParts(parameters), '_');
		nrgdata = sprintf(...
			'./_data/C2CK-Bethe/%s', ...
			paramID...
			);
		finalNrgPath = sprintf(...
			'./_data/C2CK-Bethe-final/%s', ...
			paramID...
		);

		model = sigmaTau_1C(1.0, parameters.T, J1, J2, parameters.Lambda);
		if i > 1
			Rhoin = reshape( ...
				Rhoin(:,:,end),numel(ocont),4,4);
		end
		RhoV2_arr = zeros(numel(ocont), 4, 4, 0);
		iscvg = false;
		results_filename = sprintf('results-%s.mat', paramID);
		paramID_alt = "";
		if ~isfile(results_filename) && isfield(parameters, 'loadT')
			parameters_alt = parameters;
			parameters_alt.T = parameters.loadT
			paramID_alt = strjoin(getParts(parameters_alt), '_');
			results_filename = sprintf('results-%s.mat', paramID_alt);
		end
		try
			res_i = load(results_filename,'results_i').results_i;
			for fn = fieldnames(res_i)'
				if paramID_alt ~= "" && fn{1} ~= "RhoV2"
					continue
				end
				if numel(res_i.(fn{1})) > 0
					results(i).(fn{1}) = res_i.(fn{1});
				end
			end
			display("Loaded from " + results_filename);
			Rhoin = reshape(results(i).RhoV2, numel(ocont),4,4);
			if isfield(results(i), 'iscvg') && results(i).iscvg
				iscvg = true;
			end
		catch ME
			warning( ...
				'C2CK:CorruptCheckpoint', ...
				['Checkpoint appears to be corrupt:\n%s\n' ...
				 'Starting this parameter point afresh.'], ...
				results_filename);
		end
		results(i).paramID = paramID;
		results(i).iscvg = iscvg;
		results(i).parameters = parameters;
		for it = 1:parameters.Ndmft
		   if iscvg
			  fprintf('DMFT loop converged after %d iterations\n',it);
			  break;
		  end
		  if it == parameters.Ndmft
			  warning('DMFT loop did not converge after %d iterations', parameters.Ndmft);
			  break;
		   end
		   [ocont,SE,~,~] = impSE(model.Hmu,...
			   model.HU_maj, model.A0, model.Psi,...
			   model.Zs, Rhoin(:,:,end), parameters.T,...
			   parameters.Lambda, parameters.nz,...
			   parameters.Nkeep, nrgdata, 'Z_L00', model.ZL, ...
			   'Majorana', 'doZLD',{'minTE', 0}, ...
			   'Gdep', model.Gdep, 'Fdep', model.Fdep, ...
			   );
			RhoV2 = Bethe(ocont, 0., 'SE', SE);
			results(i).RhoV2 = Rhoin(:,:,end);
			results(i).iteration = it;
			results_i = results(i);
			save(results_filename, 'results_i');

			RhoV2_arr = cat(4, RhoV2_arr, reshape(RhoV2, numel(ocont), 4, 4));

			[iscvg,Rhoin_new] = updateHyb(...
				Rhoin, RhoV2_arr, 3, 'cvgth', 1e-3, 'ocont', ocont,...
				'Broyden', parameters.Broyden, 'amix', parameters.amix, ...
				'diffFilename', sprintf('err-%s.txt', paramID));

			Rhoin = cat(3, Rhoin, Rhoin_new);
		end
		if iscvg 
			notExist = @(struc, fld) ~isfield(struc, fld) || numel(struc.(fld)) == 0;
			results(i).iscvg = true;
			results(i).title = sprintf("$J_1 = %.3g,~J_2 = %.3g,~T = %.1e,~N_K = %d,~\\Lambda= %.1g$", J1, J2, parameters.T, parameters.Nkeep, parameters.Lambda);
			results(i).dispname = sprintf("$ J_1 = %.3g, ~J_2 = %.3g $", J1, J2);
			results(i).RhoV2 = Rhoin(:,:,end);
			results_i = results(i);
			save(sprintf('results-%s.mat', paramID), 'results_i');
			if parameters.recalc || notExist(results(i), 'ocont') || notExist(results(i), 'G')
				Nchain = max(ceil(-2*log(parameters.T/100)/log(parameters.Lambda)) + 4,5);
				Nfit = round(-2*log(1e-8)/log(parameters.Lambda));
				[results(i).ff,results(i).gg,dff,dgg] = doZLD(ocont,...
					results(i).RhoV2,...
					parameters.Lambda,...
					Nchain,parameters.nz, ...
					'Nfit',Nfit...
					);

				[results(i).ocont,results(i).SE,results(i).nrgdataz,ImSEle] = impSE( ...
				   model.Hmu, model.HU_maj, model.A0, model.Psi,...
				   model.Zs, results(i).RhoV2,...
				   parameters.T, parameters.Lambda,...
				   parameters.nz, parameters.Nkeep, ...
				   finalNrgPath, 'Z_L00', model.ZL,...
				   'Majorana', 'doZLD', {'minTE', 0}, ...
				   'Gdep', model.Gdep, 'Fdep', model.Fdep, ...
				   );
				[~,~,A,G] = Bethe(results(i).ocont,0,'SE',results(i).SE);
				[~,iw0] = min(abs(results(i).ocont));
				results(i).G = G(:, 1:2);
				results(i).SE = results(i).SE(:, 1:2);
				results(i).A0 = (-1/pi) * imag(results(i).G(iw0, :));
				results(i).SE0 = -imag(results(i).SE(iw0, :));
				results_i = results(i);
				save(sprintf('results-%s.mat', paramID), 'results_i');
			end
			if parameters.recalc || notExist(results(i), 'G_ccdag') || notExist(results(i), 'G_ccdag') || true
				results(i).G_down = 0.5 * (results(i).G(:, 1) + results(i).G(:, 4));
				results(i).G_down_down = 0.5 * (results(i).G(:, 4) - results(i).G(:, 1));
				results(i).G_up = 0.5 * (results(i).G(:, 2) + results(i).G(:, 3));
				results(i).G_up_up = 0.5 * (results(i).G(:, 3) - results(i).G(:, 2));
				results_i = results(i);
				save(sprintf('results-%s.mat', paramID), 'results_i');
			end
			Sf_s0 = ...
				contract(model.Sf(1),'!2*',model.S0(1),[2 1 3 4]) + ...
				contract(model.Sf(2),'!2*',model.S0(2),[2 1 3 4]) + ...
				contract(model.Sf(3),'!2*',model.S0(3),[2 1 3 4]);

			Sf_tau0 = ...
				contract(model.Sf(1),'!2*',model.C0(1),[2 1 3 4]) + ...
				contract(model.Sf(2),'!2*',model.C0(2),[2 1 3 4]) + ...
				contract(model.Sf(3),'!2*',model.C0(3),[2 1 3 4]);
			if parameters.recalc || notExist(results(i), 'M_down_minus')
				fermionic = [...
					(contract(model.Fs(1),'!1',model.H0,[3 4 1 5 2]) - contract(model.H0,'!13',model.Fs(1)));...
					(contract(model.Fs(2),'!1',model.H0,[3 4 1 5 2]) - contract(model.H0,'!13',model.Fs(2)));...
					(model.Fs_dn + model.Fs_dn_dag) / sqrt(2);...
					(model.Fs_dn - model.Fs_dn_dag) / sqrt(2);...
					];
				dynamics = cell(numel(fermionic), parameters.nz);
				for iz = 1:parameters.nz
					[odisc,dynamics(:,iz),sigmak,Aw0] = getAdisc(results(i).nrgdataz{iz},fermionic,fermionic,model.ZF,'Z_L00',model.ZL,'w0',true);
				end
				[~, results(i).T_up] = getAcont(odisc, mean(cell2mat(reshape(dynamics(1,:),[1 1 parameters.nz])),3), sigmak, parameters.T/5, 'alphaz', 1/parameters.nz);
				[~, results(i).T_down] = getAcont(odisc, mean(cell2mat(reshape(dynamics(2,:),[1 1 parameters.nz])),3), sigmak, parameters.T/5, 'alphaz', 1/parameters.nz);
				results(i).Tmatrix = 0.5*(results(i).T_up + results(i).T_down);
				[~, results(i).M_down_plus] = getAcont(odisc, mean(cell2mat(reshape(dynamics(3,:),[1 1 parameters.nz])),3), sigmak, parameters.T/5, 'alphaz', 1/parameters.nz);
				[~, results(i).M_down_minus] = getAcont(odisc, mean(cell2mat(reshape(dynamics(4,:),[1 1 parameters.nz])),3), sigmak, parameters.T/5, 'alphaz', 1/parameters.nz);
				results_i = results(i);
				save(sprintf('results-%s.mat', paramID), 'results_i');
			end

			if parameters.recalc || notExist(results(i), 'chi_Sf')
				bosonic = [...
					model.Sf_K00(3);...
					model.S0_K00(3);...
					model.C0_K00(3);...
					Sf_s0 + Sf_tau0;...
					model.Sf_K00(3) - model.S0_K00(3);...
					model.Sf_K00(3) - model.C0_K00(3);...
					]
				[ocontChi,chi,chiStatic] = impSusc( ...
					results(i).nrgdataz,bosonic,parameters.T/5);

				results(i).chi_Sf = chi{1};
				results(i).chi_s0 = chi{2};
				results(i).chi_tau0 = chi{3};
				results(i).chi_SfTot0 = chi{4};
				results(i).chi_Sf_minus_s0 = chi{5};
				results(i).chi_Sf_minus_C0 = chi{6};
				results(i).chiStatic = chiStatic;
				results(i).ocontChi = ocontChi;
				results_i = results(i);
				save(sprintf('results-%s.mat', paramID), 'results_i');
			end

			if parameters.recalc || notExist(results(i), 'Sf_s0')
				[results(i).Sf_s0, results(i).Sf_tau0, results(i).SfTot0] = getEpVal(results(i).nrgdataz, Sf_s0, Sf_tau0, bosonic(4));
				results_i = results(i);
				save(sprintf('results-%s.mat', paramID), 'results_i');
			end

			% if parameters.recalc || notExist(results(i), 'SentExc') || true
			% 	% model = sigmaTau(Rhoin0, parameters.T, 0., 0., parameters.Lambda);
			% 	nrgdataBath = sprintf('./_data/C2CK-Bethe-decoup/%s', paramID);
			% 	% [~,~,results(i).nrgdatazdecoup,~] = impSE( ...
			% 	% 	model.Hmu, model.HU, model.A0, ...
			% 	% 	model.Fs, model.Zs, ...
			% 	% 	Rhoin0, ...
			% 	% 	parameters.T, parameters.Lambda,...
			% 	% 	parameters.nz, parameters.Nkeep, ...
			% 	% 	nrgdataBath);
			%
			% 	[Temps,~,~,SentTotal] = getTDconv(results(i).nrgdataz{1}, 'useT');
			% 	% [~,~,~,SentBath] = getTDconv(results(i).nrgdatazdecoup{1}, 'useT', 'Tgrid', Temps);
			% 	SentBath = 0;
			% 	results(i).SentTotal = SentTotal;
			% 	results(i).SentExc = SentTotal - SentBath + log(2);
			% 	results_i = results(i);
			% 	save(sprintf('results-%s.mat', paramID), 'results_i');
			% end
		end
	end
end

function parts = getParts(parameters)
	params = {parameters.T; parameters.Lambda; parameters.Nkeep;...
		parameters.Ndmft; J1; J2; parameters.nz;...
		parameters.Broyden; parameters.amix};
	parts = cell(size(params));
	for ip = 1:numel(params)
		value = params{ip};

		if isnumeric(value)
			% Enough precision to uniquely retain a MATLAB double.
			parts{ip} = sprintf('%.10g',value);
		elseif isstring(value) || ischar(value)
			parts{ip} = char(string(value));
		else
			error('Unsupported parameter type at index %d.',ip);
		end
	end
end
