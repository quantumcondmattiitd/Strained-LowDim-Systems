function out = calculate_Cseries_wavefunction_1D(N,t0,alpha0,Delta,mu,h,epsilon0,profile_flag,study_mode,strain_opts,Vdis)
% CALCULATE_CSERIES_WAVEFUNCTION_1D
% Evaluate one scalar coefficient at fixed field and strain.
% The output contains the component densities, polarization, energies,
% local effective chemical potential and linearly interpolated zeros of M(x).
% M(x) is evaluated in the local k = 0 approximation.
%
% h, Delta, t0, alpha0, mu, Vdis, and Ceps1 are in meV; M in meV^2.

if mod(N,2) ~= 0 || N < 4
    error('Cseries:EvenN','Existing left/right polarization convention needs even N >= 4.');
end
if ~isscalar(mu) || ~isscalar(h) || ~isscalar(Delta) || Delta <= 0
    error('Cseries:Input','Use scalar mu, h, and positive Delta.');
end
Vdis = reshape(Vdis,1,[]);
if numel(Vdis) ~= N || any(~isfinite(Vdis))
    error('Cseries:Vdis','Vdis must be a finite, length-N vector.');
end
if ~strcmpi(strain_opts.scalar_response,'custom')
    error('Cseries:Custom','This parameter scan requires scalar_response = custom.');
end
if ~any(strcmpi(study_mode,{'combined','band_shift_only'}))
    error('Cseries:Mode',['Choose combined or band_shift_only for a C scan. ', ...
        'kinetic_soc_only and fixed_onsite_artifact do not respond to Ceps1.']);
end

model = build_strain_model_1D(N,t0,alpha0,epsilon0, ...
    profile_flag,study_mode,strain_opts);
Vscalar = Vdis + model.Vstrain;
H = matrix_H_1Dnanowire(N,model.t_bond,model.alpha_bond, ...
    model.kinetic_diag,mu,Vscalar,Delta,h);
[vec,evals] = eig(H);
[d,order] = sort(real(diag(evals)),'ascend');
vec = vec(:,order);

E1 = d(2*N+1);
E2 = d(2*N+2);
deltaE = d(2*N+1)-d(2*N);  % Splitting of the lowest particle-hole pair.
xi = 2*E2;                   % Finite-size excitation scale.

% Construct both component densities from the lowest positive-energy
% eigenvector in the same basis as Wavefunction_plot_all4.m.
f = vec(:,2*N+1);
uup = f(1:4:end);
udo = f(2:4:end);
vdo = f(3:4:end);
vup = f(4:4:end);
Aup = uup - conj(vup);
Ado = udo + conj(vdo);
Bup = uup + conj(vup);
Bdo = udo - conj(vdo);
mjA = (2*(abs(Aup).^2 + abs(Ado).^2)).';
mjB = (2*(abs(Bup).^2 + abs(Bdo).^2)).';

% Energy-resolved Majorana polarization at zero energy.
% 2 Re[u_down conj(v_down) - u_up conj(v_up)],
% with Gaussian weight exp(-(E/(Delta/25))^2) over ALL BdG eigenstates.
weights = exp(-(d./(Delta/25)).^2);  % 4N x 1
Uup = vec(1:4:end,:);
Udo = vec(2:4:end,:);
Vdo = vec(3:4:end,:);
Vup = vec(4:4:end,:);
PMX = 2*real((Udo.*conj(Vdo) - Uup.*conj(Vup))*weights);
MP_L = sum(PMX(1:N/2));
MP_R = sum(PMX(N/2+1:end));

% Local topological criterion in the slowly varying limit at k = 0.
% M(x)=h^2-Delta^2-[mu - Vdis(x) - Vstrain(x)]^2.
% The expression uses the local effective chemical potential and omits
% gradient, finite-size, hopping/SOC and disorder-scattering corrections.
mu_eff = mu - Vdis - model.Vstrain;
M_local = h^2 - Delta^2 - mu_eff.^2;
s = (0:N-1)/(N-1);  % Normalized site coordinate used for the strain profile.
% Linear interpolation of sign changes, for spatial zero-crossing markers.
walls = zeros(1,0);
for j = 1:N-1
    m1 = M_local(j); m2 = M_local(j+1);
    if m1*m2 < 0
        walls(end+1) = s(j) - m1*(s(j+1)-s(j))/(m2-m1); %#ok<AGROW>
    elseif m1 == 0
        walls(end+1) = s(j); %#ok<AGROW>
    end
end
if M_local(end) == 0, walls(end+1) = s(end); end
walls = unique(walls);

out = struct();
out.N = N;
out.x = s;
out.epsilon_site = model.epsilon_site;
out.Vdis = Vdis;
out.Vstrain = model.Vstrain;
out.mu_eff = mu_eff;
out.M_local = M_local;
out.mass_zero_crossings_x = walls;
out.topological_fraction_local = mean(M_local>0);
out.mjA = mjA;
out.mjB = mjB;
out.PMX = PMX(:).';
out.MP_L = MP_L;
out.MP_R = MP_R;
out.MP_product = conj(MP_L)*MP_R;
out.E1 = E1;
out.E2 = E2;
out.deltaE = deltaE;
out.xi = xi;
out.h = h;
out.mu = mu;
out.Delta = Delta;
out.epsilon0 = epsilon0;
out.profile_flag = profile_flag;
out.study_mode = study_mode;
out.Ceps_meV = model.Ceps1_meV;
out.max_abs_Vstrain = max(abs(model.Vstrain));
out.bond_hopping = model.t_bond;
out.bond_alpha = model.alpha_bond;
out.kinetic_diag = model.kinetic_diag;
end
