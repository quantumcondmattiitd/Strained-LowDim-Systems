clc
clear
% Calculate the energy-filtered density and polarization of a coupled strip.
% Run from this folder. All energies are in meV, epsilon0 is a fraction.
%% Section 1: Input parameters
[as, tx0, ty0, alpha0, delta, Nx, Ny] = paramsetquasi1D(0);
mu = 3*delta;             % Chemical potential in the selected transverse energy convention.
h =  5.33333*delta;         % Field used in Fig. 13(b).
alphay0 = alpha0;         % transverse Rashba bond amplitude
N=Nx*Ny;
% 'legacy_center' uses Kx + Ky - 2*ty0 for Ny > 1.
% 'band_bottom' uses Kx+Ky: to reproduce the same H, use mu+2*ty0 (Ny>1).
mu_reference = 'legacy_center';

% ----------------------- STRAIN INPUT ------------------------------------
epsilon0 = 0.04;          % Maximum longitudinal strain as a fraction (0.04 = 4%).
epsilon0_y = 0.00;        % Transverse strain is zero in Fig. 13.
% The normalized longitudinal coordinate runs from zero to one.
% The symmetric profile has equal strain at both endpoints.
profile_flag = 'both';    % 'both'/'symmetric' or 'one'/'linear'

% Strain-response channels in Eq. (19).
% Figure 13 uses the combined response.
% 'band_shift_only'      : explicit scalar response only
% 'kinetic_soc_only'     : consistent kinetic and Rashba response, no scalar
% 'combined'             : both physical response channels
study_mode = 'combined';
strain_opts.gamma_t = 1.0;
strain_opts.beta_t2 = 0.0;
strain_opts.gamma_alpha = 1.0;
strain_opts.beta_alpha2 = 0.0;
strain_opts.scalar_response = 'manuscript_reference'; % or 'custom'
strain_opts.Ceps1_meV = 100.0; % only used in custom mode; reference=2*tx0
strain_opts.Ceps2_meV = 0.0;
% Optional independent transverse response, only relevant if epsilon0_y>0:
% strain_opts.gamma_t_y=1; strain_opts.gamma_alpha_y=1;
% strain_opts.scalar_response_y='custom'; strain_opts.Ceps1_meV_y=2*ty0;
% strain_opts.Ceps2_meV_y=0;

% ----------------------- DISORDER INPUT ----------------------------------
disorder_flag = 'stored'; % 'clean', 'stored'/'disordered', or 'generated'
disorder_configuration = 15; % Stored 5-by-400 array for Fig. 13.
V0 = 2.0; lambda_dis = 10; impdens = 0.05; seed = 1; % generated only

% ----------------------- SOLVER / DIAGNOSTICS ----------------------------
solver_flag = 'sparse'; % 'full' for exact dense diagonalization (high RAM)
num_eigs = 24;          % initial count, automatically increased if needed
mp_phase_flag = 'largest_component'; % Eigenvector phase convention for the spectral sum in Eq. (51).
% The 'solver' setting retains the phases returned by the eigensolver.
% The figure uses the energy-filtered polarization. The reported single-state
% magnitudes and correlator are invariant under a global phase change.
save_figure = false;
plot_output_dir = 'quasi1D_wavefunction_figures';

%% Section 2: Build strain-dependent coefficients
strain_model=build_strain_model_quasi1D(Nx,Ny,tx0,ty0,alpha0,alphay0, ...
    epsilon0,epsilon0_y,profile_flag,study_mode,strain_opts,mu_reference);
Vstrain=strain_model.Vstrain;
fprintf('Study mode: %s\n',study_mode);
fprintf('Maximum longitudinal strain: %.6f = %.3f %%\n',max(strain_model.x.epsilon_site),100*max(strain_model.x.epsilon_site));
fprintf('Maximum transverse strain:   %.6f = %.3f %%\n',max(strain_model.y.epsilon_site),100*max(strain_model.y.epsilon_site));
fprintf('Reference: %s; Ceps_x=%.6f meV; max |Vstrain|=%.6f meV\n', ...
    mu_reference,strain_model.x.Ceps1_meV,max(abs(Vstrain(:))));
if strcmpi(study_mode,'fixed_onsite_artifact')
    fprintf('Fixed-onsite artifact is a diagnostic comparison, not the corrected physical model.\n');
end

%% Section 3: Select disorder configuration
switch lower(disorder_flag)
    case 'clean'
        dmu_dis=zeros(Ny,Nx);
    case {'stored','disordered'}
        if Nx~=400 || Ny~=5, error('Stored disorder requires Nx=400, Ny=5.'); end
        if ~isscalar(disorder_configuration) || disorder_configuration<1 || disorder_configuration>15 || disorder_configuration~=floor(disorder_configuration)
            error('Stored disorder configuration must be an integer from 1 to 15.');
        end
        dmu_dis=disorderconfigquasi1dny5(disorder_configuration);
    case 'generated'
        dmu_dis=VIMP_generate(Nx,Ny,as,V0,lambda_dis,impdens,seed);
    otherwise
        error('Invalid disorder_flag. Use clean, stored, or generated.');
end
if ~isequal(size(dmu_dis),[Ny,Nx]), error('Unexpected disorder array size.'); end
% Stored entries are chemical-potential variations, so Vdis = -dmu_dis.
Vdis=-dmu_dis;
Vscalar=Vdis+Vstrain;
Vimp=dmu_dis; % The disorder heatmap displays -Vdis in units of delta.

%% Section 4: Construct and diagonalize BdG Hamiltonian
tic
H=matrix_H_quasi_1Dnanowire(Nx,Ny,strain_model.tx_bond,strain_model.ty_bond, ...
    strain_model.alpha_bond,strain_model.alphay_bond,strain_model.kinetic_diag, ...
    mu,Vscalar,delta,h);
[vec,d,solver_info]=solve_low_energy_quasi1D(H,delta,solver_flag,num_eigs,1e-12);
fprintf('%s solver: %d eigenpairs; max residual %.3e meV; pair error %.3e meV\n', ...
    solver_info.method,solver_info.n_eigs,solver_info.max_residual,solver_info.ph_pair_error);

%% Sections 5--6: Majorana components and generalized MP
results=diagnostics_quasi1D(vec,d,Nx,Ny,delta,mp_phase_flag);
E1=results.E1; E2=results.E2; deltaE_pair=results.deltaE_pair; xi=results.xi;
mjAA=results.mjAA; mjBB=results.mjBB; MjAA=results.MjAA; MjBB=results.MjBB;
PMX=results.PMX; PMY=results.PMY;
norm_MP_L=results.norm_MP_L; norm_MP_R=results.norm_MP_R;
mod_MP_L=results.mod_MP_L; mod_MP_R=results.mod_MP_R;
fprintf('deltaE/Delta=%.8g; xi/Delta=%.8g; Esep/Delta=%.8g\n',deltaE_pair/delta,xi/delta,results.Esep/delta);
fprintf('Spectral MP: |Pl|=%.6g; |Pr|=%.6g; Pl*conj(Pr)=%+.6g%+.6gi\n', ...
    mod_MP_L,mod_MP_R,real(results.correlator),imag(results.correlator));
fprintf('Lowest-state MP: |Pl|=%.6g; |Pr|=%.6g; Pl*conj(Pr)=%+.6g%+.6gi\n', ...
    abs(results.MP_lowest_L),abs(results.MP_lowest_R),real(results.correlator_lowest),imag(results.correlator_lowest));
fprintf('Elapsed time: %.2f s\n',toc);
clear vec

%% Section 7: Plot the energy-filtered density
% The title reports the maximum strain as a percentage.
% For nonzero transverse strain, both amplitudes are shown.
strain_text = [num2str(100*epsilon0,'%g'), '\%'];

if epsilon0_y~=0
    strain_text = [strain_text, ',\;\epsilon_{0,y}=', ...
        num2str(100*epsilon0_y,'%g'), '\%'];
end
figure;
pcolor(mjAA+mjBB);
hold on
colormap hot
shading interp
x0=100;
y0=1000;
width=2000;
height=100;
set(gcf,'position',[x0,y0,width,height])
set(gca,'XTick',[])
set(gca,'YTick',[])
title(['$\mu = ', num2str(round(mu/delta,2)), ...
    '\Delta,\;  h = ', num2str(round(h/delta,2)), ...
    '\Delta, \; \epsilon_0 = ', strain_text, ...
    ',\; \delta E=', num2str(round(deltaE_pair/delta,3)),...
    '\Delta,\; \xi=', num2str(round(xi/delta,3)),...
    '\Delta, \; |\mathcal{P}^l| = ', num2str(round(mod_MP_L,2)), ...
    ', \; |\mathcal{P}^r| = ', num2str(round(mod_MP_R,2)), ...
    ', \; \mathcal{P}_l \mathcal{P}_r^* = ', num2str(round(real(norm_MP_L * conj(norm_MP_R)),2)), '$'], ...
    'Interpreter', 'latex');
ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
xlabel('$x/L$', 'FontSize', 40, 'Interpreter', 'latex','FontName','Times New Roman')
set(gca, 'LineWidth', 3, 'FontSize', 15, 'FontWeight', 'bold','FontName','Times New Roman');
ax = gca;
ax.Title.FontSize = 30;
fig_wave=gcf;

%% Plot the disorder-induced chemical-potential variation
figure;
pcolor(Vimp./delta);
hold on
colormap hot
shading interp
x0=100;
y0=1000;
width=2000;
height=100;
set(gcf,'position',[x0,y0,width,height])
set(gca,'XTick',[])
set(gca,'YTick',[])
set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');
fig_dis=gcf;
if save_figure
    if ~exist(plot_output_dir,'dir'), mkdir(plot_output_dir); end
    stem=sprintf('%s_%s_mu%.3g_h%.3g_epsX%.5g_epsY%.5g',study_mode,disorder_flag,mu/delta,h/delta,epsilon0,epsilon0_y);
    if any(strcmpi(disorder_flag,{'stored','disordered'})), stem=[stem,sprintf('_id%d',disorder_configuration)]; end
    if strcmpi(disorder_flag,'generated'), stem=[stem,sprintf('_seed%d',seed)]; end
    savefig(fig_wave,fullfile(plot_output_dir,[stem,'_wave.fig']));
    savefig(fig_dis,fullfile(plot_output_dir,[stem,'_dis.fig']));
    exportgraphics(fig_wave,fullfile(plot_output_dir,[stem,'_wave.png']),'Resolution',300);
    exportgraphics(fig_dis,fullfile(plot_output_dir,[stem,'_dis.png']),'Resolution',300);
end

%% Optional projections and polarization maps
% Sum the component densities over the transverse sites.

% figure
% a1=area((1:Nx)./Nx,MjAA,'FaceColor','red','LineStyle','none');
% hold on
% a2=area((1:Nx)./Nx,MjBB,'FaceColor','blue','LineStyle','none');
% a1.FaceAlpha = 0.5;
% a2.FaceAlpha = 0.5;
%
% set(gca,'ytick',[])
%
% xlabel('$x/L$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
% ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
%
% set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');



%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Real part of the local polarization.
%
% figure;
% pcolor(PMX);
% hold on
% colormap hot
% shading interp
% x0=100;
% y0=1000;
% width=2000;
% height=100;
% set(gcf,'position',[x0,y0,width,height])
% set(gca,'XTick',[])
% set(gca,'YTick',[])
%
% set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');

%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Imaginary part of the local polarization.
%
% figure;
% pcolor(PMY);
% hold on
% colormap hot
% shading interp
% x0=100;
% y0=1000;
% width=2000;
% height=100;
% set(gcf,'position',[x0,y0,width,height])
% set(gca,'XTick',[])
% set(gca,'YTick',[])
%
% %xlabel('$x/L$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
% %ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
%
% set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');

