clc
clear
% =========================================================================
% Wavefunction_plot.m -- STRAIN-DEPENDENT BdG MODEL
%
% Calculate the lowest positive-energy BdG state at a fixed Zeeman field.
% Section 1 specifies the wire, field and strain response.
% Section 3 selects either a clean wire or a disorder realization.
% The spatial profiles use the lowest positive-energy eigenvector.
% The polarization includes all eigenstates with Gaussian weights.
% The reported energy scales are deltaE = 2*E1 and xi = 2*E2.
% The plotted densities are mjA (red) and mjB (blue).
% Figure export is optional.
% =========================================================================

%% Section 1: Input parameters
[as, t0, alpha0, delta, N] = paramset(0);
mu = 3.3333*delta;                  % chemical potential in meV
hc = sqrt(mu^2 + delta^2);          % clean uniform reference transition
h =  4*delta;                        % Zeeman field in meV

% ----------------------- STRAIN INPUT ------------------------------------
% epsilon0 specifies the maximum site strain as a dimensionless fraction.
% The input value is independent of the number of lattice sites.
%   epsilon0 = 0.01 -> 1% strain
%   epsilon0 = 0.03 -> 3% strain
%
% The normalized coordinate s_i = (i-1)/(N-1) runs from zero to one.
% The one-sided profile is epsilon0*s_i.
% The symmetric profile is 2*epsilon0*abs(s_i-1/2).
% For even N the two central sites have strain epsilon0/(N-1).
%
% The default configuration gives the wavefunction in Fig. 7(c-i).
% For a clean wire, select clean in Section 3.
% All panel settings are listed in the repository README.
epsilon0 = 0.025;

% Manuscript strain profile:
%   'both' or 'symmetric' selects Eq. (23).
%   'one' or 'linear' selects Eq. (21).
profile_flag = 'both';

% Controlled study:
% The manuscript uses the following three response channels.
%   'band_shift_only'  scalar band-edge channel only
%   'kinetic_soc_only' hopping and Rashba modulation only
%   'combined'         all physical strain-response channels
study_mode = 'combined';

% Phenomenological response of effective hopping/Rashba to prescribed strain.
% The manuscript sets both dimensionless linear coefficients to one.
% These values specify a reference response for the model and require
% independent calibration for a particular material.
strain_opts.gamma_t = 1.0;
strain_opts.beta_t2 = 0.0;
strain_opts.gamma_alpha = 1.0;
strain_opts.beta_alpha2 = 0.0;

% Explicit scalar strain-to-band-edge response:
%   V_strain = Ceps1*epsilon + Ceps2*epsilon^2.
%
% 'manuscript_reference' sets Ceps1=2*t0 and Ceps2=0, the phenomenological
% reference coefficient used in the manuscript. This is not a
% material-specific deformation-potential calibration.
%
% For a general phenomenological study, change to 'custom' and choose Ceps1
% from a stated target band-edge modulation Vstrain_max.
strain_opts.scalar_response = 'manuscript_reference'; % 'manuscript_reference' or 'custom'
strain_opts.Ceps1_meV = t0;  % used only when scalar_response='custom'
strain_opts.Ceps2_meV = 0.0;    % keep zero in the main linear-response study

% PLOTTING OPTIONS (do not affect the numerical calculation)
% The annotation calls below specify the display properties.
annotation_font_size = 25;       % Reserved parameter. The annotation calls set their font sizes directly.
save_figure = false;         % true exports high-resolution PNG + vector PDF
plot_output_dir = 'wavefunction_figures';

%% Section 2: Build strain-dependent coefficients
strain_model = build_strain_model_1D(N,t0,alpha0,epsilon0, ...
                                     profile_flag,study_mode,strain_opts);

epsilon_site = strain_model.epsilon_site;
t_bond = strain_model.t_bond;
alpha_bond = strain_model.alpha_bond;
kinetic_diag = strain_model.kinetic_diag;
Vstrain = strain_model.Vstrain;

fprintf('Study mode                         : %s\n', strain_model.study_mode);
fprintf('Input strain amplitude epsilon0    : %.6f = %.3f %%\n', ...
        epsilon0,100*epsilon0);
fprintf('Actual max site strain in profile  : %.6f = %.3f %%\n', ...
        strain_model.epsilon_max_actual,100*strain_model.epsilon_max_actual);
fprintf('Scalar response Ceps1              : %.6f meV\n',strain_model.Ceps1_meV);
fprintf('Scalar response Ceps2              : %.6f meV\n',strain_model.Ceps2_meV);
fprintf('Maximum |V_strain|                 : %.6f meV\n',max(abs(Vstrain)));

%% Section 3: Select disorder configuration
L = as*N; % wire length in Angstrom

% Options: 'clean', 'stored', 'generated'
disorder_flag = 'stored';

switch lower(disorder_flag)
    case 'clean'
        dmu_dis = VIMP_stored(0);

    case 'stored'
        disorder_configuration = 4;
        dmu_dis = VIMP_stored(disorder_configuration);

    case 'generated'
        V0 = 2.0;          % disorder strength in meV
        lambda_dis = 10;   % disorder decay length in nm
        nd = 30;           % impurities per micrometer
        seed = 1;
        dmu_dis = VIMP_generate(N,as,V0,lambda_dis,nd,seed);

    otherwise
        error('Invalid disorder_flag. Use clean, stored, or generated.');
end

% Stored values represent chemical-potential variations in meV.
% The electron onsite term contains -mu + Vdis.
% Consequently, a positive dmu_dis corresponds to a negative Vdis.
Vdis = -dmu_dis;
Vscalar = Vdis + Vstrain;

%% Section 4: Construct and diagonalize BdG Hamiltonian
H = matrix_H_1Dnanowire(N,t_bond,alpha_bond,kinetic_diag, ...
                        mu,Vscalar,delta,h);
[vec,val] = eig(H);
[d,idx_sort] = sort(real(diag(val)),'ascend');
vec = vec(:,idx_sort);

% Positive finite-size energies after sorting.  In an exact particle-hole
% symmetric spectrum, d(2N+1)=E1 and d(2N+2)=E2.
E1 = d(2*N+1);
E2 = d(2*N+2);
deltaE_pair = d(2*N+1)-d(2*N); % splitting of the near-zero +/- pair
Eexc = E2;                      % retains the intermediate E2 energy [meV]
% Manuscript convention: xi is the FULL particle-hole separation
% across the second positive/negative BdG pair. For particle-hole-symmetric
% eigenvalues, xi = d(2*N+2) - d(2*N-1) = 2*E2.
xi = 2*E2;                      % finite-system spectral separation [meV]

%% Section 5: Extract Majorana components
F = zeros(2,4*N);
F(1,:) = vec(:,2*N+1).';
F(2,:) = vec(:,2*N).';

% Majorana component A
mA = zeros(N,4);
mjA = zeros(1,N);
for n = 1:N
    k = (n-1)*4 + 1;
    mA(n,1) = F(1,k)   - conj(F(1,k+3));
    mA(n,2) = F(1,k+1) + conj(F(1,k+2));
    mA(n,3) = conj(mA(n,1));
    mA(n,4) = conj(mA(n,2));
    mjA(n) = sum(abs(mA(n,:)).^2);
end

% Majorana component B
mB = zeros(N,4);
mjB = zeros(1,N);
for n = 1:N
    k = (n-1)*4 + 1;
    mB(n,1) = F(1,k)   + conj(F(1,k+3));
    mB(n,2) = F(1,k+1) - conj(F(1,k+2));
    mB(n,3) = conj(mB(n,1));
    mB(n,4) = conj(mB(n,2));
    mjB(n) = sum(abs(mB(n,:)).^2);
end

%% Section 6: Majorana polarization (chiral-symmetric 1D definition)
sites = N/2;
omg = 0;

uup = zeros(4*N,N);
udo = zeros(4*N,N);
vup = zeros(4*N,N);
vdo = zeros(4*N,N);
for jj = 1:4*N
    for nn = 1:N
        ii = (nn-1)*4 + 1;
        uup(jj,nn) = vec(ii,jj);
        udo(jj,nn) = vec(ii+1,jj);
        vdo(jj,nn) = vec(ii+2,jj);
        vup(jj,nn) = vec(ii+3,jj);
    end
end

gauss = exp(-(omg-d).^2./(delta/25)^2).';
PMX = zeros(1,N);
for nn = 1:N
    for ii = 1:4*N
        PMX(nn) = PMX(nn) + gauss(ii) .* 2 .* real( ...
            udo(ii,nn).*conj(vdo(ii,nn)) - ...
            uup(ii,nn).*conj(vup(ii,nn)) );
    end
end

MPx_L = sum(PMX(1:sites));
MPx_R = sum(PMX(N-sites+1:N));
MP_product = conj(MPx_L)*MPx_R;

fprintf('Lowest positive energy E1          : %.6f meV\n',E1);
fprintf('Spectral separation xi=2*E2         : %.6f meV\n',xi);
fprintf('Near-zero pair splitting deltaE    : %.6f meV\n',deltaE_pair);
fprintf('MP left / right / product          : %.6f  %.6f  %.6f\n', ...
        MPx_L,MPx_R,MP_product);

    %% Section 7: Plot the two component densities
    switch study_mode
        case 'band_shift_only'
            mode_label = 'Scalar band-edge response';
        case 'kinetic_soc_only'
            mode_label = 'Hopping and Rashba SOC modulation';
        case 'combined'
            mode_label = 'Full strain response';
        case 'fixed_onsite_artifact'
            mode_label = 'Fixed-onsite discretization artifact';
    end
    figure('Name',mode_label,'NumberTitle','off');

    p1 = area((1:N)./N,mjA,'FaceColor','red','LineStyle','none');
    hold on
    p2 = area((1:N)./N,mjB,'FaceColor','blue','LineStyle','none');

    p1.FaceAlpha = 0.5;
    p2.FaceAlpha = 0.5;

    set(gca,'ytick',[])

    xlabel('$x/L$', ...
        'FontSize',30, ...
        'Interpreter','latex', ...
        'FontName','Times New Roman')

    ylabel('$|\psi|^2$ (a.u.)', ...
        'FontSize',30, ...
        'Interpreter','latex', ...
        'FontName','Times New Roman')

    set(gca, ...
        'LineWidth',3, ...
        'FontSize',25, ...
        'FontWeight','bold', ...
        'FontName','Times New Roman');

    
    annotation('textbox',[0.16 0.60 0.25 0.25], ...
        'String',{['$\mu=' num2str(round(mu/delta,2)) '\Delta$']}, ...
        'LineStyle','none','FontSize',30,'Interpreter','latex');

    annotation('textbox',[0.28 0.60 0.20 0.25], ...
        'String',{['$h=' num2str(round(h/delta,2)) '\Delta$']}, ...
        'LineStyle','none','FontSize',30,'Interpreter','latex');

    annotation('textbox',[0.48 0.60 0.22 0.25], ...
        'String',{['$\mathcal{P}^{r}=' num2str(round(MPx_R,3)) '$']}, ...
        'LineStyle','none','FontSize',30,'Interpreter','latex');

    annotation('textbox',[0.68 0.60 0.22 0.25], ...
        'String',{['$\mathcal{P}^{l}=' num2str(round(MPx_L,3)) '$']}, ...
        'LineStyle','none','FontSize',30,'Interpreter','latex');

    annotation('textbox',[0.48 0.48 0.24 0.25], ...
        'String',{['$\xi=' num2str(round(xi/delta,3)) '\Delta$']}, ...
        'LineStyle','none','FontSize',30,'Interpreter','latex');

    annotation('textbox',[0.68 0.48 0.24 0.25], ...
        'String',{['$\delta E=' num2str(round(deltaE_pair/delta,3)) '\Delta$']}, ...
        'LineStyle','none','FontSize',30,'Interpreter','latex');

    strain_label = sprintf('$\\varepsilon_0=%.2f\\%%$',100*epsilon0);
    annotation('textbox',[0.28 0.48 0.22 0.25], ...
       'String',{strain_label}, ...
       'LineStyle','none','FontSize',30, ...
       'Interpreter','latex');

    set(gcf,'Position',[1000 1000 1100 330]);
    drawnow;
    fig = gcf;

if save_figure
    if ~exist(plot_output_dir,'dir')
        mkdir(plot_output_dir);
    end
    base = sprintf('Wavefunction_%s_eps_%0.4f',study_mode,epsilon0);
    exportgraphics(fig,fullfile(plot_output_dir,[base '.png']), ...
        'Resolution',300);
    exportgraphics(fig,fullfile(plot_output_dir,[base '.pdf']), ...
        'ContentType','vector');
end
