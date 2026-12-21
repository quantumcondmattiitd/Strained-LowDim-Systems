clc
clear
close all

% =========================================================================
% Wavefunction_plot_all4.m
%
% Compares the three physical 1D strain-response models at identical
% physical parameters, strain profile, and disorder realization:
%
%   1) band_shift_only 2) kinetic_soc_only 3) combined
%
% The default comparison contains the three channels in Eq. (19).
% Each channel has an individual figure. The optional comparison
% figure places the densities on a common vertical scale.
%
% The Majorana-polarization definition
% follows the chiral-symmetric 1D convention of Wavefunction_plot.m:
%
%   P_x(i) = 2 Re[u_down(i) v_down^*(i) - u_up(i) v_up^*(i)].
%
% Figure 18 uses a clean wire at h = 4*delta and epsilon0 = 0.03.
% The reference panel uses epsilon0 = 0.
% =========================================================================

%% Section 1: Input parameters
[as, t0, alpha0, delta, N] = paramset(0);
mu = 3.3333*delta;                  % chemical potential in meV
hc = sqrt(mu^2 + delta^2);          % clean uniform reference transition
h = 4*delta;                        % Zeeman field in meV

% ----------------------- STRAIN INPUT ------------------------------------
% Maximum site strain as a dimensionless fraction.
% For example, epsilon0 = 0.03 specifies 3% strain at the endpoints.
% Use 0 for the reference and 0.03 for the three strained panels
% of Fig. 18.
epsilon0 = 0.00;

% Manuscript strain profile:
%   'both' selects Eq. (23) and 'one' selects Eq. (21).
% Normalized profiles: s_i=(i-1)/(N-1), linear=epsilon0*s_i,
% symmetric=2*epsilon0*abs(s_i-1/2). Exact site-endpoint normalization.
profile_flag = 'both';

% Keep the switch below false for the three-channel comparison.
% The optional fourth calculation uses a fixed kinetic diagonal.
include_artifact = false;

if include_artifact
    study_modes = { ...
        'fixed_onsite_artifact', ...
        'band_shift_only', ...
        'kinetic_soc_only', ...
        'combined'};
else
    study_modes = { ...
        'band_shift_only', ...
        'kinetic_soc_only', ...
        'combined'};
end

% Phenomenological response of effective hopping/Rashba to prescribed
% strain.
strain_opts.gamma_t = 1.0;
strain_opts.beta_t2 = 0.0;
strain_opts.gamma_alpha = 1.0;
strain_opts.beta_alpha2 = 0.0;

% Explicit scalar strain-to-band-edge response:
%   V_strain = Ceps1*epsilon + Ceps2*epsilon^2.
%
% 'manuscript_reference' automatically uses Ceps1=2*t0 and Ceps2=0. 'custom'
% uses the numerical Ceps1_meV/Ceps2_meV values entered below.
strain_opts.scalar_response = 'manuscript_reference'; % 'manuscript_reference' or 'custom'
strain_opts.Ceps1_meV = 100.0;  % used only for scalar_response='custom'
strain_opts.Ceps2_meV = 0.0;    % keep zero for main linear-response study

% The individual panels show mjA in red and mjB in blue.
% The comparison figure uses common vertical limits.
make_comparison_figure = true; % shared-scale comparison in addition to individual figures
% Each annotation specifies its own font size.
% The following variable is reserved for typography settings.
annotation_font_size = 25;       % Reserved parameter. The annotation calls set their font sizes directly.
% Optional saving of the figures (PNG 300 dpi and vector PDF).
save_figures = false;
output_dir = 'controlled_study_figures';
if save_figures && ~exist(output_dir,'dir')
    mkdir(output_dir);
end

%% Section 2: Select ONE disorder realization shared by all selected studies
L = as*N; % wire length in Angstrom

% Options: 'clean', 'stored', 'generated'
disorder_flag = 'clean';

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

        % Generate disorder ONCE outside the mode loop. This ensures all
        % selected studies use exactly the same random disorder
        % realization.
        dmu_dis = VIMP_generate(N,as,V0,lambda_dis,nd,seed);

    otherwise
        error('Invalid disorder_flag. Use clean, stored, or generated.');
end

% The disorder array represents a chemical-potential variation.
% The electron onsite term contains -mu + Vdis, so the potential
% entering the Hamiltonian is Vdis = -dmu_dis.
Vdis = -dmu_dis;

%% Section 3: Allocate arrays for comparison summary
n_modes = numel(study_modes);

summary_mode = cell(n_modes,1);
summary_epsMax = zeros(n_modes,1);
summary_VstrainMax = zeros(n_modes,1);
summary_E1 = zeros(n_modes,1);
summary_Eexc = zeros(n_modes,1); % E2, retained for transparent diagnostics
summary_xi = zeros(n_modes,1);   % Finite-size separation of the second pair, xi = 2*E2.
summary_deltaE = zeros(n_modes,1);
summary_MPL = zeros(n_modes,1);
summary_MPR = zeros(n_modes,1);
summary_MPprod = zeros(n_modes,1);

% These arrays are ONLY for the optional shared-axis comparison plot.
mode_wave_A = cell(n_modes,1);
mode_wave_B = cell(n_modes,1);


%% Section 4: Run all selected study modes
for imode = 1:n_modes

    study_mode = study_modes{imode};

    fprintf('\n');
    fprintf('============================================================\n');
    fprintf('Running controlled study %d/%d: %s\n', ...
            imode,n_modes,study_mode);
    fprintf('============================================================\n');

    %% 4A: Build strain-dependent coefficients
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
            strain_model.epsilon_max_actual, ...
            100*strain_model.epsilon_max_actual);
    fprintf('Scalar response Ceps1              : %.6f meV\n', ...
            strain_model.Ceps1_meV);
    fprintf('Scalar response Ceps2              : %.6f meV\n', ...
            strain_model.Ceps2_meV);
    fprintf('Maximum |V_strain|                 : %.6f meV\n', ...
            max(abs(Vstrain)));

    %% 4B: Construct and diagonalize BdG Hamiltonian
    Vscalar = Vdis + Vstrain;

    H = matrix_H_1Dnanowire(N,t_bond,alpha_bond,kinetic_diag, ...
                            mu,Vscalar,delta,h);

    [vec,val] = eig(H);
    [d,idx_sort] = sort(real(diag(val)),'ascend');
    vec = vec(:,idx_sort);

    % For an exact particle-hole-symmetric spectrum:
    %   d(2*N+1) = E1 = lowest positive energy d(2*N+2) = E2 = next
    %   positive energy
    E1 = d(2*N+1);
    E2 = d(2*N+2);
    deltaE_pair = d(2*N+1)-d(2*N);
    Eexc = E2;  % retain positive E2 energy [meV]
    xi = 2*E2; % Separation of the second particle-hole pair.

    %% 4C: Extract Majorana components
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

    %% 4D: Majorana polarization -- 1D chiral-symmetric definition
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
            PMX(nn) = PMX(nn) + gauss(ii).*2.*real( ...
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
            MPx_L,MPx_R,real(MP_product));

    %% 4E: Store numerical summary
    summary_mode{imode} = study_mode;
    summary_epsMax(imode) = strain_model.epsilon_max_actual;
    summary_VstrainMax(imode) = max(abs(Vstrain));
    summary_E1(imode) = E1;
    summary_Eexc(imode) = Eexc;
    summary_xi(imode) = xi;
    summary_deltaE(imode) = deltaE_pair;
    summary_MPL(imode) = MPx_L;
    summary_MPR(imode) = MPx_R;
    summary_MPprod(imode) = real(MP_product);

    mode_wave_A{imode} = mjA;
    mode_wave_B{imode} = mjB;

    %% 4F: Plot this mode in a separate figure (reference layout)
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
        'LineStyle','none','FontSize',22,'Interpreter','latex');

    annotation('textbox',[0.28 0.60 0.20 0.25], ...
        'String',{['$h=' num2str(round(h/delta,2)) '\Delta$']}, ...
        'LineStyle','none','FontSize',22,'Interpreter','latex');

    annotation('textbox',[0.48 0.60 0.22 0.25], ...
        'String',{['$\mathcal{P}^{r}=' num2str(round(MPx_R,3)) '$']}, ...
        'LineStyle','none','FontSize',22,'Interpreter','latex');

    annotation('textbox',[0.68 0.60 0.22 0.25], ...
        'String',{['$\mathcal{P}^{l}=' num2str(round(MPx_L,3)) '$']}, ...
        'LineStyle','none','FontSize',22,'Interpreter','latex');

    annotation('textbox',[0.48 0.48 0.24 0.25], ...
        'String',{['$\xi=' num2str(round(xi/delta,3)) '\Delta$']}, ...
        'LineStyle','none','FontSize',22,'Interpreter','latex');

    annotation('textbox',[0.68 0.48 0.24 0.25], ...
        'String',{['$\delta E=' num2str(round(deltaE_pair/delta,3)) '\Delta$']}, ...
        'LineStyle','none','FontSize',22,'Interpreter','latex');

    strain_label = sprintf('$\\varepsilon_0=%.2f\\%%$',100*epsilon0);
    annotation('textbox',[0.28 0.48 0.22 0.25], ...
       'String',{strain_label}, ...
       'LineStyle','none','FontSize',22, ...
       'Interpreter','latex');

    set(gcf,'Position',[1000 1000 1100 330]);
    drawnow;
    fig = gcf;

    %% 4G: Optional high-quality exports of individual modes
    if save_figures
        outname = sprintf('Wavefunction_%s_eps_%0.4f', ...
                          study_mode,epsilon0);
        exportgraphics(fig,fullfile(output_dir,[outname '.png']), ...
            'Resolution',300);
        exportgraphics(fig,fullfile(output_dir,[outname '.pdf']), ...
            'ContentType','vector');
    end
end

%% Section 4H: Optional comparison figure (shared y scale)
% Same physical input and one disorder realization in all selected panels.
% Common y limits make localization and peak-height comparisons meaningful.
if make_comparison_figure
    max_density = 0;
    for imode = 1:n_modes
        max_density = max([max_density, ...
            max(mode_wave_A{imode}),max(mode_wave_B{imode})]);
    end
    % Same y limit in all panels; upper space for labels INSIDE each axes.
    max_density = max(1e-12,1.95*max_density);

    % Automatically select layout according to the number of modes.
    switch n_modes
        case 3
            nrows = 3;
            ncols = 1;
            fig_position = [100 50 1100 950];
        case 4
            nrows = 2;
            ncols = 2;
            fig_position = [100 100 1300 810];
        otherwise
            ncols = ceil(sqrt(n_modes));
            nrows = ceil(n_modes/ncols);
            fig_position = [100 100 1300 810];
    end

    comparison_fig = figure('Color','w', ...
        'Name',sprintf('%d strain-response modes (shared y scale)',n_modes), ...
        'NumberTitle','off','Units','pixels', ...
        'Position',fig_position);
    for imode = 1:n_modes
        ax = subplot(nrows,ncols,imode,'Parent',comparison_fig);
        a1 = area(ax,(1:N)./N,mode_wave_A{imode}, ...
                  'FaceColor','red','EdgeColor','none');
        hold(ax,'on');
        a2 = area(ax,(1:N)./N,mode_wave_B{imode}, ...
                  'FaceColor','blue','EdgeColor','none');
        a1.FaceAlpha = 0.5;
        a2.FaceAlpha = 0.5;
        set(ax,'XLim',[0 1],'YLim',[0 max_density], ...
            'XTick',[0 .25 .5 .75 1],'YTick',[], ...
            'FontName','Times New Roman', ...
            'FontSize',15,'LineWidth',1.6,'Box','on','Layer','top');
        xlabel(ax,'$x/L$','FontSize',20,'Interpreter','latex');
        ylabel(ax,'$|\psi|^2$ (a.u.)', ...
                  'FontSize',20,'Interpreter','latex');

        % Panel labels and spectral diagnostics.
        switch study_modes{imode}
            case 'band_shift_only'
                pretty_mode = '(a) Scalar band-edge response';
            case 'kinetic_soc_only'
                pretty_mode = '(b) Hopping and Rashba SOC modulation';
            case 'combined'
                pretty_mode = '(c) Full strain response';
            case 'fixed_onsite_artifact'
                pretty_mode = 'Fixed-onsite discretization artifact';
        end
        text(ax,0.03,0.96,pretty_mode, ...
            'Units','normalized','Interpreter','none', ...
            'VerticalAlignment','top', ...
            'FontName','Times New Roman', ...
            'FontSize',15,'FontWeight','bold');
        text(ax,0.03,0.82, ...
            sprintf('\\xi/\\Delta = %.3f',summary_xi(imode)/delta), ...
            'Units','normalized','Interpreter','tex', ...
            'VerticalAlignment','top', ...
            'FontName','Times New Roman','FontSize',13);
        text(ax,0.03,0.70, ...
            sprintf('P_L = %.3f,  P_R = %.3f', ...
                    summary_MPL(imode),summary_MPR(imode)), ...
            'Units','normalized','Interpreter','none', ...
            'VerticalAlignment','top', ...
            'FontName','Times New Roman','FontSize',13);
    end
    if save_figures
        outname = sprintf('%dMode_Comparison_eps_%0.4f',n_modes,epsilon0);
        exportgraphics(comparison_fig, ...
            fullfile(output_dir,[outname '.png']),'Resolution',300);
        exportgraphics(comparison_fig, ...
            fullfile(output_dir,[outname '.pdf']),'ContentType','vector');
    end
end

%% Section 5: Print a compact comparison table after all selected runs
fprintf('\n\n');
fprintf('==================================================================================================\n');
fprintf('SUMMARY: %d controlled studies at epsilon0 = %.6f (%.3f %%)\n', ...
        n_modes,epsilon0,100*epsilon0);
fprintf('==================================================================================================\n');
fprintf('%-20s %10s %10s %10s %10s %10s %12s %12s\n', ...
        'mode','E1','xi','deltaE','MP_L','MP_R','MP_L*MP_R','max|Veps|');
fprintf('%-20s %10s %10s %10s %10s %10s %12s %12s\n', ...
        '','meV','meV','meV','','','','meV');
fprintf('--------------------------------------------------------------------------------------------------\n');

for imode = 1:n_modes
    fprintf('%-20s %10.6f %10.6f %10.6f %10.5f %10.5f %12.5f %12.6f\n', ...
        summary_mode{imode}, ...
        summary_E1(imode), ...
        summary_xi(imode), ...
        summary_deltaE(imode), ...
        summary_MPL(imode), ...
        summary_MPR(imode), ...
        summary_MPprod(imode), ...
        summary_VstrainMax(imode));
end

fprintf('==================================================================================================\n');

% Create a MATLAB table in the workspace for comparison and export.
comparison_table = table( ...
    summary_mode, ...
    summary_epsMax, ...
    summary_VstrainMax, ...
    summary_E1, ...
    summary_xi, ...
    summary_deltaE, ...
    summary_MPL, ...
    summary_MPR, ...
    summary_MPprod, ...
    'VariableNames',{ ...
        'StudyMode', ...
        'MaxStrain', ...
        'MaxAbsVstrain_meV', ...
        'E1_meV', ...
        'xi_meV', ...
        'PairSplitting_meV', ...
        'MP_Left', ...
        'MP_Right', ...
        'MP_Product'});

disp(comparison_table);