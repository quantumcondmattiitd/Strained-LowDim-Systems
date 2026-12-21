function model = build_strain_model_1D(N,t0,alpha0,epsilon0,profile_flag,study_mode,opts)
% BUILD_STRAIN_MODEL_1D  Construct the site and bond coefficients of a strained wire.
%
% PHENOMENOLOGICAL STRAIN RESPONSE
% ------------------------------------------
% epsilon(x) is a prescribed dimensionless local mechanical-strain fraction.
% epsilon0 = 0.01 specifies a maximum strain of 1%. The effective hopping,
% Rashba bond amplitude and scalar potential depend on the local strain
% through the following phenomenological coefficients.
%
%   t(epsilon)     = t0     * [1 - gamma_t*epsilon + beta_t2*epsilon^2]
%   alpha(epsilon) = alpha0 * [1 - gamma_alpha*epsilon + beta_alpha2*epsilon^2]
%
% and the optional scalar band-edge response is
%
%   V_strain(epsilon) = Ceps1*epsilon + Ceps2*epsilon^2 .
%
% Ceps1 and Ceps2 are phenomenological strain-to-band-edge response
% coefficients. A material-specific interpretation requires independent
% calibration for the device under consideration.
%
% STRAIN PROFILE NORMALIZATION
% ----------------------------------------------------------------------
% The normalized site coordinate is s_i = (i-1)/(N-1).
%   one-sided: epsilon_i = epsilon0*s_i;
%   symmetric: epsilon_i = 2*epsilon0*abs(s_i-1/2).
% Each strained endpoint attains epsilon0. The symmetric profile is
% inversion symmetric for either parity of N.
% For even N, the two central sites have strain epsilon0/(N-1).
% The internal bond strain is the mean of the adjacent site strains.
% The exterior half-bonds take the corresponding endpoint strain.
%
% SEPARATION OF STRAIN-RESPONSE CHANNELS
% ------------------------------------------------
% For the three response channels in Eq. (19), the kinetic diagonal
% is the sum of the neighboring half-bond hoppings. The scalar potential
% is specified independently of these hoppings.
%
%   'band_shift_only'  : t=t0, alpha=alpha0; only explicit V_strain varies.
%   'kinetic_soc_only' : V_strain=0; t and alpha vary, with a consistent
%                        Hermitian kinetic discretization.
%   'combined'         : t and alpha vary together with the explicit
%                        scalar band-edge response.
%
% The optional fixed-diagonal comparison uses a constant kinetic
% diagonal and samples each bond at its left site. This comparison
% is separate from the three response channels in the manuscript.
%
% opts fields
% -----------
%   gamma_t       (default 1)
%   beta_t2       (default 0)
%   gamma_alpha   (default 1)
%   beta_alpha2   (default 0)
%
%   scalar_response = 'manuscript_reference' or 'custom'
%       'manuscript_reference': Ceps1=2*t0 and Ceps2=0, the phenomenological
%          reference coefficient used in the manuscript. It is not a
%          material-specific deformation-potential calibration.
%       'custom': use opts.Ceps1_meV and opts.Ceps2_meV.
%
%   Ceps1_meV, Ceps2_meV: used only for scalar_response='custom'.
%
% OUTPUT
% ------
% model.epsilon_site      prescribed site strain fraction
% model.epsilon_bond      strain averaged on internal bonds
% model.t_bond            N-1 hopping coefficients
% model.alpha_bond        N-1 Rashba bond coefficients
% model.kinetic_diag      N onsite kinetic coefficients
% model.Vstrain           N explicit scalar strain potentials (meV)
% model.Ceps1_meV         scalar linear response used (meV)
% model.Ceps2_meV         scalar quadratic response used (meV)

    if nargin < 7 || isempty(opts)
        opts = struct();
    end

    opts = set_default(opts,'gamma_t',1.0);
    opts = set_default(opts,'beta_t2',0.0);
    opts = set_default(opts,'gamma_alpha',1.0);
    opts = set_default(opts,'beta_alpha2',0.0);
    opts = set_default(opts,'scalar_response','manuscript_reference');
    opts = set_default(opts,'Ceps1_meV',NaN);
    opts = set_default(opts,'Ceps2_meV',0.0);

    if ~isscalar(epsilon0) || ~isfinite(epsilon0) || epsilon0 < 0
        error('epsilon0 must be a finite non-negative scalar.');
    end
    if N < 2 || floor(N) ~= N
        error('N must be an integer >= 2.');
    end

    % ------------------------------------------------------------------
    % The normalized coordinate includes both physical endpoints.
    % The one-sided and symmetric profiles are given by Eqs. (21) and (23).
    % ------------------------------------------------------------------
    s = (0:N-1) ./ (N-1);  % s(1)=0 and s(N)=1 exactly

    switch lower(profile_flag)
        case {'both','symmetric'}
            epsilon_site = 2*epsilon0 .* abs(s - 0.5);

        case {'one','linear','asymmetric'}
            epsilon_site = epsilon0 .* s;

        otherwise
            error('Invalid profile_flag. Use both/symmetric or one/linear/asymmetric.');
    end

    % Strain on internal bonds.  Averaging neighboring site strains is the
    % natural discrete realization of a smooth position-dependent coefficient.
    epsilon_bond = 0.5 .* (epsilon_site(1:end-1) + epsilon_site(2:end));

    % The kinetic diagonal includes two exterior half-bonds.
    % Assigning the endpoint values to these half-bonds implements the
    % hard-wall convention and gives a diagonal of 2*t0 in the uniform limit.
    epsilon_half = [epsilon_site(1), epsilon_bond, epsilon_site(end)];

    t_factor_half = 1 - opts.gamma_t.*epsilon_half + ...
                       opts.beta_t2.*epsilon_half.^2;
    alpha_factor_bond = 1 - opts.gamma_alpha.*epsilon_bond + ...
                           opts.beta_alpha2.*epsilon_bond.^2;

    if any(t_factor_half <= 0)
        error('Chosen strain response makes a kinetic coefficient non-positive.');
    end

    % ------------------------------------------------------------------
    % Scalar strain-to-band-edge response.
    % ------------------------------------------------------------------
    switch lower(opts.scalar_response)
        case {'manuscript_reference','referee_control','control'}
            Ceps1 = 2*t0;
            Ceps2 = 0.0;

        case {'custom','phenomenological'}
            Ceps1 = opts.Ceps1_meV;
            Ceps2 = opts.Ceps2_meV;
            if ~isscalar(Ceps1) || ~isfinite(Ceps1)
                error(['For scalar_response=''custom'', set a finite ', ...
                       'opts.Ceps1_meV explicitly.']);
            end
            if ~isscalar(Ceps2) || ~isfinite(Ceps2)
                error('opts.Ceps2_meV must be a finite scalar.');
            end

        otherwise
            error(['Invalid scalar_response. Use ''manuscript_reference'' ', ...
                   'or ''custom''.']);
    end

    Vstrain_candidate = Ceps1.*epsilon_site + Ceps2.*epsilon_site.^2;

    % ------------------------------------------------------------------
    % Select the controlled study.
    % ------------------------------------------------------------------
    switch lower(study_mode)
        case {'fixed_onsite_artifact','legacy_mixed','legacy_original','legacy'}
            % For this comparison, the strain at site i determines the hopping
            % and Rashba coefficient on bond (i,i+1). The onsite kinetic
            % contribution is fixed at 2*t0.
            eps_left_bond = epsilon_site(1:end-1);
            t_bond = t0 .* (1 - opts.gamma_t.*eps_left_bond + ...
                                 opts.beta_t2.*eps_left_bond.^2);
            alpha_bond = alpha0 .* (1 - opts.gamma_alpha.*eps_left_bond + ...
                                         opts.beta_alpha2.*eps_left_bond.^2);
            kinetic_diag = 2*t0 .* ones(1,N);
            Vstrain = zeros(1,N);

        case {'band_shift_only','scalar_only'}
            t_bond = t0 .* ones(1,N-1);
            alpha_bond = alpha0 .* ones(1,N-1);
            kinetic_diag = 2*t0 .* ones(1,N);
            Vstrain = Vstrain_candidate;

        case {'kinetic_soc_only','curvature_only'}
            t_half = t0 .* t_factor_half;
            t_bond = t_half(2:N);
            alpha_bond = alpha0 .* alpha_factor_bond;
            kinetic_diag = t_half(1:N) + t_half(2:N+1);
            Vstrain = zeros(1,N);

        case {'combined','full'}
            t_half = t0 .* t_factor_half;
            t_bond = t_half(2:N);
            alpha_bond = alpha0 .* alpha_factor_bond;
            kinetic_diag = t_half(1:N) + t_half(2:N+1);
            Vstrain = Vstrain_candidate;

        otherwise
            error(['Invalid study_mode. Use fixed_onsite_artifact, band_shift_only, ', ...
                   'kinetic_soc_only, or combined.']);
    end

    if any(~isfinite(t_bond)) || any(~isfinite(alpha_bond)) || ...
       any(~isfinite(kinetic_diag)) || any(~isfinite(Vstrain))
        error('Non-finite value generated in strain model. Check input parameters.');
    end

    model.epsilon_site = epsilon_site;
    model.epsilon_bond = epsilon_bond;
    model.t_bond = t_bond;
    model.alpha_bond = alpha_bond;
    model.kinetic_diag = kinetic_diag;
    model.Vstrain = Vstrain;
    model.study_mode = study_mode;
    model.profile_flag = profile_flag;
    model.epsilon0 = epsilon0;
    model.epsilon_max_actual = max(abs(epsilon_site));
    model.Ceps1_meV = Ceps1;
    model.Ceps2_meV = Ceps2;
    model.opts = opts;
end

function s = set_default(s,field,value)
    if ~isfield(s,field) || isempty(s.(field))
        s.(field) = value;
    end
end
