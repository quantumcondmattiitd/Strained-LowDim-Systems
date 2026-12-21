function model = build_strain_model_quasi1D(Nx,Ny,tx0,ty0,alpha0,alphay0,epsilon0,epsilon0_y,profile_flag,study_mode,strain_opts,mu_reference)
% Construct the longitudinal coefficients with build_strain_model_1D.
% The same independent response is applied along y if epsilon0_y is nonzero.
% Scalar response is additive in the two normal-strain components (no cross terms).
% legacy_center: transverse contribution K_y - 2*ty0.
% band_bottom:   full K_x+K_y reference to the infinite 2D band bottom.
% For Ny=1 there is no transverse kinetic or scalar term.
if nargin < 12 || isempty(mu_reference), mu_reference='legacy_center'; end
if nargin < 11 || isempty(strain_opts), strain_opts=struct(); end
if ~isscalar(Ny) || Ny<1 || Ny~=floor(Ny), error('Ny must be a positive integer.'); end
mx=build_strain_model_1D(Nx,tx0,alpha0,epsilon0,profile_flag,study_mode,strain_opts);
if Ny>1
    % By default Ceps_y=2*ty0 in manuscript_reference mode, or the same
    % custom coefficient as x. Optional independent transverse parameters.
    oy=strain_opts;
    keys={'gamma_t','beta_t2','gamma_alpha','beta_alpha2','scalar_response','Ceps1_meV','Ceps2_meV'};
    for j=1:numel(keys)
        ky=[keys{j},'_y'];
        if isfield(strain_opts,ky), oy.(keys{j})=strain_opts.(ky); end
    end
    my=build_strain_model_1D(Ny,ty0,alphay0,epsilon0_y,profile_flag,study_mode,oy);
    switch lower(mu_reference)
        case 'legacy_center', offset=2*ty0;
        case 'band_bottom', offset=0;
        otherwise, error('Use legacy_center or band_bottom for mu_reference.');
    end
else
    if epsilon0_y~=0, error('Transverse strain is undefined for Ny=1.'); end
    my=struct('epsilon_site',0,'t_bond',[],'alpha_bond',[], ...
        'kinetic_diag',0,'Vstrain',0,'Ceps1_meV',0,'Ceps2_meV',0);
    offset=0;
end
model.x=mx; model.y=my;
model.tx_bond=mx.t_bond; model.ty_bond=my.t_bond;
model.alpha_bond=mx.alpha_bond; model.alphay_bond=my.alpha_bond;
model.kinetic_diag=bsxfun(@plus,my.kinetic_diag(:)-offset,mx.kinetic_diag(:).');
model.Vstrain=bsxfun(@plus,my.Vstrain(:),mx.Vstrain(:).');
model.mu_reference=mu_reference; model.transverse_reference_offset=offset;
model.study_mode=study_mode; model.profile_flag=profile_flag;
end
