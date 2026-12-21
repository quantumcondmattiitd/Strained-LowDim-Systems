function Vimp = VIMP_generate(Nx, Ny, as, V0, lambda, impdens, seed)
% VIMP_GENERATE generates a random disorder configuration for the lattice.
%
% INPUTS:
%   Nx      : Number of lattice sites in x-direction
%   Ny      : Number of lattice sites in y-direction
%   as      : Lattice spacing in Angstroms
%   V0      : Overall magnitude of disorder in meV
%   lambda  : Decay length of the impurity potential in nanometers
%   impdens : Number of impurities per lattice site
%   seed    : Seed for the random-number generator for reproducibility
%
% OUTPUT:
%   Vimp    : Ny-by-Nx chemical-potential variation in meV (Vdis = -Vimp).

% Set the random number generator seed for reproducibility
rng(seed);

% Number of impurities on the rectangular lattice.
Nd = floor(impdens*Ny*Nx);

% Independent standard normal impurity amplitudes.
AA = randn(1,Nd); % Standard normal samples.

% Sample the longitudinal and transverse impurity positions.
Posimpx = zeros(Nd,1);
Posimpy = zeros(Nd,1);
for nd = 1:Nd
    Posimpx(nd) = floor(rand.*Nx)+1;
    Posimpy(nd) = floor(rand.*Ny)+1;
end

Vimp = zeros(Ny,Nx);
for nya = 1:Ny
    for nxa = 1:Nx
        for nd = 1:Nd
            dist = sqrt((nxa-Posimpx(nd))^2 + (nya-Posimpy(nd))^2).*as;
            Vimp(nya,nxa) = Vimp(nya,nxa) + AA(nd).*exp(-dist.*0.1/lambda);
        end
    end
end
 
Vimp=Vimp.*V0;

end