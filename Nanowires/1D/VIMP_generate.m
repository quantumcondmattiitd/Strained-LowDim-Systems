function Vimp = VIMP_generate(N, as, V0, lambda, nd, seed)
% VIMP_GENERATE generates a new random disorder configuration.
%
% INPUTS:
%   N      : Number of lattice sites
%   as     : Lattice spacing in Angstroms
%   V0     : Disorder-potential strength in meV
%   lambda : Decay length of the impurity potential in nanometers
%   nd     : Impurity density per micrometer
%   seed   : Seed for the random-number generator
%
% OUTPUT:
%   Vimp   : Chemical-potential variation at each site in meV (Vdis = -Vimp).

% Initialize the random-number generator for reproducibility
rng(seed);

% Length of the chain in Angstroms
L = as*N;

% Total number of impurities
Nd = floor(nd*L/10000);

% Random amplitudes A_i of the impurities
AA = normrnd(0,1,[1,Nd]);

% Random positions of the impurities
XD = floor(sort(N*rand(1,Nd)));

% Construct the impurity potential
Vimp = zeros(1,N);

for ii = 1:Nd
    for jj = 1:N
        Vimp(jj) = Vimp(jj) ...
            + AA(ii).*exp(-abs(XD(ii)-jj)*as*0.1/lambda);
    end
end

% Set the disorder-potential strength
Vimp = Vimp.*V0;

end