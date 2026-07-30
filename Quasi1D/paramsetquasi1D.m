function [as, tx, ty, alpha, Delta, Nx, Ny] = paramsetquasi1D(n)

hbar = 6.58211899*10^(-16); % h/2 pi  in eV s
m0=9.10938215*10^(-31); % mass of electron in kg
e0=1.602176487*10^(-19); % electronic charge
etam=hbar^2 * e0*10^(20)/m0; % hbar^2/m0 in eV A^2

% paramset 0
if n==0
    as=50.0; % unit cell in A
    ms=0.03; % effective mass in units of m0
    tx=1000*etam/(2*as^2*ms); % hopping in meV along x 
    alpha=250.0/as; % Rashba coupling in meV
    Delta=0.3; % induced gap in meV
    Nx = 400; % number of sites
    Ny = 5; % number of sites in y-direction
    ty = tx;
elseif n==1
    as=50.0; % unit cell in A
    ms=0.03; % effective mass in units of m0
    tx=1000*etam/(2*as^2*ms); % hopping in meV along x 
    alpha=250.0/as; % Rashba coupling in meV
    Delta=0.6; % induced gap in meV
    Nx = 100; % number of sites 
    ty = tx;
end

end