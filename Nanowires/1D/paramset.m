function [as, ts, alpha, Delta, Nx] = paramset(n)
% PARAMSET  Parameters for the effective 1D nanowire model.
%
% Parameter set 0 describes the one-dimensional wire.
% In particular, a = 5 nm and t ~= 50.8 meV are the effective-lattice
% parameters used in the low-energy nanowire model (see, e.g.,
% Phys. Rev. B 105, 205122 (2022)).  This effective lattice is not the
% microscopic atomic lattice of InAs/InSb.

hbar = 6.58211899*10^(-16);      % hbar in eV s
m0   = 9.10938215*10^(-31);      % free-electron mass in kg
e0   = 1.602176487*10^(-19);     % elementary charge in C
etam = hbar^2 * e0 * 10^(20) / m0; % hbar^2/m0 in eV A^2

if n == 0
    as    = 50.0;                 % effective-lattice spacing in Angstrom = 5 nm
    ms    = 0.03;                 % effective mass in units of m0
    ts    = 1000*etam/(2*as^2*ms);% effective hopping/kinetic scale in meV
    alpha = 250.0/as;             % Rashba bond amplitude in meV.
    Delta = 0.3;                  % induced superconducting gap in meV
    Nx    = 400;                  % number of effective-lattice sites
else
    error('paramset:UnknownSet','Only parameter set n=0 is defined.');
end
end
