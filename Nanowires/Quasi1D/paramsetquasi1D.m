function [as,tx,ty,alpha,Delta,Nx,Ny] = paramsetquasi1D(n)
% Parameter set 0 specifies the strip in Fig. 13. Energies are in meV.
hbar=6.58211899e-16; m0=9.10938215e-31; e0=1.602176487e-19;
etam=hbar^2*e0*1e20/m0;
as=50; ms=0.03; tx=1000*etam/(2*as^2*ms); ty=tx; alpha=250/as;
switch n
    case 0, Delta=0.3; Nx=400; Ny=5;
    case 1, Delta=0.6; Nx=100; Ny=5; % Alternative geometry for finite-size calculations.
    otherwise, error('Unknown parameter set. Use 0 or 1.');
end
end
