function H = matrix_H_1Dnanowire(N,t_bond,alpha_bond,kinetic_diag,mu,Vscalar,Delta,h)
% MATRIX_H_1DNANOWIRE  Assemble the open-chain BdG Hamiltonian.
%
% Nambu basis at each site:
%   [c_up, c_down, c_down^*, -c_up^*]
%
% KINETIC AND SCALAR POTENTIAL CONVENTIONS
% ---------------------------------
% The electron block contains h*sigma_z. Energies are in meV.
% An open wire has N sites and N-1 internal bonds.
% The uniform kinetic diagonal is 2*t0. For spatially varying hopping,
% the onsite kinetic energy and scalar potential are supplied separately.
%   (i)  t_bond        : hopping on each internal bond,
%   (ii) kinetic_diag  : onsite kinetic contribution,
%   (iii)Vscalar       : explicit scalar potential (disorder + strain band edge).
%
% The normal electron onsite energy is
%   xi_i = kinetic_diag(i) - mu(i) + Vscalar(i).
% The hole block carries the opposite xi_i, preserving BdG structure.

    if numel(t_bond) ~= N-1
        error('t_bond must contain N-1 values.');
    end
    if numel(alpha_bond) ~= N-1
        error('alpha_bond must contain N-1 values.');
    end
    if numel(kinetic_diag) ~= N
        error('kinetic_diag must contain N values.');
    end

    if isscalar(mu)
        mu = mu .* ones(1,N);
    end
    if isscalar(Vscalar)
        Vscalar = Vscalar .* ones(1,N);
    end
    if numel(mu) ~= N || numel(Vscalar) ~= N
        error('mu and Vscalar must be scalar or length N.');
    end

    H = zeros(4*N,4*N);

    for ii = 1:N
        k = (ii-1)*4 + 1;
        xi = kinetic_diag(ii) - mu(ii) + Vscalar(ii);

        % Onsite normal + Zeeman terms
        H(k,k)       =  xi + h;
        H(k+1,k+1)   =  xi - h;
        H(k+2,k+2)   = -xi + h;
        H(k+3,k+3)   = -xi - h;

        % Onsite spin-singlet pairing.
        H(k,k+2)     = Delta;
        H(k+1,k+3)   = Delta;
        H(k+2,k)     = Delta;
        H(k+3,k+1)   = Delta;

        if ii < N
            tb = t_bond(ii);
            ab = alpha_bond(ii);

            % Electron block: hopping + Rashba on bond (ii,ii+1)
            H(k,k+4)       = -tb;
            H(k,k+5)       =  ab;
            H(k+1,k+4)     = -ab;
            H(k+1,k+5)     = -tb;

            % Hole block
            H(k+2,k+6)     =  tb;
            H(k+2,k+7)     = -ab;
            H(k+3,k+6)     =  ab;
            H(k+3,k+7)     =  tb;

            % Hermitian-conjugate bond terms
            H(k+4,k)       = -tb;
            H(k+5,k)       =  ab;
            H(k+4,k+1)     = -ab;
            H(k+5,k+1)     = -tb;

            H(k+6,k+2)     =  tb;
            H(k+7,k+2)     = -ab;
            H(k+6,k+3)     =  ab;
            H(k+7,k+3)     =  tb;
        end
    end

    % Safety check: the BdG matrix must be Hermitian.
    herm_err = norm(H-H','fro') / max(1,norm(H,'fro'));
    if herm_err > 1e-12
        warning('matrix_H_1Dnanowire:Hermiticity', ...
                'Relative Hermiticity error = %.3e', herm_err);
    end
end
