function H = matrix_H_quasi_1Dnanowire(Nx,Ny,tx_bond,ty_bond,alpha_bond,alphay_bond,kinetic_diag,mu,Vscalar,Delta,h)
% Sparse BdG Hamiltonian for a strip. The longitudinal index varies fastest.
% Nambu basis [c_up,c_down,c_down^*,-c_up^*], Zeeman h*sigma_z.
% xi=kinetic_diag-mu+Vscalar; Vscalar=Vdis+Vstrain.
% The longitudinal and transverse Rashba terms use sigma_y and sigma_x, respectively.
% kinetic_diag includes the chosen constant transverse energy reference.
if numel(tx_bond)~=Nx-1 || numel(alpha_bond)~=Nx-1 || ...
   numel(ty_bond)~=Ny-1 || numel(alphay_bond)~=Ny-1
    error('Bond arrays must have Nx-1 or Ny-1 elements.');
end
if isscalar(mu), mu=mu*ones(Ny,Nx); end
if isscalar(Vscalar), Vscalar=Vscalar*ones(Ny,Nx); end
if ~isequal(size(kinetic_diag),[Ny,Nx]) || ~isequal(size(mu),[Ny,Nx]) || ~isequal(size(Vscalar),[Ny,Nx])
    error('kinetic_diag, mu and Vscalar must be Ny-by-Nx (mu/Vscalar may be scalar).');
end
if ~isreal(kinetic_diag) || ~isreal(mu) || ~isreal(Vscalar) || ~isreal(Delta) || ~isreal(h) || ...
   ~isreal(tx_bond) || ~isreal(ty_bond) || ~isreal(alpha_bond) || ~isreal(alphay_bond)
    error('This implementation assumes real parameters, with complex transverse SOC only.');
end
N=Nx*Ny;
xi=kinetic_diag-mu+Vscalar;
xi_vec=reshape(xi.',[],1); % x runs fastest
sz=[1 0;0 -1]; sx=[0 1;1 0]; syi=[0 1;-1 0];
tz=diag([1 1 -1 -1]);
Z=kron(eye(2),sz); D=kron(sx,eye(2));
H=kron(spdiags(xi_vec,0,N,N),sparse(tz))+kron(speye(N),sparse(h*Z+Delta*D));
% Build directed site-to-site matrices for each bond, then add H.c.
site=reshape(1:N,Nx,Ny);
if Nx>1
    ix=site(1:end-1,:); jx=site(2:end,:);
    tx=repmat(tx_bond(:),1,Ny); ax=repmat(alpha_bond(:),1,Ny);
    T=sparse(ix(:),jx(:),-tx(:),N,N);
    A=sparse(ix(:),jx(:), ax(:),N,N);
    B=kron(T,sparse(tz))+kron(A,sparse(kron(diag([1 -1]),syi)));
    H=H+B+B';
end
if Ny>1
    iy=site(:,1:end-1); jy=site(:,2:end);
    ty=repmat(ty_bond(:).',Nx,1); ay=repmat(alphay_bond(:).',Nx,1);
    T=sparse(iy(:),jy(:),-ty(:),N,N);
    A=sparse(iy(:),jy(:),-1i*ay(:),N,N);
    B=kron(T,sparse(tz))+kron(A,sparse(kron(diag([1 -1]),sx)));
    H=H+B+B';
end
if any(~isfinite(nonzeros(H))), error('Nonfinite Hamiltonian entry.'); end
herm_err=norm(H-H','fro')/max(1,norm(H,'fro'));
if herm_err>1e-12, error('Hamiltonian is not Hermitian: %.3e',herm_err); end
% C=(tau_y kron sigma_y) K in this basis.
C=kron(speye(N),sparse([0 0 0 -1;0 0 1 0;0 1 0 0;-1 0 0 0]));
ph_err=norm(C*conj(H)*C'+H,'fro')/max(1,norm(H,'fro'));
if ph_err>1e-12, error('BdG particle-hole symmetry error: %.3e',ph_err); end
end
