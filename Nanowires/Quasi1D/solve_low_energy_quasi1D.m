function [vec,d,info] = solve_low_energy_quasi1D(H,Delta,solver_flag,num_eigs,tail_tol)
% Compute and sort eigenpairs near zero energy. The sparse option
% limits memory use for the 8000-by-8000 strip Hamiltonian.
% The Gaussian tail is checked relative to its largest retained weight.
% The solver checks residuals and particle-hole pairing before returning.
if nargin<5, tail_tol=1e-12; end
n=size(H,1); gw=Delta/25;
if ~any(strcmpi(solver_flag,{'full','sparse'})), error('solver_flag must be sparse or full.'); end
if ~isscalar(num_eigs) || ~isfinite(num_eigs) || num_eigs<4 || num_eigs~=floor(num_eigs), error('num_eigs must be an integer >=4.'); end
if ~isscalar(Delta) || Delta<=0 || ~isfinite(Delta), error('Delta must be positive.'); end
if strcmpi(solver_flag,'full') || n<=max(40,num_eigs+2)
    [vec,D]=eig(full(H)); d=real(diag(D));
    [d,idx]=sort(d,'ascend'); vec=vec(:,idx);
    info.method='full'; info.tail_relative=0; info.flag=0;
elseif strcmpi(solver_flag,'sparse')
    k=min(n-2,max(8,2*ceil(num_eigs/2)));
    while true
        opts.tol=1e-11; opts.maxit=2000; opts.p=min(n,max(2*k+8,40));
        % Fixed starting vector, without altering the disorder RNG state.
        j=(1:n).'; opts.v0=sin(j*sqrt(2))+cos(j*sqrt(3));
        if ~isreal(H), opts.v0=opts.v0+1i*sin(j*sqrt(5)); end
        opts.v0=opts.v0/norm(opts.v0);
        ok=false;
        for shift=[0,1e-7*Delta,-1e-7*Delta]
            try
                [v,D,flag]=eigs(H,k,shift,opts);
                ee=diag(D);
                if flag~=0 || any(~isfinite(ee)) || max(abs(imag(ee)))>1e-8*Delta, continue; end
                [dd,idx]=sort(real(ee),'ascend'); vv=v(:,idx);
                res=max(sqrt(sum(abs(H*vv-bsxfun(@times,vv,dd.')).^2,1)));
                if res>1e-6*Delta, continue; end
                if max(abs(dd+flipud(dd)))>1e-6*Delta, continue; end
                ok=true; vec=vv; d=dd; break
            catch ME
                last_message=ME.message; %#ok<NASGU>
            end
        end
        if ~ok, error('Sparse eigensolver did not yield converged +/- pairs. Increase num_eigs or use full for a smaller benchmark.'); end
        edge=min(abs(d(1)),abs(d(end)));
        nearest=min(abs(d));
        % Relative omitted-state weight bound per state, not an absolute
        % error guarantee on a regional ratio with vanishing denominator.
        tail=exp(-max(0,edge^2-nearest^2)/gw^2);
        if tail<=tail_tol
            info.method='sparse'; info.tail_relative=tail; info.flag=flag; break
        end
        if k>=min(512,n-2)
            error('Gaussian window not converged. Use full diagonalization or revise numerical settings.');
        end
        k=min([2*k,512,n-2]);
    end
else
    error('solver_flag must be sparse or full.');
end
info.n_eigs=numel(d);
info.max_residual=max(sqrt(sum(abs(H*vec-bsxfun(@times,vec,d.')).^2,1)));
info.ph_pair_error=max(abs(d+flipud(d)));
if info.ph_pair_error>1e-6*Delta || info.max_residual>1e-6*Delta
    error('Eigensystem failed particle-hole pairing or residual check.');
end
end
