function out = diagnostics_quasi1D(vec,d,Nx,Ny,Delta,mp_phase_flag)
% Generalized PHS polarization: <psi|C|psi>, C=tau_y*sigma_y*K.
% The local complex amplitude is 2*conj(u_down*v_down - u_up*v_up).
% The numerator and density denominator use the same spectral weights.
% The left and right regions partition the strip along its length.
% The coherent sum in Eq. (51) depends on the eigenvector phases.
% The calculation also reports the lowest-state polarization, whose regional
% magnitudes and correlator are invariant under a global phase change.
if nargin<6, mp_phase_flag='largest_component'; end
d=d(:); N=Nx*Ny; M=numel(d);
if mod(M,2)~=0 || M<4 || size(vec,1)~=4*N || size(vec,2)~=M
    error('Expected an even, sorted particle-hole paired eigensystem.');
end
if any(diff(d)<0), error('Eigenvalues must be sorted.'); end
mid=M/2;
E1=max(0,d(mid+1)); E2=max(0,d(mid+2));
out.E1=E1; out.E2=E2; out.deltaE_pair=2*E1; out.xi=2*E2;
out.Esep=E2-E1;
if E1<1e-9*Delta
    warning('Numerically zero eigenvalue: individual eigenvectors in a degenerate zero-energy subspace may not be unique.');
end
switch lower(mp_phase_flag)
    case 'largest_component'
        [~,idx]=max(abs(vec),[],1);
        z=vec(sub2ind(size(vec),idx,1:M));
        vec=bsxfun(@times,vec,exp(-1i*angle(z)));
    case 'solver'
        % Retain the phases returned by the eigensolver.
    otherwise
        error('mp_phase_flag must be largest_component or solver.');
end
uup=vec(1:4:end,:); udo=vec(2:4:end,:);
vdo=vec(3:4:end,:); vup=vec(4:4:end,:);
% Local particle-hole expectation value in the specified Nambu basis.
p=2*conj(udo.*vdo-uup.*vup);
rho=abs(uup).^2+abs(udo).^2+abs(vdo).^2+abs(vup).^2;
% Gaussian with unit peak and width parameter Delta/25.
gw=Delta/25;
w=exp(-(d/gw).^2);
% Relative weights avoid a 0/0 solely from numerical underflow.
wr=exp(-max(0,(d.^2-min(d.^2))/gw^2));
mp=p*wr; den=rho*wr;
% Reshape site vectors to Ny-by-Nx arrays. The x index varies fastest.
map=@(a) reshape(a,Nx,Ny).';
% Construct the two component densities from positive-energy states.
% The sum includes at most the 100 lowest positive energies.
sel=mid+1:min(M,mid+100);
a1=uup(:,sel)-conj(vup(:,sel)); a2=udo(:,sel)+conj(vdo(:,sel));
b1=uup(:,sel)+conj(vup(:,sel)); b2=udo(:,sel)-conj(vdo(:,sel));
out.mjAA=map(2*(abs(a1).^2+abs(a2).^2)*w(sel));
out.mjBB=map(2*(abs(b1).^2+abs(b2).^2)*w(sel));
out.MjAA=sum(out.mjAA,1); out.MjBB=sum(out.mjBB,1);
out.PMX=map(real(p*w)); out.PMY=map(imag(p*w));
out.norm_density=map(rho*w);
out.max_gaussian_weight=max(w);
if out.max_gaussian_weight<1e-10
    warning('Negligible spectral weight at omega=0; interpret normalized MP with care.');
end
left=false(Nx,Ny); left(1:floor(Nx/2),:)=true; left=left(:);
right=~left;
out.norm_MP_L=regional(mp,den,left); out.norm_MP_R=regional(mp,den,right);
out.mod_MP_L=abs(out.norm_MP_L); out.mod_MP_R=abs(out.norm_MP_R);
out.correlator=out.norm_MP_L*conj(out.norm_MP_R);
out.MP_lowest_L=regional(p(:,mid+1),rho(:,mid+1),left);
out.MP_lowest_R=regional(p(:,mid+1),rho(:,mid+1),right);
out.correlator_lowest=out.MP_lowest_L*conj(out.MP_lowest_R);
out.mp_phase_flag=mp_phase_flag;
vals=abs([out.norm_MP_L,out.norm_MP_R,out.MP_lowest_L,out.MP_lowest_R]);
if any(vals(isfinite(vals))>1+1e-10), error('Normalized MP exceeds its mathematical bound.'); end
end
function P=regional(p,rho,mask)
D=sum(rho(mask));
if D<=1e-14*sum(rho), P=NaN; else, P=sum(p(mask))/D; end
end
