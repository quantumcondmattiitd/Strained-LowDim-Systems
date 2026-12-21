% Validate the strip model and diagnostics on a small lattice before running Fig. 13.
clc
clear
[~,tx,ty,a,D,~,~]=paramsetquasi1D(0);
nx=16; ny=5; mu=3*D; h=5.3333*D;
dmu=reshape(sin(1:nx*ny),nx,ny).';
modes={'fixed_onsite_artifact','band_shift_only','kinetic_soc_only','combined'};
profiles={'both','one'};
opts=struct();
old=original_reference(nx,ny,tx*ones(1,nx-1),ty*ones(1,ny-1),a*ones(1,nx-1),a*ones(1,ny-1),tx,mu,dmu,D,h);
for im=1:numel(modes)
    for ip=1:numel(profiles)
        mode=modes{im}; profile=profiles{ip};
        m=build_strain_model_quasi1D(nx,ny,tx,ty,a,a,0,0,profile,mode,opts,'legacy_center');
        H=makeH(m,nx,ny,mu,-dmu,D,h);
        assert(norm(H-old,'fro')/norm(old,'fro')<1e-13,'Unstrained model changed');
        m=build_strain_model_quasi1D(nx,ny,tx,ty,a,a,.025,.01,profile,mode,opts,'legacy_center');
        assert(abs(max(m.x.epsilon_site)-.025)<1e-14 && abs(max(m.y.epsilon_site)-.01)<1e-14);
        if strcmp(profile,'both')
            assert(max(abs(m.x.epsilon_site-fliplr(m.x.epsilon_site)))<1e-14);
            assert(max(abs(m.y.epsilon_site-fliplr(m.y.epsilon_site)))<1e-14);
        end
        H=makeH(m,nx,ny,mu,-dmu,D,h); % assembly verifies Hermiticity and PHS
        if strcmp(mode,'fixed_onsite_artifact')
            old_strained=original_reference(nx,ny,m.tx_bond,m.ty_bond,m.alpha_bond,m.alphay_bond,tx,mu,dmu,D,h);
            assert(norm(H-old_strained,'fro')/norm(H,'fro')<1e-13,'Artifact benchmark failed');
        end
        b=build_strain_model_quasi1D(nx,ny,tx,ty,a,a,.025,.01,profile,mode,opts,'band_bottom');
        HB=makeH(b,nx,ny,mu+2*ty,-dmu,D,h);
        assert(norm(H-HB,'fro')/norm(H,'fro')<1e-13,'Reference conversion failed');
        % Compare the single-chain limit with a direct block construction
        % including the longitudinal kinetic and scalar contributions.
        m1=build_strain_model_quasi1D(nx,1,tx,ty,a,a,.025,0,profile,mode,opts,'legacy_center');
        one=build_strain_model_1D(nx,tx,a,.025,profile,mode,opts);
        H1=makeH(m1,nx,1,mu,-dmu(1,:),D,h);
        ref=original_reference(nx,1,one.t_bond,[],one.alpha_bond,[],tx,mu,dmu(1,:),D,h);
        ref=ref+kron(spdiags(one.kinetic_diag(:)+one.Vstrain(:)-2*tx,0,nx,nx),sparse(diag([1 1 -1 -1])));
        assert(norm(H1-ref,'fro')/norm(H1,'fro')<1e-13,'1D limit failed');
    end
end
fprintf('PASS: all four modes and both profiles, unstrained equality, fixed-onsite artifact, reference conversion, single-chain limit, Hermiticity, PHS.\n');
[vec,d]=solve_low_energy_quasi1D(H,D,'full',24,1e-12);
full_out=diagnostics_quasi1D(vec,d,nx,ny,D,'largest_component');
[vec_s,d_s,info]=solve_low_energy_quasi1D(H,D,'sparse',24,1e-12);
sparse_out=diagnostics_quasi1D(vec_s,d_s,nx,ny,D,'largest_component');
assert(abs(full_out.E1-sparse_out.E1)<1e-7 && abs(full_out.E2-sparse_out.E2)<1e-7,'Sparse/full energy mismatch');
assert(max(abs([full_out.MP_lowest_L,full_out.MP_lowest_R]))<=1+1e-10,'MP bound failed');
assert(max(abs([sparse_out.norm_MP_L,sparse_out.norm_MP_R]))<=1+1e-10,'MP bound failed');
% Regional magnitudes and correlator of a single eigenstate are gauge invariant.
ph=exp(1i*(1:size(vec,2))*sqrt(2));
rot=diagnostics_quasi1D(bsxfun(@times,vec,ph),d,nx,ny,D,'solver');
assert(abs(rot.correlator_lowest-full_out.correlator_lowest)<1e-10,'MP correlator is not gauge invariant');
assert(norm((rot.mjAA+rot.mjBB)-(full_out.mjAA+full_out.mjBB),'fro')<1e-10,'Total density is not gauge invariant');
fprintf('PASS: sparse/full energies, normalized MP bound, single-state correlation and total density gauge invariance.\n');
fprintf('Sparse eigensolver residual %.3e meV\n',info.max_residual);
assert(isequal(size(disorderconfigquasi1dny5(15)),[5,400]));
fprintf('PASS: stored configuration 15 is 5-by-400.\n');

function H=makeH(m,nx,ny,mu,Vdis,D,h)
H=matrix_H_quasi_1Dnanowire(nx,ny,m.tx_bond,m.ty_bond,m.alpha_bond,m.alphay_bond,m.kinetic_diag,mu,Vdis+m.Vstrain,D,h);
end
function H=original_reference(nx,ny,tx,ty,ax,ay,t0,mu,dmu,D,h)
% Assemble onsite and bond blocks directly for an independent matrix check.
H=spalloc(4*nx*ny,4*nx*ny,50*nx*ny);
for y=1:ny
    for x=1:nx
        i=4*((y-1)*nx+x-1)+(1:4);
        V=dmu(y,x)-mu+(mu-2*t0)+mu;
        H(i,i)=diag([-V+h,-V-h,V+h,V-h])+D*[0 0 1 0;0 0 0 1;1 0 0 0;0 1 0 0];
        if x<nx
            j=i+4; t=tx(x); a=ax(x);
            B=[-t a 0 0;-a -t 0 0;0 0 t -a;0 0 a t]; H(i,j)=B; H(j,i)=B';
        end
        if y<ny
            j=i+4*nx; t=ty(y); a=ay(y);
            B=[-t -1i*a 0 0;-1i*a -t 0 0;0 0 t 1i*a;0 0 1i*a t]; H(i,j)=B; H(j,i)=B';
        end
    end
end
end
