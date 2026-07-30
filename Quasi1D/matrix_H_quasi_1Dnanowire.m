% work in Nambu basis [ci_u ci_d c*i_d -c*i_u]
% quasi-1D nanowire

function H = matrix_H_quasi_1Dnanowire(Nx, Ny,tx,ty,alpha,alphay,mu,Delta,h,Vimp,norm_tx)

%alphay = alpha;


H = zeros(4*Nx*Ny,4*Nx*Ny);
%mu = mu - 2*tx;
%V = Vimp+ mu;
mu_eff_x = mu - 2*norm_tx;
% mu_eff_y = mu - 2*ty;
mu_eff_y = mu - 0*ty;
[XX,YY] = meshgrid(mu_eff_x, mu_eff_y);

V = Vimp - mu + XX + YY;
%V = Vimp + XX + YY;
% First we define uncoupled chains
for ny = 1:Ny

    for nx = 1:Nx

        k=(nx-1)*4 + 1;
        k = k + 4*Nx*(ny-1);

        H(k,k) = -V(ny,nx)+h;
        H(k+1,k+1) = -V(ny,nx)-h;
        H(k+2,k+2) = V(ny,nx) + h;
        H(k+3,k+3) = V(ny,nx)-h;

        H(k,k+2) = Delta;
        H(k+1,k+3) = Delta;
        H(k+2,k) = Delta;
        H(k+3,k+1) = Delta;

        if nx<Nx



            H(k,k+4) = -tx(nx); %Added
            H(k,k+5) = alpha(nx); %Added
            H(k+1,k+4) = -alpha(nx); %Added
            H(k+1,k+5) = -tx(nx); %Added

            H(k+2,k+6) = tx(nx); %Added
            H(k+2,k+7) = -alpha(nx); %Added
            H(k+3,k+6) = alpha(nx); %Added
            H(k+3,k+7) = tx(nx); %Added

            H(k+4,k) = -tx(nx); %Added
            H(k+5,k) = alpha(nx); %Added
            H(k+4,k+1) = -alpha(nx); %Added
            H(k+5,k+1) = -tx(nx); %Added

            H(k+6,k+2) = tx(nx); %Added
            H(k+7,k+2) = -alpha(nx); %Added
            H(k+6,k+3) = alpha(nx); %Added
            H(k+7,k+3) = tx(nx); %Added


        end

    end
end

% now I couple chains  by hopping ty and SOC along y 

if Ny>1

    for ny = 1:Ny-1
        for nx = 1:Nx

            kini = (nx-1)*4 + 1 + 4*Nx*(ny-1);
            kfin = kini + 4*Nx;

            H(kini,kfin) = -ty(ny); %Added
            H(kini+1,kfin+1) = -ty(ny); %Added
            H(kini+2,kfin+2) = ty(ny); %Added
            H(kini+3,kfin+3) = ty(ny); %Added


            H(kfin,kini) = -ty(ny); %Added
            H(kfin+1,kini+1) = -ty(ny); %Added
            H(kfin+2,kini+2) = ty(ny); %Added
            H(kfin+3,kini+3) = ty(ny); %Added

            H(kini,kfin+1) = -1i*alphay(ny); %Added;
            H(kini+1,kfin) = -1i*alphay(ny); %Added;
            H(kini+2,kfin+3) = 1i*alphay(ny); %Added;
            H(kini+3,kfin+2) = 1i*alphay(ny); %Added;

            H(kfin+1,kini) = 1i*alphay(ny); %Added;
            H(kfin,kini+1) = 1i*alphay(ny); %Added;
            H(kfin+3,kini+2) = -1i*alphay(ny); %Added;
            H(kfin+2,kini+3) = -1i*alphay(ny); %Added;


        end

    end




end

end