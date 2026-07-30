clc
clear

% =========================================================================
% README
% =========================================================================
% 1) This code calculates and plots the spatial profiles of the Majorana
%    components.
%
% 2) The 1D-chain simulation consists of one main MATLAB script,
%    'Quasi1Dwire_Wavefunction.m', and the following four supporting function
%    files:
%
%       (i)   'paramsetquasi1D.m'
%       (ii)  'matrix_H_quasi_1Dnanowire.m'
%       (iii) 'disorderconfigquasi1dny5.m'
%       (iv)  'VIMP_generate.m'
%
% 3) The function 'paramsetquasi1D.m' defines the model parameters, together with
%    their numerical values and physical units. The physical quantity
%    corresponding to each parameter is described in the comments within
%    the file.
%
% 4) The function 'matrix_H_quasi_1Dnanowire.m' constructs the Bogoliubov-de
%    Gennes Hamiltonian matrix for the one-dimensional nanowire system
%    studied in the manuscript.
%
% 5) The function 'disorderconfigquasi1dny5.m' contains fifteen independently generated
%    random-disorder configurations. Disorder configuration No. 15 is used
%    for the results presented in the manuscript.
%
% 6) 'VIMP_generate.m' generates a new random disorder configuration.
%
% 6) The main script is organized into the following seven sections:
%
%    Section 1: Load the model parameters from 'paramsetquasi1D.m' and specify the
%               numerical values of the varying parameters: chemical
%               potential (mu), Zeeman field (h), and strain (str0_x).
%
%    Section 2: Select the strain profile using a flag. The available
%               options are an asymmetric/linear strain profile applied from one
%               end or a symmetric strain profile applied from both ends.
%
%    Section 3: Select, using a flag, either a clean system with zero
%               impurity potential or a disordered system with a random
%               previously stored impurity potential or generates a new random
%               disorder configuration
%
%    Section 4: Construct the Hamiltonian matrix by calling
%               'matrix_H_quasi_1Dnanowire.m' with the specified input parameters
%               and perform exact diagonalization.
%
%    Section 5: Extract the Majorana components from the eigenvectors of the
%               Hamiltonian.
%
%    Section 6: Calculate the Majorana polarization.
%
%    Section 7: Plot the spatial profiles of the two Majorana components.
%         
% =========================================================================
%% Section 1: Input parameters
[as, tx, ty, alpha, delta, Nx, Ny] = paramsetquasi1D(0);
mu=3*delta;
hc = sqrt(mu^2 + delta^2); % critical magnetic field.
h = 5.3333*delta;
norm_tx=tx;
N=Nx*Ny;
alpha0 = alpha;
str0_x = 0e-5;             % ε_0 parameter in x direction from the manuscript

% The system contains only 5 coupled chains along the y-direction.
% Strain along y does not appreciably affect the Majorana modes;
% therefore, all results presented in the manuscript use zero y-direction strain.
str0_y = 0e-5;
%% Section 2: Select strain profile
% Strain Code Section Starts------------------------------------------------
% Select strain profile:
%   'one'  or 'linear'     -> asymmetric linear strain
%   'both' or 'symmetric'  -> symmetric strain from both ends
strain_flag = 'symmetric';

% X-DIRECTION STRAIN=========================================================

switch lower(strain_flag)

    case {'one', 'linear'}

        % One side strain section starts
        str_x = str0_x*linspace(1,Nx,Nx); % strain parameter
        tx = tx.*(1-str_x);
        alpha = alpha0.*(1-str_x);
        % One side strain section ends
    case {'both', 'symmetric'}

        % Tension at both ends section starts--------------------------------
        %X-DIRECTION
        str_left_x = str0_x * linspace(Nx/2, 1,   Nx/2)';
        str_right_x = str0_x * linspace(2,   Nx/2, Nx/2)';

        % Build full profile once
        str_x = [str_left_x; str_right_x];
        tx = tx.*(1-str_x);
        alpha = alpha0.*(1-str_x);
        % Tension at both ends section ends----------------------------------


    otherwise
        error(['Invalid strain_flag. Use ''one''/''linear'' ', ...
            'or ''both''/''symmetric''.']);

end


% Y-DIRECTION STRAIN=========================================================


switch lower(strain_flag)

    case {'one', 'linear'}

        % One side tension section starts
        str_y = str0_y*linspace(1,Ny,Ny);
        ty = ty.*(1-str_y);
        alphay = alpha0.*(1-str_y);
        % One side tension section ends------------------------------------


    case {'both', 'symmetric'}

        % Tension at both ends section starts------------------------------
        %Y-DIRECTION
        str_up_y = str0_y * linspace(floor(Ny/2), 1, floor(Ny/2))';

        str_down_y = str0_y * linspace(1, floor(Ny/2), floor(Ny/2))';

        % Build full profile once
        str_y = [str_up_y; 0; str_down_y];

        ty = ty.*(1-str_y);
        alphay = alpha0.*(1-str_y);
        % Tension at both ends section ends--------------------------------


    otherwise
        error(['Invalid strain_flag. Use ''one''/''linear'' ', ...
            'or ''both''/''symmetric''.']);

end


% Strain Code Section Ends--------------------------------------------------

%% Section 3: Select disorder configuration
% Options:
%   'clean'      -> Clean system (no disorder)
%   'disordered' -> Stored disorder configuration
%   'generated'  -> Generate a new random disorder configuration

disorder_flag = 'disordered';

switch lower(disorder_flag)

    case 'clean'
        % Clean system
        Vimp = zeros(Ny,Nx);

    case 'disordered'
        % Use stored disorder configuration
        Vimp = disorderconfigquasi1dny5(15); %In manuscript disorder configuration no.15 has been used.

    case 'generated'
        % Set your parameters
        V0 = 2.0;       % in meV
        lambda = 10;    % in nanometers
        impdens = 0.05; % impurities per lattice site
        seed = 1;       % change this number to get a different random configuration

        % Generate the disorder
        Vimp = VIMP_generate(Nx, Ny, as, V0, lambda, impdens, seed);

    otherwise
        error('disorder_flag must be ''clean'' or ''disordered''.')

end


tic
%% Section 4: Bogoliubov-de Gennes Hamiltonian matrix
H = matrix_H_quasi_1Dnanowire(Nx, Ny,tx,ty,alpha,alphay,mu,delta,h,Vimp,norm_tx);

[vec,val] = eig(H);
d = diag(val);

%% Section 5: Extracting the Majorana component
gw = delta/25;          % Gaussian width to sum MP etc
gauss=zeros(1,length(d));
omg = 0;                % energy at which to evaluate MP
for ii = 1:length(d)
    gauss(ii)=exp(-(omg-d(ii)).*(omg-d(ii))./(gw)^2);       
end
toc

% Extracting the wavefunction components at each site
% first index is energy index
% second is y index
% third is x index

uup=zeros(4*Nx*Ny,Ny,Nx);
udo=uup;vup=uup;vdo=uup;

for jj = 1:length(d)
    for ny = 1:Ny
        for nx = 1:Nx
            ii=(nx-1)*4 +1 + 4*Nx*(ny-1);
            uup(jj,ny,nx)=vec(ii,jj);
            udo(jj,ny,nx)=vec(ii+1,jj);
            vdo(jj,ny,nx)=vec(ii+2,jj);
            vup(jj,ny,nx)=vec(ii+3,jj);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Extracting the  Majorana components to plot wavefunctions
% Defining Majorana components for
% the wavefunction for lowest positive energies

numstates = 100;

mA=zeros(1,4);
mjA=zeros(numstates,Ny,Nx);
mjAA=zeros(Ny,Nx);

mB=zeros(1,4);
mjB=zeros(numstates,Ny,Nx);
mjBB=zeros(Ny,Nx);

F = zeros(numstates,4*Ny*Nx);


MjAA=zeros(1,Nx);

MjBB=zeros(1,Nx);

for nm = 1:numstates

    indx = length(d)/2+nm;

    F(nm,:) = vec(:,indx);

    for ny = 1:Ny
        for nx=1:Nx
            k = (nx-1)*4 +1 + 4*Nx*(ny-1);
            mA(1) = F(nm,k) - ctranspose(F(nm,k+3));
            mA(2) = F(nm,k+1) + ctranspose(F(nm,k+2));
            mA(3) = ctranspose(mA(1));
            mA(4) = ctranspose(mA(2));
            mjA(nm,ny,nx) = abs(mA(1))^2 + abs(mA(2))^2 + abs(mA(3))^2 + abs(mA(4))^2;
        end
    end

    for ny = 1:Ny
        for nx=1:Nx
            k = (nx-1)*4 +1 + 4*Nx*(ny-1);
            mB(1) = F(nm,k) + ctranspose(F(nm,k+3));
            mB(2) = F(nm,k+1) - ctranspose(F(nm,k+2));
            mB(3) = ctranspose(mB(1));
            mB(4) = ctranspose(mB(2));
            mjB(nm,ny,nx) = abs(mB(1))^2 + abs(mB(2))^2 + abs(mB(3))^2 + abs(mB(4))^2;
        end
    end



    for ny = 1:Ny
        for nx=1:Nx
            mjAA(ny,nx) = mjAA(ny,nx)+mjA(nm,ny,nx).*gauss(indx);
            mjBB(ny,nx) = mjBB(ny,nx)+mjB(nm,ny,nx).*gauss(indx);
        end
    end

end

% add up probabilities along the y-axis
for ny = 1:Ny
    for nx=1:Nx
        MjAA(nx) = MjAA(nx)+mjAA(ny,nx);
        MjBB(nx) = MjBB(nx)+mjBB(ny,nx);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Section 6: Majorana polarization calculation (General particle–hole definition)
% Extracting the wavefunction components at each site
% Calculation of Majorana polarization
% first index is energy index
% second is y index
% third is x index
 
uup=zeros(4*Nx*Ny,Ny,Nx);
udo=uup;vup=uup;vdo=uup;

for jj = 1:length(d)
    for ny = 1:Ny
        for nx = 1:Nx
            ii=(nx-1)*4 +1 + 4*Nx*(ny-1);
            uup(jj,ny,nx)=vec(ii,jj);
            udo(jj,ny,nx)=vec(ii+1,jj);
            vdo(jj,ny,nx)=vec(ii+2,jj);
            vup(jj,ny,nx)=vec(ii+3,jj);
        end
    end
end

PMX = zeros(Ny,Nx);
PMY = PMX;
norm = PMX;
 
for ny = 1:Ny
    for nx = 1:Nx

        for ii = 1:length(d)

            PMX(ny,nx)=PMX(ny,nx)+gauss(ii).*...
                2.* real(udo(ii,ny,nx).*(vdo(ii,ny,nx))- uup(ii,ny,nx).*(vup(ii,ny,nx)));

            PMY(ny,nx)=PMY(ny,nx)+gauss(ii).*...
                2.* imag(udo(ii,ny,nx).*(vdo(ii,ny,nx))- uup(ii,ny,nx).*(vup(ii,ny,nx)));

            norm(ny,nx)=norm(ny,nx)+gauss(ii).*...
                (udo(ii,ny,nx).*conj(udo(ii,ny,nx)) + vdo(ii,ny,nx).*conj(vdo(ii,ny,nx)) + ...
                uup(ii,ny,nx).*conj(uup(ii,ny,nx)) + vup(ii,ny,nx).*conj(vup(ii,ny,nx)));
        end
    end
end

MPX_L=0;
MPX_R=0;
MPY_L=0;
MPY_R=0;
Norm_L=0;
Norm_R=0;

for ny = 1:Ny
    MPX_L = MPX_L+ sum(PMX(ny,1:Nx/2));
    MPX_R = MPX_R+ sum(PMX(ny,Nx/2+1:Nx));
    MPY_L = MPY_L+ sum(PMY(ny,1:Nx/2));
    MPY_R= MPY_R+ sum(PMY(ny,Nx/2+1:Nx));
    Norm_L= Norm_L + sum(norm(ny,1:Nx/2));
    Norm_R = Norm_R + sum(norm(ny,Nx/2+1:Nx));
end
toc

MPX_L
MPX_R
MPY_L
MPY_R
Norm_L
Norm_R


MPX_L/Norm_L
MPY_L/Norm_L

MPX_R/Norm_R
MPY_R/Norm_R

norm_MPX_L = MPX_L/Norm_L
norm_MPY_L = MPY_L/Norm_L

norm_MPX_R = MPX_R/Norm_R
norm_MPY_R = MPY_R/Norm_R

norm_MP_L = norm_MPX_L + 1j*norm_MPY_L;
norm_MP_R = norm_MPX_R + 1j*norm_MPY_R;
mod_MP_L = abs(norm_MP_L)
mod_MP_R = abs(norm_MP_R)
Left_Pol = norm_MPX_L*conj(norm_MPY_L);
Right_Pol = norm_MPX_R*conj(norm_MPY_R);


clear udo uup vdo vup val vec

%% Section 7: Plot the wavefunction
e = log10(str0_x);          % ONE output only
expn = floor(e);            % exponent
mant = str0_x / 10^expn;    % mantissa
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot the Majorana probabilities in x-y plane

figure;
pcolor(mjAA+mjBB);
hold on
colormap hot
shading interp
x0=100;
y0=1000;
width=2000;
height=100;
set(gcf,'position',[x0,y0,width,height])
set(gca,'XTick',[])
set(gca,'YTick',[])
if str0_x == 0
    title(['$\mu = ', num2str(round(mu/delta,2)), ...
        '\Delta,\;  h = ', num2str(round(h/delta,2)), ...
        '\Delta, \; \epsilon_0 = 0', ...
        ',\; \delta E=', num2str(round((d(2*N+1)-d(2*N))./delta,3)),...
        '\Delta,\; \xi=', num2str(round((d(2*N+2)-d(2*N-1))./delta,3)),...
        '\Delta, \; |\mathcal{P}^l| = ', num2str(round(mod_MP_L,2)), ...
        ', \; |\mathcal{P}^r| = ', num2str(round(mod_MP_R,2)), ...
        ', \; \mathcal{P}_l \mathcal{P}_r^* = ', num2str(round(real(norm_MP_L * conj(norm_MP_R)),2)), '$'], ...
        'Interpreter', 'latex');
else
    title(['$\mu = ', num2str(round(mu/delta,2)), ...
        '\Delta,\;  h = ', num2str(round(h/delta,2)), ...
        '\Delta, \; \epsilon_0 = ', num2str(mant), '\times 10^{', num2str(expn), '}', ...
        ',\; \delta E=', num2str(round((d(2*N+1)-d(2*N))./delta,3)),...
        '\Delta,\; \xi=', num2str(round((d(2*N+2)-d(2*N-1))./delta,3)),...
        '\Delta, \; |\mathcal{P}^l| = ', num2str(round(mod_MP_L,2)), ...
        ', \; |\mathcal{P}^r| = ', num2str(round(mod_MP_R,2)), ...
        ', \; \mathcal{P}_l \mathcal{P}_r^* = ', num2str(round(real(norm_MP_L * conj(norm_MP_R)),2)), '$'], ...
        'Interpreter', 'latex');
end
ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
xlabel('$x/L$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
set(gca, 'LineWidth', 3, 'FontSize', 15, 'FontWeight', 'bold','FontName','Times New Roman');

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot disorder
figure;
pcolor(Vimp./delta);
hold on
colormap hot
shading interp
x0=100;
y0=1000;
width=2000;
height=100;
set(gcf,'position',[x0,y0,width,height])
set(gca,'XTick',[])
set(gca,'YTick',[])
set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');

%%

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Plot the Majorana probabilities (added along y)

% figure
% a1=area((1:Nx)./Nx,MjAA,'FaceColor','red','LineStyle','none');
% hold on
% a2=area((1:Nx)./Nx,MjBB,'FaceColor','blue','LineStyle','none');
% a1.FaceAlpha = 0.5;
% a2.FaceAlpha = 0.5;
%
% set(gca,'ytick',[])
%
% xlabel('$x/L$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
% ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
%
% set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');



%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Plot the Majorana polarization in x-y plane
%
% figure;
% pcolor(PMX);
% hold on
% colormap hot
% shading interp
% x0=100;
% y0=1000;
% width=2000;
% height=100;
% set(gcf,'position',[x0,y0,width,height])
% set(gca,'XTick',[])
% set(gca,'YTick',[])
%
% set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');

%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Plot the Majorana polarization in x-y plane
%
% figure;
% pcolor(PMY);
% hold on
% colormap hot
% shading interp
% x0=100;
% y0=1000;
% width=2000;
% height=100;
% set(gcf,'position',[x0,y0,width,height])
% set(gca,'XTick',[])
% set(gca,'YTick',[])
%
% %xlabel('$x/L$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
% %ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
%
% set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');

