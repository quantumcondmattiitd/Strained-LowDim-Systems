clc
clear
% =========================================================================
% README
% =========================================================================
% 1) This code calculates and plots the spatial profiles of the Majorana
%    components.
%
% 2) The 1D-chain simulation consists of one main MATLAB script,
%    'Wavefunction_plot.m', and the following four supporting function
%    files:
%
%       (i)   'paramset.m'
%       (ii)  'matrix_H_1Dnanowire.m'
%       (iii) 'VIMP_stored.m'
%       (iv)  'VIMP_generate.m'
%
% 3) The function 'paramset.m' defines the model parameters, together with
%    their numerical values and physical units. The physical quantity
%    corresponding to each parameter is described in the comments within
%    the file.
%
% 4) The function 'matrix_H_1Dnanowire.m' constructs the Bogoliubov-de
%    Gennes Hamiltonian matrix for the one-dimensional nanowire system
%    studied in the manuscript.
%
% 5) The function 'VIMP_stored.m' contains seven independently generated
%    random-disorder configurations. Disorder configuration No. 4 is used
%    for the results presented in the manuscript.
% 
% 6) 'VIMP_generate.m' generates a new random disorder configuration.
%
% 6) The main script is organized into the following seven sections:
%
%    Section 1: Load the model parameters from 'paramset.m' and specify the
%               numerical values of the varying parameters: chemical
%               potential (mu), Zeeman field (h), and strain (str_0).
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
%
%    Section 4: Construct the Hamiltonian matrix by calling
%               'matrix_H_1Dnanowire.m' with the specified input parameters
%               and perform exact diagonalization.
%
%    Section 5: Extract the Majorana components from the eigenvectors of the
%               Hamiltonian.
%
%    Section 6: Calculate the Majorana polarization.
%
%    Section 7: Plot the spatial profiles of the two Majorana components,
%               chi_A and chi_B.
% =========================================================================


%% Section 1: Input parameters
[as, t0, alpha0, delta, N] = paramset(0);
mu = 3.3333*delta;                  % chemical potential mu = 1 or 3.3333*delta fixed throughout our study.
hc = sqrt(mu^2 + delta^2);          % critical magnetic field.
h = 4*delta;                        % Zeeman field
str0 = 0e-5;                        % ε_0 parameter from the manuscript
   
%% Section 2: Select strain profile
% Options:
%   'one'  or 'linear'     -> asymmetric linear strain/strain from one end
%   'both' or 'symmetric'  -> symmetric strain/strain from both ends

flag = 'both';

switch lower(flag)

    case {'one', 'linear'}
        % Asymmetric linear strain (one-side tension)
        str = str0 * linspace(1,N,N); % strain parameter

    case {'both', 'symmetric'}
        % Symmetric strain (tension from both ends)
        str_left  = str0 * linspace(N/2,1,N/2);
        str_right = str0 * linspace(2,N/2,N/2);
        str = [str_left, str_right]; % strain parameter

    otherwise
        error('Invalid strain flag. Use one/linear or both/symmetric.')

end

% renormalization of the nearest-neighbor hopping (t) amplitude and Rashba
% spin–orbit coupling (alpha)
t = t0.*(1-str);
alpha = alpha0.*(1-str);

%% Section 3: Select disorder configuration

L = as*N; % length of chain in Angstroms

% Options:
%   'clean'      -> Clean system with no disorder
%   'stored'     -> Use a previously stored disorder configuration
%   'generated'  -> Generate a new random disorder configuration

disorder_flag = 'clean';

switch lower(disorder_flag)

    case 'clean'
        % Clean system
        Vimp = VIMP_stored(0);

    case 'stored'
        % Use a previously stored disorder configuration
        disorder_configuration = 4;

        Vimp = VIMP_stored(disorder_configuration);

        % Disorder configuration No. 4 is used for the results presented
        % in the manuscript.

    case 'generated'
        % Parameters for generating a new disorder configuration
    V0     = 2.0;  % Disorder-potential strength in meV
    lambda = 10;   % Decay length in nanometers
    nd     = 30;   % Impurity density per micrometer
    seed   = 1;    % Random-number seed

    Vimp = VIMP_generate(N, as, V0, lambda, nd, seed);

    otherwise
        error(['Invalid disorder_flag. Select ''clean'', ''stored'', ', ...
               'or ''generated''.']);

end

%% Section 4: Bogoliubov-de Gennes Hamiltonian matrix
H = matrix_H_1Dnanowire(N,t,t0,alpha,mu+Vimp,delta,h);
[vec,val] = eig(H);
d = diag(val);

%% Section 5: Extracting the Majorana component

F(1,:) = vec(:,2*N+1);
F(2,:) = vec(:,2*N);

wf=zeros(2,N);
for j = 1:2
    for n=1:N
        k = (n-1)*4 + 1;
        wf(j,n) = F(j,k) + F(j,k+1) + F(j,k+2) + F(j,k+3);

    end
end

% Majorana component A
mA=zeros(N,4);
mjA=zeros(1,N);
for n=1:N
    k = (n-1)*4 + 1;
    mA(n,1) = F(1,k) - ctranspose(F(1,k+3));
    mA(n,2) = F(1,k+1) + ctranspose(F(1,k+2));
    mA(n,3) = ctranspose(mA(n,1));
    mA(n,4) = ctranspose(mA(n,2));
    mjA(n) = abs(mA(n,1))^2 + abs(mA(n,2))^2 + abs(mA(n,3))^2 + abs(mA(n,4))^2;
end

% Majorana component B
mB=zeros(N,4);
mjB=zeros(1,N);
for n=1:N
    k = (n-1)*4 + 1;
    mB(n,1) = F(1,k) + ctranspose(F(1,k+3));
    mB(n,2) = F(1,k+1) - ctranspose(F(1,k+2));
    mB(n,3) = ctranspose(mB(n,1));
    mB(n,4) = ctranspose(mB(n,2));
    mjB(n) = abs(mB(n,1))^2 + abs(mB(n,2))^2 + abs(mB(n,3))^2 + abs(mB(n,4))^2;
end


%% Section 6: Majorana polarization calculation (Chiral-symmetric systems definition)
PMR=zeros(1,N);
PMI=PMR;
PMX=PMR;PMY=PMR;
norm=PMR;
omg = 0;

% The wavefunction is of the type (u_up, u_down, v_down, v_up)

sites = N/2;
% the number of sites to sum over
% extracting the wavefunction components at each site
% first index is energy index and second is site index
uup=zeros(4*N,N);udo=uup;vup=uup;vdo=uup;
for jj = 1:4*N
    for nn = 1:N
        ii=(nn-1)*4 +1;
        uup(jj,nn)=vec(ii,jj);
        udo(jj,nn)=vec(ii+1,jj);
        vdo(jj,nn)=vec(ii+2,jj);
        vup(jj,nn)=vec(ii+3,jj);
    end
end

gauss=zeros(1,4*N);
for ii = 1:4*N
    gauss(ii)=exp(-(omg-d(ii)).*(omg-d(ii))./(delta/25)^2); % Dirac delta function approximated by a Gaussian
end


for nn = 1:N

    for ii = 1:4*N

        PMX(nn)=PMX(nn)+gauss(ii).*...
            2.* real(udo(ii,nn).*conj(vdo(ii,nn))- uup(ii,nn).*conj(vup(ii,nn))); % Equation no. 32 from the manuscript.

    end
end

MPx_L=sum(PMX(1,1:sites)); % Equation no. 33 from the manuscript.
MPx_R=sum(PMX(1,N-sites+1:N));

%% Section 7: Plot the wavefunction
e = log10(str0);          
expn = floor(e);          
mant = str0 / 10^expn;

figure
a1=area((1:N)./N,mjA,'FaceColor','red','LineStyle','none');
hold on
a2=area((1:N)./N,mjB,'FaceColor','blue','LineStyle','none');
a1.FaceAlpha = 0.5;
a2.FaceAlpha = 0.5;

set(gca,'ytick',[])

xlabel('$x/L$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
ylabel('$|\psi|^2$ (a.u)', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')

set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');

dim = [0.15 0.6 0.3 0.3];
str = {['${\mu}=$' num2str(round(mu/delta,2)) '$\Delta$']};
annotation('textbox',dim,'String',str,'LineStyle','none','FontSize',30,'Interpreter', 'latex','FontName','Times New Roman');

dim = [0.35 0.6 0.3 0.3];
str = {['${h}=$' num2str(round(h./delta,2)) '$\Delta$']};
annotation('textbox',dim,'String',str,'LineStyle','none','FontSize',30,'Interpreter', 'latex','FontName','Times New Roman');
set(gcf,'Position',[1000 1000 1000 300])

dim = [0.55 0.6 0.3 0.3];
str = {['$\mathcal{P}^{{r}}=$' num2str(round(MPx_R,3))]};
annotation('textbox',dim,'String',str,'LineStyle','none','FontSize',30,'Interpreter', 'latex','FontName','Times New Roman');
set(gcf,'Position',[1000 1000 1000 300])

dim = [0.75 0.6 0.3 0.3];
str = {['$\mathcal{P}^{{l}}=$' num2str(round(MPx_L,3))]};
annotation('textbox',dim,'String',str,'LineStyle','none','FontSize',30,'Interpreter', 'latex','FontName','Times New Roman');
set(gcf,'Position',[1000 1000 1000 300])

dim = [0.75 0.5 0.3 0.3];
str = {['$\xi=$' num2str(round((d(2*N+2)-d(2*N-1))./delta,3)) '$\Delta$']};
annotation('textbox',dim,'String',str,'LineStyle','none','FontSize',30,'Interpreter', 'latex','FontName','Times New Roman');
set(gcf,'Position',[1000 1000 1000 300])

dim = [0.55 0.5 0.3 0.3];
str = {['$\delta E=$' num2str(round((d(2*N+1)-d(2*N))./delta,3)) '$\Delta$']};
annotation('textbox',dim,'String',str,'LineStyle','none','FontSize',30,'Interpreter', 'latex','FontName','Times New Roman');
set(gcf,'Position',[1000 1000 1000 300])

if str0 == 0
    dim = [0.35 0.5 0.3 0.3];
    str = {'$\epsilon_0 =0 $'};
    annotation('textbox', dim, 'String', str, ...
        'LineStyle','none', ...
        'FontSize',30, ...
        'Interpreter','latex', ...
        'FontName','Times New Roman');

    set(gcf,'Position',[1000 1000 1000 300])
else
    dim = [0.35 0.5 0.3 0.3];
    str = {sprintf('$\\epsilon_0 = %.2f \\times 10^{%d}$', mant, expn)};
    annotation('textbox', dim, 'String', str, ...
        'LineStyle','none', ...
        'FontSize',30, ...
        'Interpreter','latex', ...
        'FontName','Times New Roman');
end
set(gcf,'Position',[1000 1000 1000 300])
