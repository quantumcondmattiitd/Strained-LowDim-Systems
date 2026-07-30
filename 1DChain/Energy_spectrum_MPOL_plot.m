clc
clear
% =========================================================================
% README
% =========================================================================
% 1) This code calculates and plots the left and right Majorana polarization
%    polarization (P^(l/r)), excitation gap (ξ) and the energy splitting 
%    between the two lowest modes (δE) as a function of Zeeman field (h).
%
% 2) The 1D-chain simulation consists of one main MATLAB script,
%    'Energy_spectrum_MPOL_plot.m', and the following four supporting function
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
%               potential (mu), and strain (str_0).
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
%    Section 5: Calculate the Majorana polarization.
%
%    Section 6: plots the left and right Majorana polarization (P^(l/r)),
%               excitation gap (ξ) and the energy splitting between
%               the two lowest modes (δE) as a function of Zeeman field (h).
% =========================================================================

%% Section 1: Input parameters
[as, t0, alpha0, delta, N] = paramset(0);
mu = 3.3333*delta;         % chemical potential mu = 1 or 3.3333*delta fixed throughout our study.
hc = sqrt(mu^2 + delta^2); % critical magnetic field.
str0 = 0e-5;               % ε_0 parameter from the manuscript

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

hvals = 106;
HH=linspace(hc*0.05,4.01*hc,hvals);     % Zeeman field range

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
    nd     = 20;   % Impurity density per micrometer
    seed   = 1;    % Random-number seed

    Vimp = VIMP_generate(N, as, V0, lambda, nd, seed);

    otherwise
        error(['Invalid disorder_flag. Select ''clean'', ''stored'', ', ...
               'or ''generated''.']);

end
%% Section 4: Bogoliubov-de Gennes Hamiltonian matrix

E=zeros(hvals,4*N);
gap = zeros(1,hvals);
Esplit = gap;
sites = N/2;

MPx_L=zeros(1,hvals);
MPx_R=zeros(1,hvals);
MPRe_L=MPx_L;
MPRe_R=MPRe_L;
MPIm_L=MPRe_R;
MPIm_R=MPIm_L;
MPdens_L=MPIm_R;
MPdens_R=MPdens_L;

omg=0;

PMR=zeros(hvals,N);
PMI=PMR;
PMX=PMR;PMY=PMR;
norm=PMR;


for hval = 1:hvals
    hval
    h=HH(hval);

    H = matrix_H_1Dnanowire(N,t,t0,alpha,mu+Vimp,delta,h);
    [vec,val] = eig(H);
    d = diag(val);

    E(hval,:)=d;
    gap(hval)=d(2*N+2)-d(2*N-1);
    Esplit(hval) = d(2*N+1)-d(2*N);

    %% Section 5: Majorana polarization calculation (Chiral-symmetric systems definition)
    % The wavefunction is of the type (u_up, u_down, v_down, v_up)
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
        gauss(ii)=exp(-(omg-d(ii)).*(omg-d(ii))./(delta/25)^2);% Dirac delta function approximated by a Gaussian
    end


    for nn = 1:N
      

        for ii = 1:4*N
          
            PMX(hval,nn)=PMX(hval,nn)+gauss(ii).*...
                2.* real(udo(ii,nn).*(vdo(ii,nn))- uup(ii,nn).*(vup(ii,nn)));
            PMY(hval,nn)=PMY(hval,nn)+gauss(ii).*...
                2.* imag(udo(ii,nn).*(vdo(ii,nn))- uup(ii,nn).*(vup(ii,nn)));

         
        end
    end



MPx_L(hval)=sum(PMX(hval,1:sites));
MPx_R(hval)=sum(PMX(hval,N-sites+1:N));


end
%% Section 7: Plot the Majorana polarization, excitation gap and energy splitting between
%             the two lowest modes (δE) as a function of Zeeman field (h).
lw = 2;
figure;
yyaxis left
plot(HH./delta,Esplit./delta,'b','LineWidth',lw,'LineStyle','-');
hold on;
plot(HH./delta,gap./delta,'color',"blue",'LineStyle','-.','LineWidth',lw);
%plot(linspace(hc./delta, hc./delta,100), linspace(0,2.5,100),'--k')
xlabel('$h/\Delta$', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
%ylabel('$E/\Delta$ ', 'FontSize', 30, 'Interpreter', 'latex','FontName','Times New Roman')
set(gca, 'LineWidth', 3, 'FontSize', 25, 'FontWeight', 'bold','FontName','Times New Roman');
yyaxis right
% plot(HH./delta,MPx_R,'color','red','LineWidth',lw,'LineStyle','-.') %% Uncomment this for plotting right polarization also.         
%hold on 
plot(HH./delta,MPx_L,'color','red','LineWidth',lw,'LineStyle','-') % Left Polarization
ylim([-1 0]) % If plotting right polarization change range to [-1 1]
ax = gca;
ax.YAxis(1).Color = 'blue';
ax.YAxis(2).Color = 'red';
xlim([min(HH./delta) max(HH./delta)])
figure
plot(HH./delta,E./delta)
ylim([-2 2])