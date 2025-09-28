%% Boeing 747: Robust Regret
% This example is from reference 1. It was used in references 2-4 below.  
% References 2-3 considered (additive) regret with a nominal model.  
% Reference 4 considered (multiplicative) competitive ratio also with the 
% nominal model.  This file uses the method in the robust regret paper
% to the robust regret
%
% Refs
% [1] J. Hong, N. Moehle, and S. Boyd, lecture notes in "Introduction to 
% Matrix Methods: LQR", https://web.stanford.edu/class/engr108.
% [2] Sabag, Goel, Lale, and Hassibi, Regret-Optimal Full-Information
% Control, ACC, p.4777-4782 2021.
% [3] Sabag, Goel, Lale, and Hassibi, Regret-Optimal Full-Information
% Control, arXiv, 2021.
% [4] Goel and Hassibi, Competitive Control, IEEE TAC, 2022.
clear all
close all

%% Plant and Cost Data
% Dynamics: x(t+1) = A x(t) + Bd d(t) + Bu u(t)
% Per-step cost:     x(t)' Q x(t) + u(t)' R u(t) 
% A = [0.99 0.03 -0.02 -0.32; 0.01 0.47 4.7 0; ...
%     0.02 -0.06 0.4 0; 0.01 -0.04 0.72 0.99];
% Bd = [1;1;1;1];
% Bu = [0.01 0.99; -3.44 1.66; -0.83 0.44; -0.47 0.25];
% 
% rng(3);  % Set seed for random number generator
% A = A + 0.2 .* A .* randn(size(A)); % Add random noise to A
% Bu = Bu + 0.1 .* Bu .* randn(size(Bu));
A=[3,1;-1,-2];
Bu=[3;-1];
Bd=[1;1];

[Nx,Nu] = size(Bu);
Nd = size(Bd,2);


% % Dimensions
% Nx = 4;
% Nu = 2;
% Nd = 3;
% 
% % Set seed for random number generator
% rng(10)
% 
% % Plant and cost data
% A = randn(Nx);
% Bu = randn(Nx,Nu);
% Bd = randn(Nx,Nd);

Q=3*eye(Nx);
R=1*eye(Nu);

p = [0:1:10];       
Np=length(p);
%% Formulate general plant
% The general plant typically used in H2/Hinf synthesis is:
%  [e; y] = P [d;u]
% In this particular problem e and y are:
%  e = [sqrt(Q) x; sqrt(R) u]
%  y = [x;d] for casual controllers
Ce = [sqrtm(Q); zeros(Nu,Nx)];
Ne = size(Ce,1);

Ded = [zeros(Nx,Nd); zeros(Nu,Nd)];
Deu = [zeros(Nx,Nu); sqrtm(R)];
De = [Ded Deu];

Cy = [eye(Nx); zeros(Nd,Nx)];
Dy = [zeros(Nx,Nd+Nu); eye(Nd) zeros(Nd,Nu)];
Ny = Nx+Nd;

Pic = ss(A,[Bd Bu],[Ce;Cy], [De;Dy],1);

Pfi = ss(A,[Bd Bu],Ce, De,1);

Jhinfp = zeros(size(p));
%% Solve H2/Hinf problems

% K2 is a dynamic controller. The code solves for the optimal
% state-feedback/observer assuming this is a general problem even if we
% set y=x or y=[x,w]. K2 will be "almost" a static controller if y=x or
% y=[x,w].  The code also returns the exact static gain for the full
%information case y=[x,w] in the field INFO2.KFI. This full-information
% gain and is equal to [-Kx -Kw] where Kx and Kw are computed below.
[K2,CL2,GAM2,INFO2] = h2syn(Pic,Ny,Nu);
fprintf('\nOptimal H2:  ||CL||_2 = %4.3f \t ||CL||_inf = %4.3f',...
    norm(CL2,2), norm(CL2,inf) )

figure(1)
hold on
GAMinf = zeros(Np,1);

% Kinf is p-step preview controller. 
for j=1:Np
    [Kinf,CLinf,GAMinf(j),INFOinf] = HinfPreviewSyn(Pfi,Nu,p(j));
    Jhinfp(j) = norm(CLinf,inf);
    fprintf('\nOptimal %d preview Hinf:  ||CL||_2 = %4.3f \t ||CL||_inf = %f',...
        p(j),norm(CLinf,2), norm(CLinf,inf) )
end

%% (Nominal) Optimal (Additive) Regret Controllers
% This section of the code solves for the optimal non-causal, standard (additive) regret controllers.

% Bisection tolerances
AbsTol = 1e-4;
RelTol = 1e-6;
Tol = [AbsTol, RelTol];
gamC = zeros(size(p));
gamR = zeros(size(p));


% Noncausal controller 
[Knc,CLnc] = ncsyn(Pfi,Nu);
% Calculate noncausal Hinf norm
[Psf,S] = spectralfact(CLnc'*CLnc);
Jnc = norm(sqrtm(S)*Psf,inf);

for j=1:Np  
    % Compute optimal (additive) regret controller
    gamdInt = [0, 100];
    gamJ  = 1;
    [Kar,CLar,GAM] = regretHinfpreviewsyn(Pic,Ny,Nu,p(j),{gamdInt,gamJ},Tol);
    gamR(j) = GAM(1);
    fprintf('\nAdditive regret control %d-step preview gamma=%4.3f \t gamma^2 = %4.3f\n',...
        p(j),gamR(j),gamR(j)^2);   
end
%% Plot results
figure(1)
plot(p,Jhinfp,'-.x','LineWidth', 1.5);
hold on;
plot([p(1),p(end)],[Jnc,Jnc],'LineWidth', 1.5);
hold off
xlabel('Preview p');
ylabel('H_\infty norm');
grid on;
legend('\gamma_{\infty,p}','\gamma_{nc}');
if exist('garyfyFigure','file')
    % Code to clean up and save figure.
    % These functions are not in the standard Matlab release.
    figure(1)
    garyfyFigure
    exportgraphics(gcf,'Boeing747HinfPreview.pdf')
end


figure(2)
plot(p,gamR,'-.x','LineWidth', 1.5);
xlabel('Preview p');
ylabel('\gamma_{R,p}');
grid on;
if exist('garyfyFigure','file')
    % Code to clean up and save figure.
    % These functions are not in the standard Matlab release.
    figure(2)
    garyfyFigure
    exportgraphics(gcf,'Boeing747RegPreview.pdf')
end