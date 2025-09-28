function [K,CL,GAM] = regretHinfpreviewsyn(P,Ny,Nu,p,gamtry,tol)
% REGRETSYN Synthesis of full-information, non-causal controller
%
%  [K,CL] = REGRETSYN(P,NMEAS,NCON,GAMTRY) calculates a regret-based
%  controller u = K y for the discrete-time, LTI plant P with state-space
%  equations where dx=x(t+1):
%        dx =  A x +  Bd d +  Bu u
%         e = Ce x         + Deu u
%         y = Cy x + Dyd d +
%  NMEAS and NCON specify the numbers of measurements y and controls u
%  (u and y must be the last inputs and outputs of P). The controller K
%  achieves the regret bound defined by GAMTRY = [gamd, gamJ]. K is
%  returned as empty if no controller exists that achieves the bound.
%  CL = LFT(P,K) is the closed-loop transfer function from disturbance
%  d to error e.
%
%  [K,CL,GAM] = REGRETSYN(P,NMEAS,NCON, {gamdInt, gamJ}) will bisect along
%  gamd with gamJ held fixed.  gamdInt is a 1-by-2 array specifying the
%  initial bisection interval [gamdInt(1) gamdInt(2)]. GAM = [gamd, gamJ]
%  returns the best regret bound obtained via bisection. If no feasible
%  point is found then GAM = [inf, inf] and K, CL are returned as empty.
%
%  [K,CL,GAM] = REGRETSYN(P,NMEAS,NCON, {gamd, gamJInt}) will bisect along
%  gamJ with gamd fixed.
%
%  [K,CL,GAM] = REGRETSYN(P,NMEAS,NCON,GAMTRY,TOL) specifies the (optional)
%  absolute and relative bisection tolerances, TOL = [AbsTol RelTol].
%  TOL is optional and default values are AbsTol=1e-2 and RelTol=1e-3.
%
% See also: bisection, hinfsyn

% Check inputs
narginchk(5,6)

if iscell(gamtry)
    if nargin==5
        tol = [1e-2, 1e-3];   % [AbsTol, RelTol]
    end
    gamd = gamtry{1};
    gamJ = gamtry{2};
    if isscalar(gamd)
        % Bisect on gamJ
        gamJInt = gamJ;
        FUN = @(gamJ) LOCALregHinfpreviewfeas(P,Ny,Nu,p,[gamd,gamJ]);
        [FinalInt,BestData] = bisection(FUN,gamJInt,tol);
        if isempty(BestData)
            BestData = {[],[],[inf inf]};
        else
            BestData{3} = [gamd FinalInt(2)];
        end
    elseif isscalar(gamJ)
        % Bisect on gamd
        gamdInt = gamd;
        FUN = @(gamd) LOCALregHinfpreviewfeas(P,Ny,Nu,p,[gamd,gamJ]);
        [FinalInt,BestData] = bisection(FUN,gamdInt,tol);
        if isempty(BestData)
            BestData = {[],[],[inf inf]};
        else
            BestData{3} = [FinalInt(2) gamJ];
        end
    else
        error('If GAMTRY is a 1-by-2 cell then one entry must be a scalar.');
    end
else
    [~,BestData] = LOCALregHinfpreviewfeas(P,Ny,Nu,p,gamtry);
end

% Store outputs
K = BestData{1};
CL = BestData{2};
GAM = BestData{3};


%% LOCAL Function:  Regret Feasbility Problem
function [FLAG,DATA] = LOCALregHinfpreviewfeas(P,Ny,Nu,p,gamtry)

% Full-information plant (removing measurement channels)
Ne = size(P,1) - Ny;
Pfi = P(1:Ne,:);

% Compute spectral factor associated with regret bound
F = regretsf(Pfi,Nu,gamtry);

% Design augmented state to solve preview
[A,B,Ce,De,Ts] = ssdata(Pfi);
Nx = size(A,1);
Nwu = size(B,2);
Nw = Nwu-Nu;
Ne = size(Ce,1);

Bw = B(:,1:Nw);
Bu = B(:,Nw+1:end);
Dew = De(:,1:Nw);
Deu = De(:,Nw+1:end);
if p==0
%     %state feedback
%     Pic1 = ss(A,B,[Ce;eye(Nx);zeros(Nw,Nx)], [De;zeros(Nx,Nw+Nu);eye(Nw),zeros(Nw,Nu)],Ts);
%     Ny_aug = Nx+Nw;
    %output feedback
    Nout=1;
    rng(3);
    Pic1 = ss(A,B,[Ce;randn([Nout,Nx]);zeros(Nw,Nx)], [De;zeros(Nout,Nw),randn([Nout,Nu]);eye(Nw),zeros(Nw,Nu)],Ts);
    Ny_aug = Nout+Nw;
else
    A_hat=zeros(Nx+p*Nw);
    A_hat(1:Nx,1:Nx)=A;
    A_hat(1:Nx,Nx+1:Nx+Nw)=Bw;
    for i=2:p
        A_hat(Nx+(i-2)*Nw+1:Nx+(i-1)*Nw,Nx+(i-1)*Nw+1:Nx+i*Nw)=eye(Nw);
    end
    B_hat=zeros(Nx+p*Nw,Nw+Nu);
    B_hat(1:Nx,Nw+1:Nw+Nu)=Bu;
    B_hat(Nx+(p-1)*Nw+1:end,1:Nw)=eye(Nw);
    
%     %state feedback
%     C1_hat=zeros(Ne+Nx+Nw,Nx+p*Nw);
%     C1_hat(1:Ne,1:Nx)=Ce;
%     C1_hat(Ne+1:Ne+Nx,1:Nx)=eye(Nx);
% 
%     D1_hat=zeros(Ne+Nx+Nw,Nw+Nu);
%     D1_hat(1:Ne,Nw+1:Nw+Nu)=Deu;
%     D1_hat(Ne+Nx+1:Ne+Nx+Nw,1:Nw)=eye(Nw);
% 
%     Ny_aug = Nx+Nw;

    %output feedback
    Nout=1;
    rng(3);
    C1_hat=zeros(Ne+Nout+Nw,Nx+p*Nw);
    C1_hat(1:Ne,1:Nx)=Ce;
    C1_hat(Ne+1:Ne+Nout,1:Nx)=randn([Nout,Nx]);%output feedback

    D1_hat=zeros(Ne+Nout+Nw,Nw+Nu);
    D1_hat(1:Ne,Nw+1:Nw+Nu)=Deu;
    D1_hat(Ne+1:Ne+Nout,Nw+1:Nw+Nu)=randn([Nout,Nu]);
    D1_hat(Ne+Nout+1:Ne+Nout+Nw,1:Nw)=eye(Nw);

    Ny_aug = Nout+Nw;
    
    Pic1 = ss(A_hat,B_hat,C1_hat, D1_hat,Ts);
end        

% Solve mu-synthesis problem scaled by F
Pf = Pic1*blkdiag( inv(F), eye(Nu) );

gaminf = 1;
opts = hinfsynOptions('RelTol',1e-10,'AbsTol',1e-10);
[K0,CL,GAM0,~] = hinfsyn(Pf,Ny_aug,Nu,gaminf,opts);
% [K1,CL1,GAM1,~] = HinfPreviewSyn(P*blkdiag( inv(F), eye(Nu) ),Nu,p,gaminf);
% fprintf('\nhinfsyn norm gamma=%f \nHinfPreviewSyn norm gamma=%f',...
%         GAM0,GAM1);

if isinf(GAM0)
    FLAG = false;  % Not feasible
    DATA = {[],[],[inf inf]};
else
    FLAG = true;  % Feasible
    K0=minreal(K0);
    CL=minreal(CL);
    DATA = {K0, CL, gamtry};
end