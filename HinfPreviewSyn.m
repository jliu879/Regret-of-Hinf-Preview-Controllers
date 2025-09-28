function [K,CL,Gamma,Hinfinfo] = HinfPreviewSyn(G,Nu,p,gaminf) 
% NCSYN Synthesis of full-information, non-causal controller
%
%  [K,CL,P] = HinfPreviewSyn(G,NCON) calculates the optimal full-information,
%  non-causal controller for the discrete-time LTI plant G with 
%  state-space equations where dx=x(t+1):
%       x' =  A x +  Bw w +  Bu u
%        e = Ce x         + Deu u
%  NCON specifies the number of controls u where the inputs of P are
%  ordered as [w; u]. The full-information, non-causal controller K 
%  is assumed to have access to the state as well as the full (past, 
%  current, and future) disturbance sequence. 
%
%  The controller K is given by [Kx,Kw,K_{w+1},...K_{w+p}]
%  The closed-loop is designed by building the augmented states to memorize
%  the future disturbance, where the augmented states is
%  [x_t;w_t;...;w_{t+p-1}], and the input is w_{t+p}
%  The closed-loop from w_{t+p} to e is the Hinf preview system CL.  P is the
%  solution of a DARE used to construct K and CL.
narginchk(3,4)

[A,B,Ce,De,Ts] = ssdata(G);

Nx = size(A,1);
Nwu = size(B,2);
Nw = Nwu-Nu;
Ne = size(Ce,1);

Bw = B(:,1:Nw);
Bu = B(:,Nw+1:end);
Dew = De(:,1:Nw);
Deu = De(:,Nw+1:end);
% if norm(Dew)>0 
%     error('This function assumes Dew=0 and Dyw=0');    
% end
if Ts==0
    error('This function assumes the plant is discrete-time')
end


Q = Ce'*Ce;
S = Ce'*Deu;
R = Deu'*Deu;
%Check if S=0
tolerance = 1e-10;
isZeroMatrix = all(abs(S(:)) < tolerance);
if isZeroMatrix~=1
    error('This is not a LQR cost');    
end
Qrt = sqrtm(Q);
Rrt = sqrtm(R);
%% Using Hinfsyn
if nargin==3
    if p==0
        Pic1 = ss(A,B,[Ce;eye(Nx);zeros(Nw,Nx)], [De;zeros(Nx,Nw+Nu);eye(Nw),zeros(Nw,Nu)],Ts);
        opts = hinfsynOptions('RelTol',1e-10,'AbsTol',1e-10);
        [K,CL,Gamma,Hinfinfo] = hinfsyn(Pic1,Nx+Nw,Nu,opts);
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
        
        % z=[sqrt(Q)x;sqrt(R)u;x;d_{t+p}]
        C1_hat=zeros(Ne+Nx+Nw,Nx+p*Nw);
        C1_hat(1:Ne,1:Nx)=Ce;
        C1_hat(Ne+1:Ne+Nx,1:Nx)=eye(Nx);

        D1_hat=zeros(Ne+Nx+Nw,Nw+Nu);
        D1_hat(1:Ne,Nw+1:Nw+Nu)=Deu;
        D1_hat(Ne+Nx+1:Ne+Nx+Nw,1:Nw)=eye(Nw);
    
        Pic1 = ss(A_hat,B_hat,C1_hat, D1_hat,Ts);
        opts = hinfsynOptions('RelTol',1e-10,'AbsTol',1e-10);
        [K,CL,Gamma,Hinfinfo] = hinfsyn(Pic1,Nx+Nw,Nu,opts);
    end        
else
    if p==0
        Pic1 = ss(A,B,[Ce;eye(Nx);zeros(Nw,Nx)], [De;zeros(Nx,Nw+Nu);eye(Nw),zeros(Nw,Nu)],Ts);
        opts = hinfsynOptions('RelTol',1e-10,'AbsTol',1e-10);
        [K,CL,Gamma,Hinfinfo] = hinfsyn(Pic1,Nx+Nw,Nu,gaminf,opts);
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

        C1_hat=zeros(Ne+Nx+2*Nw,Nx+p*Nw);
        C1_hat(1:Ne,1:Nx)=Ce;
        C1_hat(Ne+1:Ne+Nx,1:Nx)=eye(Nx);
        C1_hat(Ne+Nx+1:Ne+Nx+Nw,Nx+1:Nx+Nw)=eye(Nw);

        D1_hat=zeros(Ne+Nx+2*Nw,Nw+Nu);
        D1_hat(1:Ne,Nw+1:Nw+Nu)=Deu;
        D1_hat(Ne+Nx+Nw+1:Ne+Nx+2*Nw,1:Nw)=eye(Nw);
    
        Pic1 = ss(A_hat,B_hat,C1_hat, D1_hat,Ts);
        opts = hinfsynOptions('RelTol',1e-10,'AbsTol',1e-10);
        [K,CL,Gamma,Hinfinfo] = hinfsyn(Pic1,Nx+2*Nw,Nu,gaminf,opts);
    end
end