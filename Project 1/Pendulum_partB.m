%% Part (b): same RL policy iteration, Simulink as the environment
%  Simulink (pendulum_rl.slx,) simulates the closed loop for
%  each policy F_k and the cost J_k(t); MATLAB is the agent (policy evaluation
%  and improvement). Based on RL Design Project Demo 4.3.
%  Notation as in part (a): F_1 = starting gain, F_{k+1} = R2^-1 B' P_k.
%  Trajectories and controls for iteration k are produced under the policy F_k
%  (the same indexing as part (a)).
clear all; close all; clc
outDir=fullfile(pwd,'figures');
if ~isfolder(outDir), mkdir(outDir); end

%% Data 
A=[-57.75 -14.42 -15.82 -16.26 -5.5 -7;
    -25.3 -43 -12.7 -11 -13.6 -5;
    178 88.6 55.6 57.3 30.2 25;
    22.9 -10 -0.14 -0.08 0.04 -0.008;
    -26 37.5 -3.6 0.15 -0.13 0.033;
    -0.83 -8.2 9.25 -0.01 0.04 -0.02];
B=[1.559 -0.8; -4 3.8; 0.65 -2.4; 0 0; 0 0; 0 0];
C=eye(6); D=zeros(6,2);
x0=ones(6,1); n=6; m=2;
R1=10*eye(n); R2=5*eye(m);

%% Reference solution and starting gain (as in part (a))
[Fopt,P]=lqr(A,B,R1,R2);
Jopt=0.5*x0'*P*x0
lambda_desired=[-5; -10; -15; -20; -25+15j; -25-15j];
F1=place(A,B,lambda_desired);
evF1=eig(A-B*F1)                           % all real parts must be < 0

%% Policy iteration with Simulink as the environment
R2I=inv(R2);
kmax=12;                                   % safety limit
tol=1e-6;                                  % stop when |J_k - J_{k-1}| < tol (as in part (a))
nIter=kmax;
F=F1;                                      % 'F' is the gain used by the model
N=501;                                     
X=zeros(n,N,kmax); U=zeros(m,N,kmax);
Jk=zeros(kmax,1); Jsim=zeros(kmax,1); maxdev=zeros(kmax,1);
for k=1:kmax
    Pk=lyap((A-B*F)', R1+F'*R2*F);         % Step 1: evaluate F_k (Lyapunov eq.)
    Jk(k)=0.5*x0'*Pk*x0;                   % J_k from the Lyapunov solution
    % --- environment: Simulink runs the closed loop under F_k ---
    model=sim('pendulum_rl');
    idx=1:10:size(model.x,1);              
    ts=model.t(idx)';
    X(:,:,k)=model.x(idx,:)';              % state trajectory under F_k
    U(:,:,k)=model.u(idx,:)';              % control u = -F_k x
    Jsim(k)=model.J(end);                  
    % check Simulink against the algebraic solution expm((A-B*F)t)*x0
    Xa=zeros(n,N);
    for j=1:N, Xa(:,j)=expm((A-B*F)*ts(j))*x0; end
    maxdev(k)=max(max(abs(X(:,:,k)-Xa)));
    if k>1 && abs(Jk(k)-Jk(k-1))<tol, nIter=k; break, end   % Step 3: stop when J_k no longer changes
    F=R2I*B'*Pk;                           % Step 2: improve -> F_{k+1}
end
time=ts;
X=X(:,:,1:nIter); U=U(:,:,1:nIter);        % keep the iterations actually run
Jk=Jk(1:nIter); Jsim=Jsim(1:nIter); maxdev=maxdev(1:nIter);

%% Table: Lyapunov cost vs. cost measured in Simulink
k=(1:nIter)';
Tbl=table(k,Jk,Jsim,Jk-Jopt,maxdev, ...
    'VariableNames',{'k','J_k_Lyapunov','J_k_Simulink','J_k_minus_Jopt','max_dev_x_vs_expm'})
writetable(Tbl,'convergence_table_partB.csv');

%% Optimal trajectory (for reference)
Xo=zeros(n,N); Uo=zeros(m,N);
for j=1:N, Xo(:,j)=expm((A-B*Fopt)*time(j))*x0; Uo(:,j)=-Fopt*Xo(:,j); end

%% Plots: 
worst=[2 5];                               
col=jet(nIter); mk={'o','+','*','s','d','^','v','x','p','h','>','<'}; mi=1:25:N;
for q=1:m
    figure(q); clf; hold on
    for i=1:nIter
        plot(time,squeeze(U(q,:,i)),'Color',col(i,:),'Marker',mk{i},'MarkerIndices',mi, ...
            'DisplayName',sprintf('k = %d',i));
    end
    plot(time,Uo(q,:),'k--','LineWidth',1.5,'DisplayName','optimal');
    grid on; xlabel('Time [s]'); ylabel(sprintf('u_%d(t)',q)); legend('Location','best')
    title(sprintf('Simulink: approximate feedback control u_%d, k = 1,...,%d',q,nIter))
    savePng(gcf,fullfile(outDir,sprintf('partB_u%d.png',q)));
end
for w=1:numel(worst)
    s=worst(w); figure(m+w); clf; hold on
    for i=1:nIter
        plot(time,squeeze(X(s,:,i)),'Color',col(i,:),'Marker',mk{i},'MarkerIndices',mi, ...
            'DisplayName',sprintf('k = %d',i));
    end
    plot(time,Xo(s,:),'k--','LineWidth',1.5,'DisplayName','optimal');
    grid on; xlabel('Time [s]'); ylabel(sprintf('x_%d(t)',s)); legend('Location','best')
    title(sprintf('Simulink: approximate state variable x_%d, k = 1,...,%d',s,nIter))
    savePng(gcf,fullfile(outDir,sprintf('partB_x%d.png',s)));
end

function savePng(fig,fname)
    figure(fig); drawnow; pause(0.5);
    try
        exportgraphics(fig,fname,'Resolution',150);   
    catch
        print(fig,fname,'-dpng','-r150');             
    end
    pause(0.3);
    d=dir(fname);
    if isempty(d) || d.bytes==0
        warning('PNG is empty or missing: %s',fname);
    else
        fprintf('saved %s (%d bytes)\n',fname,d.bytes);
    end
end