%% Part (a): LQ optimal RL (Vaisbord-Milshtein-Kleinman policy iteration)
%  Triple inverted pendulum, 6 states, 2 inputs. Model and data from ref. [1].
%  Based on RL Design Project Demo 4.1 (Sec. 4.4 of the design projects book).
%  Needs: Control System Toolbox (ctrb, obsv, lqr, place, lyap).
%
%  Notation matches the report:
%    F_1 = starting (stabilizing) gain, F_{k+1} = R2^-1 B' P_k   (improvement)
%    P_k solves the Lyapunov equation for the gain F_k           (evaluation)
%    J_k = 1/2*x0'*P_k*x0 is the cost of the policy F_k
%    F_opt = R2^-1 B' P  
%  The iteration STOPS when J_k no longer changes (|J_k - J_{k-1}| < tol),
%  and the code CHECKS the two properties claimed in the report:
%    (i) every policy F_k is stabilizing, (ii) J_1 >= J_2 >= ... >= J_opt.
clear all; close all; clc
if ~exist('figures','dir'), mkdir figures; end

outDir=fullfile(pwd,'figures');       % figures are saved in this folder
if ~isfolder(outDir), mkdir(outDir); end

%% Data 
A=[-57.75 -14.42 -15.82 -16.26 -5.5 -7;
   -25.3 -43 -12.7 -11 -13.6 -5;
   178 88.6 55.6 57.3 30.2 25;
   22.9 -10 -0.14 -0.08 0.04 -0.008;
   -26 37.5 -3.6 0.15 -0.13 0.033;
   -0.83 -8.2 9.25 -0.01 0.04 -0.02];
B=[1.559 -0.8; -4 3.8; 0.65 -2.4; 0 0; 0 0; 0 0];
C=eye(6); D=zeros(6,2);             % y = Cx + Du, all six states measured
x0=ones(6,1);                       % x(t0) = x0 at t0 = 0
n=size(A,1); m=size(B,2);
R1=10*eye(n); R2=5*eye(m);          % state and control weights

%% Step 0: existence of the LQ optimal control
rankCO=rank(ctrb(A,B))              % 6 -> (A,B) controllable
rankOM=rank(obsv(A,chol(R1)))       % 6 -> (A,chol(R1)) observable
evA=eig(A)                          % one eigenvalue > 0 -> open loop unstable
condCO=cond(ctrb(A,B))              % badly conditioned (mention in report)

%% Direct (ARE) solution: reference answer for the RL result
[Fopt,P]=lqr(A,B,R1,R2);
Jopt=0.5*x0'*P*x0                   % about 5584.2
R2I=inv(R2);

%% Starting gain F_1: stabilizing (all eigenvalues of A-B*F_1 in left half-plane)
% one pole per state; B has rank 2, so repeated poles are not allowed
lambda_desired=[-5; -10; -15; -20; -25+15j; -25-15j];
F1=place(A,B,lambda_desired);
evF1=eig(A-B*F1)                    % all real parts must be < 0

%% Policy iteration
S=B*R2I*B';
kmax=12;                            % safety limit
tol=1e-6;                           % stop when |J_k - J_{k-1}| < tol
nPlot=kmax;                         % trajectories/controls stored for every iteration until convergence
time=0:0.01:5; N=numel(time);
Fi=F1; kstop=kmax;
Jk=zeros(kmax,1); errP=zeros(kmax,1); errF=zeros(kmax,1);
resARE=zeros(kmax,1); stable=false(kmax,1);
X=zeros(n,N,nPlot); U=zeros(m,N,nPlot);
for k=1:kmax
    Acl=A-B*Fi;
    stable(k)=all(real(eig(Acl))<0);    % (i) policy F_k is stabilizing
    Pk=lyap(Acl', R1+Fi'*R2*Fi);        % Step 1: evaluate F_k (Lyapunov eq.)
    Jk(k)=0.5*x0'*Pk*x0;                % J_k = cost of F_k
    errP(k)=norm(Pk-P);                 % distance of P_k from the ARE solution
    errF(k)=norm(Fi-Fopt);              % distance of F_k from F_opt
    resARE(k)=norm(A'*Pk+Pk*A+R1-Pk*S*Pk);   % Riccati residual of P_k
    if k<=nPlot
        for j=1:N                       % trajectory and control under F_k
            X(:,j,k)=expm(Acl*time(j))*x0;
            U(:,j,k)=-Fi*X(:,j,k);
        end
    end
    if k>1 && abs(Jk(k)-Jk(k-1))<tol    % Step 3: stop when J_k no longer changes
        kstop=k; break
    end
    Fi=R2I*B'*Pk;                       % Step 2: improve -> F_{k+1}
end
nPlotUsed=min(nPlot,kstop);
Jk=Jk(1:kstop); errP=errP(1:kstop); errF=errF(1:kstop);
resARE=resARE(1:kstop); stable=stable(1:kstop);
X=X(:,:,1:nPlotUsed); U=U(:,:,1:nPlotUsed);

%% Check the properties stated in the report
allStabilizing=all(stable)                       % expected: 1 (true)
costNeverIncreases=all(diff(Jk)<=1e-9)           % expected: 1 (true): J_1>=J_2>=...
costAboveOptimum=all(Jk>=Jopt-1e-6)              % expected: 1 (true): J_k >= J_opt
iterationsUsed=kstop

% optimal trajectory/control for reference
Xo=zeros(n,N); Uo=zeros(m,N);
for j=1:N
    Xo(:,j)=expm((A-B*Fopt)*time(j))*x0; Uo(:,j)=-Fopt*Xo(:,j);
end

%% Convergence table
k=(1:kstop)';
Tbl=table(k,Jk,Jk-Jopt,errP,errF,resARE,stable, ...
    'VariableNames',{'k','J_k','J_k_minus_Jopt','norm_Pk_minus_P','norm_Fk_minus_Fopt','norm_ARE_residual','stabilizing'})
writetable(Tbl,'convergence_table_partA.csv');

%% Which states perform worst? (largest peak of the learned policies relative
%  to the optimal trajectory) -- chosen from the data, not assumed
peakRatio=zeros(n,1);
for s=1:n
    peakRatio(s)=max(max(abs(squeeze(X(s,:,:)))))/max(abs(Xo(s,:)));
end
[~,order]=sort(peakRatio,'descend');
worst=order(1:2)'                   % expected: x2 and x5
peakRatio

%% Plots
col=jet(nPlotUsed); mk={'o','+','*','s','d','^','v','x','p','h','>','<'};
mi=1:25:N;                          % sparse markers
% feedback controls, both inputs on one figure each
for q=1:m
    figure(q); clf; hold on
    for i=1:nPlotUsed
        plot(time,squeeze(U(q,:,i)),'Color',col(i,:),'Marker',mk{i},'MarkerIndices',mi, ...
            'DisplayName',sprintf('k = %d',i));
    end
    plot(time,Uo(q,:),'k--','LineWidth',1.5,'DisplayName','optimal');
    grid on; xlabel('Time [s]'); ylabel(sprintf('u_%d(t)',q)); legend('Location','best')
    title(sprintf('Approximate feedback control u_%d, k = 1,...,%d',q,nPlotUsed))
    drawnow; print(gcf,fullfile(outDir,sprintf('partA_u%d.png',q)),'-dpng','-r150'); pause(0.3);
end
% selected (worst) state trajectories
for w=1:numel(worst)
    s=worst(w); figure(m+w); clf; hold on
    for i=1:nPlotUsed
        plot(time,squeeze(X(s,:,i)),'Color',col(i,:),'Marker',mk{i},'MarkerIndices',mi, ...
            'DisplayName',sprintf('k = %d',i));
    end
    plot(time,Xo(s,:),'k--','LineWidth',1.5,'DisplayName','optimal');
    grid on; xlabel('Time [s]'); ylabel(sprintf('x_%d(t)',s)); legend('Location','best')
    title(sprintf('Approximate state variable x_%d, k = 1,...,%d',s,nPlotUsed))
    drawnow; print(gcf,fullfile(outDir,sprintf('partA_x%d.png',s)),'-dpng','-r150'); pause(0.3);
end
% all six states (supplementary)
figure(m+numel(worst)+1); clf
for s=1:n
    subplot(2,3,s); hold on
    for i=1:nPlotUsed, plot(time,squeeze(X(s,:,i)),'Color',col(i,:)); end
    plot(time,Xo(s,:),'k--','LineWidth',1.2); grid on
    xlabel('Time [s]'); title(sprintf('x_%d',s));
end
drawnow; print(gcf,fullfile(outDir,'partA_allstates.png'),'-dpng','-r150'); pause(0.3);
% performance convergence
figure(m+numel(worst)+2); clf
subplot(1,2,1); plot(k,Jk,'b*-'); hold on; yline(Jopt,'r--','J_{opt}');
grid on; xlabel('Iteration k'); ylabel('J_k(x_0)'); title('Approximate performance')
subplot(1,2,2); semilogy(k,Jk-Jopt+eps,'b*-'); grid on
xlabel('Iteration k'); ylabel('J_k - J_{opt}'); title('Error (log scale)')
drawnow; print(gcf,fullfile(outDir,'partA_J.png'),'-dpng','-r150'); pause(0.3);