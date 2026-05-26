
%% Main function

% Initializing
clear
addpath("BSVR\")
NE = 7752;
Nrep = 10;  % Number of independent runs

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Problem Definition %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% NIS: size of IS pool
% Nstop: maximum num of fun calls
% stop: stopping cri of proposed method
% delta_beta: stopping cri of MPP solving

if NE == 5277 % nonlinear numerical
    NIS = 10000; Nstop = 50;  stop = 0.05; delta_beta = 1;
elseif NE == 52777 % beam
    NIS = 5000;  Nstop = 100; stop = 0.05; delta_beta = 1;
elseif NE == 7752 % oscillator
    NIS = 20000; Nstop = 100; stop = 0.05; delta_beta = 2;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
global Prob 
Prob = TDProb(NE);
Fungx = Prob.Fungx;

%% MMP
try 
    load(['NE' num2str(NE) 'Xp.mat']);
    Prob.XP=XP;
catch
    tic
    tmark = cputime;
    [Prob.XP,~,~,NcallFOSM,Sinit] = PF_AFORM_Norm_Main(Prob,'LSF',delta_beta);   % MPP
    tw_MPP = toc;
    t_MPP = cputime - tmark;
    XP = Prob.XP;
    save(['NE' num2str(NE) 'Xp.mat'],'XP','NcallFOSM','Sinit','tw_MPP','t_MPP');
end

%% IS candidates
% ISDF
Probis = Prob;
Probis.mu = XP;
for i = 1:Prob.Nx
    Probis.Dist{1,i} = 'norm';   
end
Probis = ParaStat(Probis,'StoP');
for i = 1:Nrep
    xis{i} = MCS_Sampling(Probis,NIS);
end

%% ABSVR_VP_IS
try
    load( ['NE' num2str(NE) 'ABSVR_IPIS_DATA.mat']);
catch
    for i = 1:Nrep
        tic
        tmark = cputime;
        [Pfi{i},CovPf(i),Ncall(i),REPE{i},Xi,Xtrain,Xtrain_int] = ABSVR_VPIS(Probis,Sinit,NcallFOSM,Nstop,stop,xis{i},0.1);
        Pf(i) = Pfi{i}(end);
        t(i) = cputime - tmark;
        tw = toc;
    end
    M_tw = mean(tw) + tw_MPP;
    M_Pf = mean(Pf);
    M_Ncall = mean(Ncall);
    M_t = mean(t) + t_MPP;
    Average_Cov = mean(CovPf);
    Emperical_Cov = sqrt(var(Pf))/M_Pf;
    save( ['NE' num2str(NE) 'ABSVR_IPIS_DATA.mat'],'tw','M_tw','Prob','Pfi','Pf','REPE','CovPf','Ncall','Xi','Xtrain','Xtrain_int','t','M_Pf','M_Ncall','M_t','Emperical_Cov','Average_Cov');
end


