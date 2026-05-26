function [maxdpf,Xtrain,Ytrain,Ncall] = ABSVR_LearningFun(x,Probis,Xtrain,Ytrain,Ncall,Mflag,alpha)
% minU: the minimum value of U
% CandiX: the candidate sample with minimum value of U
% Ncall: number of LSF called
    global Prob
    Fungx = Prob.Fungx;    %Bayesian least square SVR model
    Nx = Prob.Nx;
    XP = Prob.XP;
    Hyperparameters=[10^5   1.*ones(1,Nx)];             %Initial values of Hyper-parameters
    lb=[10    10^-5.*ones(1,Nx)];                       %Lower bound of Hyper-parameters
    ub=[10^10  10^5.*ones(1,Nx)];                       %Upper bound of Hyper-parameters
    %SVR epsilon SVR model
    Hyperparameters1=[10^5  10^-5  1.*ones(1,Nx)];            %Initial values of Hyper-parameters
    lb1=[10  10^(-7)  10^-5.*ones(1,Nx)];                     %Lower bound of Hyper-parameters
    ub1=[10^10  0.01 10^5.*ones(1,Nx)];                       %Upper bound of Hyper-parameters
    M = zeros(length(x),1);
    V = zeros(length(x),1);
    if strcmp(Mflag,'LS-SVR')
        SVR = Prob.SVR;
        dist_points = DisPoint_calculator(SVR,x,Xtrain);
        [M,V]=SVRPredict(x,SVR);
        Sd = sqrt(V');
    elseif strcmp(Mflag,'Ep-SVR')
        %SVR epsilon SVR model
        Hyperparameters1=[10^5  10^-5  1.*ones(1,Nx)];            %Initial values of Hyper-parameters
        lb1=[10  10^(-7)  10^-5.*ones(1,Nx)];                     %Lower bound of Hyper-parameters
        ub1=[10^10  0.01 10^5.*ones(1,Nx)];                       %Upper bound of Hyper-parameters
        SVR = Prob.SVR1;
        [dist_points,idx_near] = DisPoint_calculator(SVR,x,Xtrain);
        [M,V]=SVRPredict1(x,SVR); 
    end 
    
    for i = 1 : Probis.Nx
        fxi(:,i) = pdf(Prob.Dist{i},x(:,i), Prob.Para{i}(1),Prob.Para{i}(2));
        hxi(:,i) = pdf(Probis.Dist{i},x(:,i), Probis.Para{i}(1),Probis.Para{i}(2));
    end
    hx = prod(hxi,2);
    fx = prod(fxi,2);
    fxhx = fx./hx;
    
    Sd = sqrt(V);
    dpf = normcdf(-abs(M./Sd));
    dist_points = zeroone(dist_points);
    a = 1-alpha;
    idxdis = round(a*length(dist_points));
    disorder = sort(dist_points);
    disMID = disorder(idxdis);
    idbigdis = dist_points >= disMID;
    idsmalldis = ones(length(dist_points),1) - idbigdis;
    idsmalldis = idsmalldis == 1;
    dist_points(idsmalldis) = 0;
    U = dpf.*fxhx.*dist_points;
    maxU = max(U);
    indx = find(maxU == U);
    maxdpf = max(dpf);
    if length(indx) > 1  % in case there are multiple minimum value of U
        ii = randperm(length(indx),1);
        indx = indx(ii);
    end
    CandiX = x(indx,:);
    CandiY = Fungx(CandiX);
    Xtrain = [Xtrain;CandiX];
    Ytrain = [Ytrain;CandiY];
    Ncall = Ncall + 1;
    if strcmp(Mflag,'LS-SVR')
        Prob.SVR = SVRmodel(Xtrain,Ytrain,Hyperparameters,lb,ub,'Gaussian'); % LS loss
    elseif strcmp(Mflag,'Ep-SVR')
        Prob.SVR1 = SVRmodel1(Xtrain,Ytrain,Hyperparameters1,lb1,ub1,'Gaussian'); % epsilon-insensitive loss;;
    end
end